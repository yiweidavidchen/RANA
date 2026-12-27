"""Build and verify both revisions offline in separate source and artifact installations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from time import monotonic, perf_counter, sleep
import zipfile

from m96_capture import ENV, atomic_json, digest, git, hashes

RESOURCE_PINS = {
    "ABA.cif": "fedcc4731ca5612fbfe32beaf67eda57740aedd2452885a8078fd522a7d1ccb9",
    "PBF.cif": "e24ce736f55499833298c0afb54b91ce0f583f48f6e335892cb6b047cb8d931b",
}
NOTICES = ("ABA_NOTICE.md", "PBF_NOTICE.md")
DISTS = {
    "setuptools-84.2.0-py3-none-any.whl": "e/c/f/5/5/ecf55a1e9aa49c662e5a4e9ad975ed169226f046afbb2b3ee5d90e8d.body",
    "wheel-0.48.0-py3-none-any.whl": "d/8/c/d/8/d8cd8c62e690ab29b773948431329e5f9e2455966700cac81c8b0ff3.body",
    "packaging-26.3-py3-none-any.whl": "b/1/1/9/0/b11909f451f61fb29636217082b1c638b177c59eac335e0200a136e6.body",
}
PROBE = """import json,pathlib,sys
import importlib.metadata as m
from importlib.resources import files
root=pathlib.Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root))
import ncaa_site_rec
from ncaa_site_rec import cli
from ncaa_site_rec.features import aba, chemistry, pazf, pbpa
from rdkit import rdBase
modules=[ncaa_site_rec,cli,aba,chemistry,pazf,pbpa]
distribution=m.distribution('rana-ncaa-site-recommender')
entry,=distribution.entry_points.select(group='console_scripts',name='rana')
assert entry.load() is cli.main
data=files('ncaa_site_rec').joinpath('data/ncaa')
assert not data.joinpath('AIB.cif').is_file()
assert aba.load_aba_template() and chemistry.load_pbf_template()
print(json.dumps(dict(version=ncaa_site_rec.__version__,dist_version=distribution.version,entry=entry.value,
 origins={x.__name__:str(pathlib.Path(x.__file__).resolve()) for x in modules},
 dependency_versions={n:m.version(n) for n in ('numpy','pandas','biopython','rdkit','pytest')},
 rdkit_runtime=rdBase.rdkitVersion)))
"""
CLI = ("import importlib.metadata as m,sys; sys.path.insert(0,sys.argv.pop(1)); "
       "entry,=m.distribution('rana-ncaa-site-recommender').entry_points.select("
       "group='console_scripts',name='rana'); raise SystemExit(entry.load()())")


def command(args, cwd, logs, name, env=ENV, exit_code=0):
    start = perf_counter()
    with (logs/f"{name}.stdout.txt").open("wb") as out, (logs/f"{name}.stderr.txt").open("wb") as err:
        result = subprocess.run(args, cwd=cwd, env=env, stdout=out, stderr=err)
    record = dict(command=list(map(str,args)), cwd=str(cwd), exit=result.returncode,
                  seconds=perf_counter()-start, expected_exit=exit_code)
    atomic_json(logs/f"{name}.execution.json", record)
    if result.returncode != exit_code:
        raise RuntimeError(f"{name}: unexpected {result.returncode}; see {logs}")
    return logs/f"{name}.stdout.txt"


def prepare_tools(output, cache_root):
    tools = output / "tools"
    wheels = output / "cached-wheels"
    wheels.mkdir(exist_ok=True)
    recorded = {}
    for wheel_name, body in DISTS.items():
        original, copy = cache_root/body, wheels/wheel_name
        if not copy.exists():
            shutil.copyfile(original,copy)
        if digest(copy) != digest(original):
            raise ValueError(f"Differing build wheel: {wheel_name}")
        recorded[wheel_name] = digest(copy)
    if not tools.exists():
        command([sys.executable,"-B","-I","-m","pip","--disable-pip-version-check","--no-cache-dir","install",
                 "--no-index","--no-deps","--target",str(tools),*sorted(wheels.glob("*.whl"))],
                 output,output,"install_offline_tools")
    info = {x.metadata["Name"]: x.version for x in importlib.metadata.distributions(path=[str(tools)])}
    assert info == {"packaging":"26.3","wheel":"0.48.0","setuptools":"84.2.0"}, info
    atomic_json(output/"toolchain.json",dict(versions=info,wheel_sha256=recorded))
    return tools


def cli_runs(out, installation, matrix, plan, label):
    groups = ["version","help","rank_help","inspect_help","reject_aib","pazf_default","pbpa_default","abu_default"]
    result = {}
    neutral, logdir = out, out / "logs"
    logdir.mkdir(exist_ok=True)
    for key in groups:
        spec = plan["jobs"][key]
        args = list(spec["args"])
        expected = matrix/label/key
        expiry = monotonic() + 1800
        while not (expected/"execution.json").is_file():
            if monotonic() >= expiry:
                raise TimeoutError(f"No sealed matrix capture: {expected}")
            sleep(2)
        seal = json.loads((expected/"execution.json").read_text(encoding="utf-8"))
        assert seal["exit"] == spec["expected"] and hashes(expected,("execution.json",)) == seal["hashes"]
        result_csv = neutral/f"{key}.csv"
        if spec["mode"] == "rank":
            args += ["--output",str(result_csv)]
        actual_stdout = logdir/f"{key}.stdout.txt"
        done = logdir/f"{key}.execution.json"
        if done.is_file():
            assert json.loads(done.read_text(encoding="utf-8"))["exit"] == spec["expected"],key
        else:
            command([sys.executable,"-B","-I","-c",CLI,str(installation),*args],neutral,logdir,key,
                    exit_code=spec["expected"])
        # Help and error text must match as well as scientific output and resolved policies.
        expected_stdout = (expected/"stdout.txt").read_text(encoding="utf-8")
        actual_text = actual_stdout.read_text(encoding="utf-8")
        def normalize(text, csv_path):
            return text.replace(str(csv_path),"<csv>").replace(str(csv_path.with_suffix(".metadata.json")),"<metadata>")
        if normalize(actual_text,result_csv) != normalize(expected_stdout,expected/"result.csv"):
            raise AssertionError((key, actual_text[:250], expected_stdout[:250]))
        actual_stderr = (logdir/f"{key}.stderr.txt").read_text(encoding="utf-8")
        assert actual_stderr == (expected/"stderr.txt").read_text(encoding="utf-8"), key
        if result_csv.exists():
            assert digest(result_csv) == digest(expected/"result.csv"), key
            meta = json.loads(result_csv.with_suffix(".metadata.json").read_text(encoding="utf-8"))
            control = json.loads((expected/"result.metadata.json").read_text(encoding="utf-8"))
            assert meta["output"]["csv_sha256"] == digest(result_csv)
            assert meta["output"]["csv_path"] == str(result_csv)
            for record in (meta, control):
                # Installed packages have no enclosing RANA Git tree.
                for provenance in ("git_commit","tracked_worktree_modified","source_sha256"):
                    record["software"].pop(provenance, None)
                del record["output"]["csv_path"]
            assert meta == control, key
        result[key] = dict(expected_exit=spec["expected"],csv_sha256=digest(result_csv) if result_csv.exists() else None)
    return result


def build_side(output, plan, label, matrix, tools):
    side = plan["sides"][label]
    checkout = Path(side["root"])
    final = output/label
    if (final/"verification.json").exists():
        seal = json.loads((final/"verification.json").read_text(encoding="utf-8"))
        current = hashes(final)
        del current["verification.json"]
        if seal["source_commit"] != side["commit"] or seal["artifact_sha256"] != current:
            raise ValueError(f"Existing packaging seal disagrees: {final}")
        return seal
    final.mkdir(exist_ok=True)
    assert git(checkout,"rev-parse","HEAD")==side["commit"]
    source, build_source, artifacts = [final/key for key in ("source","build-source","artifacts")]
    for path in (source,build_source,artifacts):
        path.mkdir(exist_ok=True)
    archive = final/"source.tar"
    if not archive.exists():
        command(["git","--no-optional-locks","archive","--format=tar",f"--output={archive}",side["commit"]],
                checkout,final,"export")
    with tarfile.open(archive) as handle:
        assert handle.pax_headers.get("comment") == side["commit"]
        for path in (source,build_source):
            if not (path/"pyproject.toml").is_file():
                handle.extractall(path,filter="data")
    backend=("import sys;sys.path.insert(0, sys.argv[1]);from setuptools import build_meta; "
             "print(getattr(build_meta,sys.argv[2])(sys.argv[3]))")
    for mode in ("sdist","wheel"):
        extension = "*.tar.gz" if mode=="sdist" else "*.whl"
        if not list(artifacts.glob(extension)):
            command([sys.executable,"-B","-I","-c",backend,str(tools),"build_"+mode,str(artifacts)],
                    build_source,final,"build_"+mode)
    sdist, = artifacts.glob("*.tar.gz")
    wheel, = artifacts.glob("*.whl")
    original = source/"ncaa_site_rec/data/ncaa"
    resources = {name:digest(original/name) for name in (*RESOURCE_PINS,*NOTICES)}
    assert all(resources[name]==expected for name,expected in RESOURCE_PINS.items())
    for notice in NOTICES:
        assert "wwPDB" in (original/notice).read_text(encoding="utf-8"),notice
    with zipfile.ZipFile(wheel) as zipped, tarfile.open(sdist) as tar:
        inventory = {"wheel":sorted(zipped.namelist()),"sdist":sorted(tar.getnames())}
        from hashlib import sha256
        for name, expected in resources.items():
            path = f"ncaa_site_rec/data/ncaa/{name}"
            members = [member for member in inventory["sdist"] if member.endswith("/"+path)]
            assert len(members)==1 and sha256(zipped.read(path)).hexdigest()==expected
            with tar.extractfile(members[0]) as handle:
                assert sha256(handle.read()).hexdigest()==expected
        for mode, members in inventory.items():
            assert not any(item.lower().endswith("/aib.cif") or "docs/computational_cases/aib/" in item
                           for item in members), mode
    atomic_json(final/"archive-members.json",inventory)
    verified = {}
    for mode, target in (("source",source),("wheel",wheel),("sdist",sdist)):
        print(f"{label}/{mode}: build artifacts ready; verifying isolated installation",flush=True)
        work = final/mode.replace("source","installed-from-source")
        work.mkdir(exist_ok=True)
        install = work/"site-packages"
        record = work/"install.execution.json"
        if not record.exists() or json.loads(record.read_text(encoding="utf-8"))["exit"] != 0:
            if record.exists():
                from datetime import datetime, timezone
                old = work/f"retry-{datetime.now(timezone.utc):%Y%m%dT%H%M%S%f}"
                old.mkdir()
                for member in work.glob("install.*"):
                    member.rename(old/member.name)
            windows_temp=Path.home()/"AppData/Local/Temp"
            with TemporaryDirectory(dir=windows_temp,prefix="rana-m96-") as short_temp:
                command([sys.executable,"-B","-m","pip","--disable-pip-version-check","--no-cache-dir","install",
                         "--no-index","--no-deps","--no-build-isolation","--target",str(install),str(target)],
                        work,work,"install",env={**ENV,"PYTHONPATH":str(tools),"TEMP":short_temp,"TMP":short_temp})
        stated = command([sys.executable,"-B","-I","-c",PROBE,str(install)],work,work,"probe")
        info = json.loads(stated.read_text(encoding="utf-8"))
        assert info["version"] == info["dist_version"] == "0.2.0"
        assert info["dependency_versions"] == side["software"]["versions"]
        assert info["rdkit_runtime"] == side["software"]["rdkit_runtime"]
        assert all(Path(path).is_relative_to(install/"ncaa_site_rec") for path in info["origins"].values())
        assert {name:digest(install/"ncaa_site_rec/data/ncaa"/name) for name in resources} == resources
        assert not (install/"ncaa_site_rec/data/ncaa/AIB.cif").exists()
        verified[mode] = dict(probe=info,cli=cli_runs(work,install,matrix,plan,label))
    report = dict(source_commit=side["commit"],resources_sha256=resources,installed=verified,
                  archive_sha256={path.name:digest(path) for path in (sdist,wheel)},
                  artifact_sha256=hashes(final))
    atomic_json(final/"verification.json", report)
    return report


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("matrix",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    matrix, output = args.matrix.resolve(), args.output.resolve()
    output.mkdir(exist_ok=True)
    plan=json.loads((matrix/"preflight.json").read_text(encoding="utf-8"))
    cache=Path.home()/"AppData/Local/pip/Cache/http-v2"
    tools=prepare_tools(output,cache)
    def verify_side(label):
        seal=build_side(output,plan,label,matrix,tools)
        print(f"{label}: all installations verified; archives {seal['archive_sha256']}",flush=True)
    with ThreadPoolExecutor(max_workers=2) as executor:
        list(executor.map(verify_side,("baseline","candidate")))


if __name__=="__main__":
    main()


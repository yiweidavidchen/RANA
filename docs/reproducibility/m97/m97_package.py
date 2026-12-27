"""Offline M9.7 builds and isolated installed-entry-point probes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tarfile
from tempfile import TemporaryDirectory
import zipfile

PROBE = """import importlib.metadata as metadata,json,sys
from pathlib import Path
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root))
import ncaa_site_rec
from ncaa_site_rec.features.aib import AIB_CHEMISTRY,load_aib_template
from ncaa_site_rec.features.aba import load_aba_template
from ncaa_site_rec.features.chemistry import load_pbf_template,resolve_ncaa
dist=metadata.distribution('rana-ncaa-site-recommender')
assert ncaa_site_rec.__version__==dist.version=='0.2.0'
origin=Path(ncaa_site_rec.__file__).resolve()
assert origin.is_relative_to(root)
assert Path(dist.locate_file('')).resolve()==root
assert resolve_ncaa('AiB')==AIB_CHEMISTRY.source.identity
assert all(loader().GetNumAtoms()>0 for loader in (load_aba_template,load_pbf_template,load_aib_template))
matplotlib=[x for x in dist.requires if x.lower().startswith('matplotlib')]
assert len(matplotlib)==1 and 'extra == "case-figures"' in matplotlib[0]
assert 'matplotlib' not in sys.modules
entry,=dist.entry_points.select(group='console_scripts',name='rana')
print(json.dumps(dict(origin=str(origin),distribution=str(dist.locate_file('')),version=dist.version,
 entry=entry.value,requires=dist.requires,
 dependencies={n:metadata.version(n) for n in ('numpy','pandas','biopython','rdkit')})))
"""
CLI = ("import importlib.metadata as m,sys; sys.path.insert(0,sys.argv.pop(1)); "
       "entry,=m.distribution('rana-ncaa-site-recommender').entry_points.select("
       "group='console_scripts',name='rana'); raise SystemExit(entry.load()())")
BLOCK_PLOT = """import sys
class MissingMatplotlib:
    def find_spec(self,fullname,path=None,target=None):
        if fullname.split('.')[0]=='matplotlib':
            raise ModuleNotFoundError('isolated optional dependency')
sys.meta_path.insert(0,MissingMatplotlib())
"""
AIB_PIN="13312008b6e9737a3e20a4a51a0089b97ab4ad9827d9569c759a7848e02400aa"


def json_at(path):
    return json.loads(path.read_bytes())


def verify_archive(archives, resources):
    wheel,sdist=archives
    with zipfile.ZipFile(wheel) as zipped,tarfile.open(sdist) as tar:
        members={"wheel":sorted(zipped.namelist()),"sdist":sorted(tar.getnames())}
        for name,expected in resources.items():
            package=f"ncaa_site_rec/data/ncaa/{name}"
            matches=[item for item in members["sdist"] if item.endswith("/"+package)]
            assert len(matches)==1
            assert hashlib.sha256(zipped.read(package)).hexdigest()==expected
            with tar.extractfile(matches[0]) as handle:
                assert hashlib.sha256(handle.read()).hexdigest()==expected
        for paths in members.values():
            assert not any("/docs/computational_cases/" in path or "/tests/" in path or
                           path.startswith("tests/") or path.endswith("/tests") or
                           path.endswith("/validation_reader.py") or path.endswith("/reconstruction.py")
                           for path in paths)
    return members


def install(kind, source, out, fixture, mini, prior, tools, resources, matched, m96, packaging):
    target=out/kind
    target.mkdir(exist_ok=True)
    site=target/"site-packages"
    if not site.exists():
        with TemporaryDirectory(dir=Path.home()/"AppData/Local/Temp",prefix="rana-m97-") as short_tmp:
            packaging.command([sys.executable,"-B","-m","pip","--disable-pip-version-check","--no-cache-dir",
                               "install","--no-index","--no-deps","--no-build-isolation","--target",str(site),str(source)],
                              target,target,"install",
                              env={**m96.ENV,"PYTHONPATH":str(tools),"TEMP":short_tmp,"TMP":short_tmp})
    log=packaging.command([sys.executable,"-B","-I","-c",PROBE,str(site)],target,target,"probe")
    info=json_at(log)
    assert info["dependencies"]=={name:matched[name] for name in info["dependencies"]}
    assert {name:m96.digest(site/"ncaa_site_rec/data/ncaa"/name) for name in resources}==resources
    install_data={}
    for chemistry in ("pazf","pbpa","abu","aib"):
        output=target/f"{chemistry}.csv"
        args=["rank","--pdb",str(fixture),"--ncaa",chemistry,"--output",str(output)]
        packaging.command([sys.executable,"-B","-I","-c",BLOCK_PLOT+CLI,str(site),*args],
                          target,target,"rank-"+chemistry)
        actual=m96.digest(output)
        meta=json_at(output.with_suffix(".metadata.json"))
        assert meta["output"]["csv_sha256"]==actual and meta["output"]["csv_path"]==str(output)
        if chemistry=="aib":
            with output.open(encoding="utf-8",newline="") as file:
                row,=csv.DictReader(file)
            assert row["status"]=="scored" and row["best_conformer_id"]=="AIB-000"
            assert row["conformer_scores"]=="[0.0]" and row["torsion_angles_deg"]=="{}"
            assert meta["configuration"]["experimental"] and meta["classification_policy"]["status"]=="not_configured"
        else:
            expected=prior/"matrix/baseline"/f"{chemistry}_default"
            assert actual==m96.digest(expected/"result.csv")
            matched_meta=json_at(expected/"result.metadata.json")
            for record in (matched_meta,meta):
                for key in ("git_commit","tracked_worktree_modified","source_sha256"):
                    record["software"].pop(key,None)
                del record["output"]["csv_path"]
            assert meta==matched_meta,chemistry
        install_data[chemistry]=actual
    figure=target/"ramachandran"
    args=["rama","--pdb",str(mini),"--output",str(figure)]
    packaging.command([sys.executable,"-B","-I","-c",BLOCK_PLOT+CLI,str(site),*args],
                      target,target,"rama-without-optional",exit_code=1)
    error=(target/"rama-without-optional.stderr.txt").read_text(encoding="utf-8")
    assert "[case-figures]" in error and not figure.with_suffix(".csv").exists()
    packaging.command([sys.executable,"-B","-I","-c",CLI,str(site),*args],target,target,"rama-with-optional")
    rama=json_at(figure.with_suffix(".metadata.json"))
    assert rama["n_plotted"]==0 and rama["n_unplottable"]==4
    packaging.command([sys.executable,"-B","-I","-c",BLOCK_PLOT+CLI,str(site),"--version"],
                      target,target,"version")
    assert (target/"version.stdout.txt").read_text(encoding="utf-8").strip()=="rana 0.2.0"
    return dict(probe=info,rank_csv_sha256=install_data,plot=rama)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","scratch","prior"):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    repo,scratch,prior=[p.resolve() for p in (args.repo,args.scratch,args.prior)]
    sys.path.insert(0,str(repo/"docs/reproducibility/m96"))
    import m96_package as packaging
    import m96_capture as m96
    platform=json_at(prior/"matrix/preflight.json")
    if m96.git(repo,"rev-parse","HEAD")!="45bb05d9ae4cfefb4b948dd5f8c1748f6c577860":
        raise ValueError("Wrong candidate checkpoint")
    out=scratch/"packaging"
    out.mkdir(exist_ok=True)
    source,build,archive=(out/name for name in ("source","build","artifacts"))
    changes=json_at(scratch/"candidate-files.json")
    with tarfile.open(scratch/"checkpoint.tar") as exported:
        for root in (source,build):
            if not root.exists():
                root.mkdir()
                exported.extractall(root,filter="data")
            for relative,expected in changes.items():
                assert m96.digest(repo/relative)==expected
                (root/relative).parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(repo/relative,root/relative)
    archive.mkdir(exist_ok=True)
    tools=packaging.prepare_tools(out,Path.home()/"AppData/Local/pip/Cache/http-v2")
    backend=("import sys;sys.path.insert(0,sys.argv[1]);from setuptools import build_meta; "
             "print(getattr(build_meta,sys.argv[2])(sys.argv[3]))")
    archives=[]
    for mode, glob in (("wheel","*.whl"),("sdist","*.tar.gz")):
        if not list(archive.glob(glob)):
            packaging.command([sys.executable,"-B","-I","-c",backend,str(tools),"build_"+mode,str(archive)],
                              build,out,"build_"+mode)
        item,=archive.glob(glob)
        archives.append(item)
    resources={name: m96.digest(source/"ncaa_site_rec/data/ncaa"/name)
               for name in (*packaging.RESOURCE_PINS,*packaging.NOTICES,"AIB.cif","AIB_NOTICE.md")}
    assert resources["AIB.cif"]==AIB_PIN
    assert all(resources[name]==pin for name,pin in packaging.RESOURCE_PINS.items())
    for notice in (*packaging.NOTICES,"AIB_NOTICE.md"):
        assert "wwPDB" in (source/"ncaa_site_rec/data/ncaa"/notice).read_text(encoding="utf-8")
    inventories=verify_archive(archives,resources)
    m96.atomic_json(out/"archive-members.json",inventories)
    paths=platform["inputs"]
    fixture,mini=[Path(paths[key]["path"]) for key in ("valid","mini")]
    assert all(m96.digest(path)==paths[key]["sha256"] for key,path in (("valid",fixture),("mini",mini)))
    matched=platform["sides"]["baseline"]["software"]["versions"]
    def probe(item):
        kind,artifact=item
        value=install(kind,artifact,out,fixture,mini,prior,tools,resources,matched,m96,packaging)
        print(f"{kind} installation verified",flush=True)
        return kind,value
    with ThreadPoolExecutor(max_workers=3) as pool:
        probes=dict(pool.map(probe,[("from-source",source),("from-wheel",archives[0]),("from-sdist",archives[1])]))
    assert len({row["rank_csv_sha256"]["aib"] for row in probes.values()})==1
    artifacts=m96.hashes(out)
    artifacts.pop("verification.json",None)
    m96.atomic_json(out/"verification.json",dict(installations=probes,resources=resources,
                    distribution_sha256={path.name:m96.digest(path) for path in archives},artifact_sha256=artifacts))


if __name__=="__main__":
    main()

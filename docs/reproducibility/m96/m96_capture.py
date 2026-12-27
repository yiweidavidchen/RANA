"""Capture the frozen direct M9 matrix, with independently resumable cases."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import runpy
import subprocess
import sys
from time import perf_counter

RELEASE = "580fa9c7a266236e748b1060fc0d3587b0ccaa43"
PROFILE = "ac3af2a389cff3e0ea77daa3f64d4709cb8df17f53d579915d240aba0d594ccb"
MINI = "df296caf4888112faf62c431fb5e558b36502a94eafb0f359c50a0b19e225b71"
CONTROLS = dict(LC_ALL="C", PYTHONHASHSEED="0", PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1",
                OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
ENV = {**os.environ, **CONTROLS}
WORKER = Path(__file__).with_name("m96_worker.py").resolve()


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def git(root, *args):
    return subprocess.check_output(["git", "--no-optional-locks", *args], cwd=root, text=True).strip()


def atomic_json(path, data):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def hashes(root, omit=()):
    return {path.relative_to(root).as_posix(): digest(path) for path in sorted(root.rglob("*"))
            if path.is_file() and "__pycache__" not in path.parts and path.name not in omit}


def plain_fixture(path, residues):
    lines = []
    for chain, number, code, residue, offset, configuration in residues:
        xy = {"N": (offset, 4., 0.), "CA": (offset, 0., 0.), "C": (offset+4., 0., 0.)}
        if configuration == "missing":
            del xy["N"]
        if configuration == "degenerate":
            xy["N"] = (offset-4., 0., 0.)
        for atom, (x, y, z) in xy.items():
            lines.append(f"ATOM  {len(lines)+1:5d} {atom:^4s} {residue} {chain}{number:4d}{code}   "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {atom[0]:>2s}\n")
    body = ("".join(lines) + "END\n").encode("ascii")
    if not path.exists():
        path.write_bytes(body)
    if path.read_bytes() != body:
        raise ValueError(f"Changed synthetic control: {path}")


def inputs(candidate, local, output, legacy):
    paths = {}
    for label, (relative, expected) in legacy["INPUTS"].items():
        path = local / relative
        if digest(path) != expected:
            raise ValueError(f"Hash mismatch: {path}")
        paths[label] = {"path": str(path), "sha256": expected}
    profiles = {
        "profile": ("configs/2fg8_assembly1.json", PROFILE),
        "mini": ("tests/fixtures/mini_protein.pdb", MINI),
    }
    for key, (relative, expected) in profiles.items():
        path = candidate / relative
        if digest(path) != expected:
            raise ValueError(f"Hash mismatch: {path}")
        paths[key] = {"path": str(path), "sha256": expected}
    fixtures = output / "fixtures"
    fixtures.mkdir(exist_ok=True)
    ties = (("A", 20, "A", "GLY", 0., ""), ("A", 20, "B", "PRO", 30., ""), ("B", 20, "A", "ALA", 90., ""))
    for name, rows in (
        ("ties", ties),
        ("mixed", ties + (("A", 21, " ", "ALA", 120., "missing"), ("A", 22, " ", "ALA", 150., "degenerate"))),
        ("valid", (("A", 20, " ", "ALA", 0., ""),)),
        ("missing", (("A", 20, " ", "ALA", 0., "missing"),)),
        ("degenerate", (("A", 20, " ", "ALA", 0., "degenerate"),)),
    ):
        fixture = fixtures / f"{name}.pdb"
        plain_fixture(fixture, rows)
        paths[name] = {"path": str(fixture), "sha256": digest(fixture)}
    return paths


def jobs(paths, legacy):
    src = {k: v["path"] for k, v in paths.items()}
    plans = {"prepare_2FG8": dict(mode="prepare", expected=0, args=[src[k] for k in
              ("2FG8_expanded", "profile", "2FG8_assembly", "2FG8_monomer")])}

    def rank(name, fixture, ncaa, *, options=(), expected=0, chemistry=None, resolution=None,
             count=None, injection=None):
        plans[name] = dict(mode="rank", expected=expected, chemistry=chemistry, resolution=resolution,
                           count=count, injection=injection,
                           args=["rank", "--pdb", src[fixture], "--chain", "A", "--ncaa", ncaa, *options])

    for name, label, ncaa, grid, sites, states in legacy["PROTEINS"]:
        options = ("--sampling", grid) if grid else ("--low-clash-threshold", "10", "--favorable-fraction", "0.5")
        rank(name, label, ncaa, options=("--seed", "42", *options), chemistry=ncaa, resolution=grid,
             count=[sites, states, sites])
    for grid, states in (("coarse", 12), ("fine", 36), ("reference", 360)):
        for fixture, sites, successful_sites in (("1L63", 162, 162), ("mini", 4, 0)):
            rank(f"abu_{fixture}_{grid}", fixture, "abu", options=("--sampling", grid, "--seed", "42"),
                 expected=0 if successful_sites else 1, chemistry="abu", resolution=grid,
                 count=[sites, states, successful_sites])
    for chemistry in ("pazf", "pbpa", "abu"):
        for fixture in ("missing", "degenerate", "mixed", "ties"):
            rank(f"{chemistry}_{fixture}", fixture, chemistry, expected=1 if fixture in {"missing", "degenerate"} else 0)
    rank("pazf_default", "valid", "pazf")
    rank("pazf_explicit", "valid", "pazf", options=("--seed","42","--low-clash-threshold","10","--favorable-fraction","0.5"))
    rank("pazf_alias_azf", "valid", "AzF")
    rank("pazf_alias_4ii", "valid", "4II")
    rank("pazf_reject_sampling", "valid", "pazf", options=("--sampling","coarse"), expected=1)
    rank("pbpa_default", "valid", "pbpa")
    rank("pbpa_explicit_coarse", "valid", "pbpa", options=("--sampling","coarse"))
    rank("pbpa_explicit_fine", "valid", "pbpa", options=("--sampling","fine"))
    rank("pbpa_cutoff_only", "valid", "Bpa", options=("--low-clash-threshold","10"))
    rank("pbpa_classified", "valid", "PBF", options=("--low-clash-threshold","10","--favorable-fraction","0.5"))
    rank("pbpa_reject_reference", "valid", "pbpa", options=("--sampling","reference"), expected=1)
    rank("pbpa_reject_fraction", "valid", "pbpa", options=("--favorable-fraction","0.5"), expected=1)
    rank("pbpa_incomplete", "valid", "pbpa", injection="pbpa", expected=1)
    rank("abu_default", "valid", "abu")
    rank("abu_explicit_fine", "valid", "ABA", options=("--sampling","fine","--seed","42"))
    rank("abu_seed_7", "valid", "aBu", options=("--sampling","fine","--seed","7"))
    rank("abu_incomplete", "valid", "ABA", options=("--sampling","coarse"), injection="abu", expected=1)
    rank("abu_reject_cutoff", "valid", "abu", options=("--low-clash-threshold","10"), expected=1)
    rank("abu_reject_fraction", "valid", "abu", options=("--favorable-fraction","0.5"), expected=1)
    rank("reject_aib", "valid", "AIB", expected=1)
    rank("reject_unknown", "valid", "not-a-residue", expected=1)
    for key, args in (
        ("version",["--version"]), ("help",["--help"]), ("rank_help",["rank","--help"]),
        ("inspect_help",["inspect","--help"]),
        ("inspect",["inspect","--pdb",src["mini"],"--functional-residues","A:1,A:3"]),
    ):
        plans[key] = dict(mode="inspect" if key=="inspect" else "cli", expected=0, args=args)
    return plans


def side_record(root, commit):
    if git(root, "rev-parse","HEAD") != commit or git(root,"status","--porcelain"):
        raise ValueError(f"Expected clean checkout at {commit}: {root}")
    for path, expected in (("tests/fixtures/mini_protein.pdb", MINI), ("configs/2fg8_assembly1.json", PROFILE)):
        if digest(root/path) != expected:
            raise ValueError(f"Wrong bytes in {root/path}")
    probe = """import json, pathlib, sys, ncaa_site_rec
from importlib.metadata import version
from rdkit import rdBase
from ncaa_site_rec.features import pazf, pbpa, aba_geometry
from ncaa_site_rec.io import prepare_structure
m=[ncaa_site_rec,pazf,pbpa,aba_geometry,prepare_structure]
print(json.dumps(dict(origins={x.__name__:str(pathlib.Path(x.__file__).resolve()) for x in m},
    python=sys.version.split()[0],rana=ncaa_site_rec.__version__,rdkit_runtime=rdBase.rdkitVersion,
    versions={n:version(n) for n in ('numpy','pandas','biopython','rdkit','pytest')})))"""
    info=json.loads(subprocess.check_output([sys.executable,"-B","-c",probe],cwd=root,env=ENV,text=True))
    if any(not Path(path).is_relative_to(root/"ncaa_site_rec") for path in info["origins"].values()):
        raise ValueError(f"Wrong import origin for {root}")
    expected_versions=dict(numpy="2.5.4",pandas="3.0.6",biopython="1.88",rdkit="2026.9.1",pytest="9.1.1")
    if (info["python"],info["rana"],info["rdkit_runtime"],info["versions"]) != (
            "3.13.12","0.2.0","2026.09.1",expected_versions):
        raise ValueError(f"Unmatched frozen environment: {info}")
    return dict(root=str(root),commit=commit,software=info,source_sha256=hashes(root/"ncaa_site_rec"))


def run_case(base, side, name, spec, worker_hash):
    case=base/name
    actual={**spec,"args":list(spec["args"])}
    if spec["mode"] in {"rank","inspect"}:
        actual["args"] += ["--output",str(case/"result.csv")]
    marker=case/"execution.json"
    identity=dict(job=actual,worker_sha256=worker_hash,commit=side["commit"])
    if marker.exists():
        record=json.loads(marker.read_text(encoding="utf-8"))
        if all(record[key]==val for key,val in identity.items()) and record["hashes"]==hashes(case,("execution.json",)):
            if record["exit"]==spec["expected"]:
                print(f"{base.name}/{name}: verified existing capture",flush=True)
                return True
        else:
            raise ValueError(f"Completed capture changed: {case}")
    if case.exists():
        case.rename(case.with_name(f"{name}.partial-{datetime.now(timezone.utc):%Y%m%dT%H%M%S%f}"))
    case.mkdir()
    started=perf_counter()
    with (case/"stdout.txt").open("wb") as stdout, (case/"stderr.txt").open("wb") as stderr:
        process=subprocess.run([sys.executable,"-B",str(WORKER),json.dumps(actual),str(case)],
                               cwd=side["root"],env=ENV,stdout=stdout,stderr=stderr)
    record=dict(**identity,exit=process.returncode,seconds=perf_counter()-started,hashes=hashes(case))
    atomic_json(marker,record)
    print(f"{base.name}/{name}: exit {record['exit']}, {record['seconds']:.2f}s",flush=True)
    return process.returncode==spec["expected"]


def capture(opts):
    baseline,candidate,output,local=[p.resolve() for p in (opts.baseline,opts.candidate,opts.output,opts.local)]
    if baseline==candidate or git(baseline,"rev-parse","v0.2.0^{commit}")!=RELEASE:
        raise ValueError("A distinct tagged release worktree is required")
    legacy=runpy.run_path(str(candidate/"docs/reproducibility/run_m86.py"))
    output.mkdir(exist_ok=True)
    paths=inputs(candidate,local,output,legacy)
    plans=jobs(paths,legacy)
    sides={name:side_record(root,commit) for name,root,commit in
           (("baseline",baseline,RELEASE),("candidate",candidate,opts.candidate_commit))}
    snapshot=dict(sides=sides,inputs=paths,jobs=plans,environment=CONTROLS,platform=platform.platform(),
                  executable=sys.executable,worker_sha256=digest(WORKER),driver_sha256=digest(__file__),
                  historical_matrix_source_sha256=digest(candidate/"docs/reproducibility/run_m86.py"))
    preflight=output/"preflight.json"
    if preflight.exists():
        if json.loads(preflight.read_text(encoding="utf-8"))!=json.loads(json.dumps(snapshot)):
            raise ValueError("Resume plan or source differed from frozen preflight")
    else:
        atomic_json(preflight,snapshot)
    for side in sides:
        (output/side).mkdir(exist_ok=True)
    # Interleave siblings so that a completed pair can be compared immediately.
    tasks=[(output/label,side,name,spec,snapshot["worker_sha256"])
           for name,spec in plans.items() for label,side in sides.items()]
    with ThreadPoolExecutor(max_workers=opts.workers) as pool:
        ok=list(pool.map(lambda args:run_case(*args),tasks))
    return int(not all(ok))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("baseline","candidate","output","local"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--candidate-commit",required=True)
    parser.add_argument("--workers",type=int,default=4)
    sys.exit(capture(parser.parse_args()))

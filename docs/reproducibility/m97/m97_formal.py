"""Execute and seal the M9.7 formal suite in the authorized worktree."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

ROOT, CANDIDATE = (Path(p).resolve() for p in sys.argv[1:])
OUTPUT = ROOT/"formal"
HASH = "dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825"
VERIFIED = Path("E:/Github Repos/rana/data/raw/1L63.pdb")
CONTROLS = dict(LC_ALL="C", PYTHONHASHSEED="0", PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1",
                OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
ENV = {**os.environ, **CONTROLS}

def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file,"sha256").hexdigest()

def git(*args):
    return subprocess.check_output(["git","--no-optional-locks",*args],cwd=CANDIDATE,text=True).strip()

expected = json.loads((ROOT/"candidate-files.json").read_bytes())
commit = git("rev-parse","HEAD")
assert commit == "45bb05d9ae4cfefb4b948dd5f8c1748f6c577860"
assert all(digest(CANDIDATE/name)==value for name,value in expected.items())
code = """import ncaa_site_rec,numpy,pandas,Bio,rdkit,pytest,json,sys
print(json.dumps(dict(origin=ncaa_site_rec.__file__,rana=ncaa_site_rec.__version__,
 versions=[sys.version.split()[0],numpy.__version__,pandas.__version__,Bio.__version__,rdkit.__version__,pytest.__version__])))"""
origin = json.loads(subprocess.check_output([sys.executable,"-B","-c",code],cwd=CANDIDATE,env=ENV))
assert Path(origin["origin"]).resolve() == CANDIDATE/"ncaa_site_rec/__init__.py"
assert origin["rana"]=="0.2.0" and origin["versions"]==["3.13.12","2.5.4","3.0.6","1.88","2026.09.1","9.1.1"]
assert digest(VERIFIED)==HASH
destination = CANDIDATE/"data/raw/1L63.pdb"
assert not destination.exists() and git("check-ignore","data/raw/1L63.pdb")=="data/raw/1L63.pdb"
OUTPUT.mkdir()
with destination.open("xb") as temp:
    temp.write(VERIFIED.read_bytes())
try:
    assert digest(destination)==HASH
    args=[sys.executable,"-B","-m","pytest","tests/","-q","-p","no:cacheprovider",
          "--durations=20","--durations-min=0.1","--junitxml",str(OUTPUT/"pytest.xml")]
    start=perf_counter()
    with (OUTPUT/"pytest.log").open("xb") as log:
        result=subprocess.run(args,cwd=CANDIDATE,env=ENV,stdout=log,stderr=subprocess.STDOUT)
    assert all(digest(CANDIDATE/name)==value for name,value in expected.items())
    record=dict(exit=result.returncode,seconds=perf_counter()-start,command=args,origin=origin,
                fixture_sha256=HASH,commit=commit,changed_files=expected,environment=CONTROLS,
                outputs={name:digest(OUTPUT/name) for name in ("pytest.log","pytest.xml") if (OUTPUT/name).exists()})
    (OUTPUT/"execution.json").write_text(json.dumps(record,indent=2),encoding="utf-8")
    raise SystemExit(result.returncode)
finally:
    assert digest(destination)==HASH
    destination.unlink()

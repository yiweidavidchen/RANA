from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from time import perf_counter

ROOT, BASE, CANDIDATE = (Path(p).resolve() for p in sys.argv[1:])
SOURCE = Path("E:/Github Repos/rana/data/raw/1L63.pdb")
HASH = "dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825"
MINI = "df296caf4888112faf62c431fb5e558b36502a94eafb0f359c50a0b19e225b71"
PROFILE = "ac3af2a389cff3e0ea77daa3f64d4709cb8df17f53d579915d240aba0d594ccb"
ENV = {**os.environ, **dict(LC_ALL="C", PYTHONHASHSEED="0", PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1",
                           OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")}

def digest(path):
    with path.open("rb") as handle:
        return __import__("hashlib").file_digest(handle, "sha256").hexdigest()

def require_hash(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Hash mismatch: {path}")

def suite(item):
    label, worktree, head = item
    out = ROOT / label
    out.mkdir()
    git = lambda *args: subprocess.check_output(["git", "--no-optional-locks", *args], cwd=worktree, text=True).strip()
    assert git("rev-parse", "HEAD") == head and not git("status", "--porcelain")
    require_hash(worktree/"tests/fixtures/mini_protein.pdb", MINI)
    require_hash(worktree/"configs/2fg8_assembly1.json", PROFILE)
    origin = subprocess.check_output([sys.executable, "-B", "-c",
        "import ncaa_site_rec,numpy,pandas,Bio,rdkit,pytest,json,sys; from pathlib import Path; "
        "print(json.dumps({'package':str(Path(ncaa_site_rec.__file__).resolve()),'rana':ncaa_site_rec.__version__,"
        "'versions':[sys.version.split()[0],numpy.__version__,pandas.__version__,Bio.__version__,rdkit.__version__,pytest.__version__]}))"],
        cwd=worktree,env=ENV,text=True)
    origin = json.loads(origin)
    assert Path(origin["package"]).parent == worktree/"ncaa_site_rec" and origin["rana"] == "0.2.0"
    assert origin["versions"] == ["3.13.12","2.5.4","3.0.6","1.88","2026.09.1","9.1.1"], origin
    destination = worktree/"data/raw/1L63.pdb"
    if destination.exists() or git("check-ignore","data/raw/1L63.pdb") != "data/raw/1L63.pdb":
        raise ValueError(f"Unsafe fixture destination: {destination}")
    require_hash(SOURCE,HASH)
    with destination.open("xb") as output, SOURCE.open("rb") as input_file:
        shutil.copyfileobj(input_file,output)
    try:
        require_hash(destination,HASH)
        args = [sys.executable,"-B","-m","pytest","tests/","-q","-p","no:cacheprovider",
                "--durations=20","--durations-min=0.1","--junitxml",str(out/"pytest.xml")]
        started = perf_counter()
        with (out/"pytest.log").open("xb") as log:
            code = subprocess.run(args,cwd=worktree,env=ENV,stdout=log,stderr=subprocess.STDOUT).returncode
        record = dict(exit=code,seconds=perf_counter()-started,commit=head,origin=origin,fixture_sha256=HASH,
                      command=args,hashes={n:digest(out/n) for n in ("pytest.log","pytest.xml") if (out/n).exists()})
        (out/"execution.json").write_text(json.dumps(record,indent=2),encoding="utf-8")
        print(label, record["exit"], record["seconds"], flush=True)
        return code
    finally:
        require_hash(destination,HASH)
        destination.unlink()

ROOT.mkdir()
with ThreadPoolExecutor(max_workers=2) as executor:
    codes=list(executor.map(suite,[
        ("baseline",BASE,"580fa9c7a266236e748b1060fc0d3587b0ccaa43"),
        ("candidate",CANDIDATE,"7b66f0a9f2fee6e8f21fde041f25aa58377a42ca")]))
sys.exit(int(any(codes)))

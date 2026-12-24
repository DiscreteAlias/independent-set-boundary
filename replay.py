"""Verify the manifest and reproduce the exact certificates in a temporary tree."""
import argparse
from hashlib import sha256
from pathlib import Path
from shutil import copytree
from subprocess import run, PIPE
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parent

def verify():
    manifest=ROOT/'SHA256SUMS'
    rows=manifest.read_text(encoding='utf-8').splitlines()
    for row in rows:
        digest,relative=row.split("  ",1)
        if sha256((ROOT/relative).read_bytes()).hexdigest()!=digest:
            sys.exit(f"Checksum mismatch for {relative}.")
    print("Verified",len(rows),"files against SHA256SUMS.",flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--standard-only",action="store_true",
                        help="Run the two graph calculations and their cross-checks without SymPy.")
    mode=parser.parse_args()
    if not __debug__:
        sys.exit("Assertions must be enabled. Remove -O and unset PYTHONOPTIMIZE.")
    if sys.version_info < (3,10):
        sys.exit("Use Python 3.10 or later.")
    verify()
    jobs=['cubic','two','crosscheck']
    if not mode.standard_only:
        try:
            import sympy
        except ImportError:
            sys.exit("Install SymPy for symbolic checks, or use --standard-only.")
        print("SymPy",sympy.__version__,"(recorded with 1.14.0)")
        jobs.extend(['expansion','original'])
    print("Python",sys.version.split()[0],flush=True)
    with TemporaryDirectory(prefix='independent-sets-') as temp:
        work=Path(temp)
        scripts=work/'certificates'
        data=work/'data'
        copytree(ROOT/'certificates',scripts)
        data.mkdir()
        for name in jobs:
            print("Running",name+'.py',flush=True)
            result=run([sys.executable,'-B',name+'.py'],cwd=scripts,check=True,stdout=PIPE)
            (data/(name+'.txt')).write_bytes(result.stdout.replace(b'\r\n',b'\n'))
        expected={f.name for f in (ROOT/'data').glob('*.csv')} | {j+'.txt' for j in jobs}
        actual={f.name for f in data.iterdir()}
        if actual != expected:
            sys.exit("Unexpected output list: "+str(expected ^ actual))
        for name in sorted(expected):
            if (data/name).read_bytes()!=(ROOT/'data'/name).read_bytes():
                sys.exit(f"Output mismatch at {name}. Check the recorded software versions.")
        print("All",len(expected),"output files reproduced exactly.",flush=True)
    verify()

if __name__=="__main__":
    main()

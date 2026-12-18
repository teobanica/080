"""Run every exact check in this directory."""
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO and unset PYTHONOPTIMIZE.")
    root = Path(__file__).resolve().parent
    for name in ("laws", "genus", "signed", "arith", "zeta", "laguerre", "positivity"):
        print("\n== %s.py ==" % name, flush=True)
        subprocess.run([sys.executable, "-B", name+".py"], cwd=root, check=True)
    print("\nAll exact checks passed.")


if __name__ == "__main__":
    main()

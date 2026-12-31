"""
Usage: 
python run_tests.py dfm
or
python run_tests.py anuga

Any other pytest args can be appended to the end.
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).parent
UNIT_DIR = ROOT / "unit"
INTEGRATION_DIR = ROOT / "integration"
OK_CODES = (0, 5)    # 5 = nothing collected (e.g. every test skipped for this backend)


def run_pytest(args, env):
    print("\n>> pytest", " ".join(map(str, args)), flush=True)
    return subprocess.run([sys.executable, "-m", "pytest", *map(str, args)],
                          cwd=ROOT, env=env).returncode


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("dfm", "anuga"):
        sys.exit(__doc__)
    backend, extra = sys.argv[1], sys.argv[2:]
    env = {**os.environ, "DYCOVE_BACKEND": backend}

    results = {"unit": run_pytest([UNIT_DIR, *extra], env)}

    # One process per integration file: the DFM BMI library keeps global state,
    # so two models can't live in one process. Kept the same for ANUGA for symmetry.
    for f in sorted(INTEGRATION_DIR.glob("test_*.py")):
        results[f"integration/{f.name} [{backend}]"] = run_pytest([f, *extra], env)

    print("\n=== Summary ===")
    for name, code in results.items():
        print(f"{'ok  ' if code in OK_CODES else 'FAIL'}  {name}")
    sys.exit(0 if all(c in OK_CODES for c in results.values()) else 1)


if __name__ == "__main__":
    main()
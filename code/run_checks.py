"""Run the mathematical verification suite and optional reference calculations."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

CODE = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true",
        help="also recompute the archived CSV and JSON reference values",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without -O or PYTHONOPTIMIZE so mathematical assertions are enabled")
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTEST_DISABLE_PLUGIN_AUTOLOAD"] = "1"
    env["PYTHONPATH"] = str(CODE)
    started = perf_counter()
    tests = sorted(str(path) for path in CODE.glob("test_*.py"))
    subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-q", "-p", "no:cacheprovider", *tests],
        cwd=CODE.parent, env=env, check=True,
    )
    if args.full:
        subprocess.run(
            [sys.executable, "-B", str(CODE / "verify_reference_data.py")],
            cwd=CODE.parent, env=env, check=True,
        )
    print(f"All requested checks passed in {perf_counter() - started:.2f} seconds.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

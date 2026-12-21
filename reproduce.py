"""Reproduce the finite-tree results without overwriting the archived data."""

import difflib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PROGRAMS = ("make_table.py", "check_endpoint.py", "verify_laminates_v2.py")


def compare(name, actual):
    reference = (ROOT / name).read_text(encoding="utf-8")
    if reference != actual:
        diff = difflib.unified_diff(
            reference.splitlines(True), actual.splitlines(True),
            fromfile=name, tofile="regenerated/" + name,
        )
        raise SystemExit("".join(diff))
    print(f"Matched {name}")


def main():
    if not __debug__:
        raise SystemExit("Please run with Python assertions enabled.")
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        for name in PROGRAMS:
            shutil.copyfile(ROOT / name, directory / name)

        def run(*args):
            return subprocess.check_output(
                [sys.executable, "-E", "-B", *args], cwd=directory,
                text=True, encoding="utf-8",
            )

        print(run("make_table.py"), end="")
        compare("tree_moments.csv", (directory / "tree_moments.csv").read_text(encoding="utf-8"))
        compare("verification.txt", run("verify_laminates_v2.py") + run("check_endpoint.py", "22"))


if __name__ == "__main__":
    main()

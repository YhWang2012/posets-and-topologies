"""Regression checks on temporary copies of the certificate data."""
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parent
exe = root / ".lake/build/bin" / ("verify.exe" if os.name == "nt" else "verify")
if not exe.is_file():
    raise SystemExit("Run lake build in the project directory first.")

# The row and column indices below are zero-based.
tests = [
    ("wheels/W22.tsv", 0, 7, "inconsistent known wheel"),
    ("certificates/solution.in", 0, 0, "answer mismatch"),
    ("certificates/target-plan.in", 0, 4, "coefficient 773 failed"),
    ("residues/marks.in", 1, 7, "CRT mismatch on line 1"),
]
for name, i, j, expected in tests:
    with tempfile.TemporaryDirectory() as td:
        temp = Path(td)
        shutil.copytree(root / "data", temp / "data")
        p = temp / "data" / name
        lines = p.read_text(encoding="utf-8").splitlines()
        fields = lines[i].split()
        fields[j] = str(int(fields[j]) + 1)
        lines[i] = " ".join(fields)
        p.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
        run = subprocess.run(
            [exe], cwd=temp, text=True, encoding="utf-8",
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=50,
        )
        if run.returncode <= 0 or "PASS-COMPLETE" in run.stdout or expected not in run.stdout:
            raise RuntimeError(f"Unexpected verifier response for {name}\n{run.stdout[-300:]}")
        print("PASS rejected +1", name, "at line", i + 1, "column", j + 1,
              run.stdout.strip().splitlines()[-1])

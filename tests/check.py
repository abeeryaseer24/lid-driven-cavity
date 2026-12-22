"""Run Re = 100 on a 64 x 64 grid and fail if it drifts away from Ghia et al."""
import csv
import subprocess
import sys
import tempfile

LIMITS = {"u": 0.005, "v": 0.011}     # largest allowed difference at any station

with tempfile.TemporaryDirectory() as out:
    subprocess.run(["./cavity", "100", "64", out], check=True)
    failed = False
    for comp, limit in LIMITS.items():
        with open(f"{out}/Re100_N64_ghia_{comp}.csv") as fh:
            worst = max(abs(float(r["computed"]) - float(r["ghia"])) for r in csv.DictReader(fh))
        ok = worst <= limit
        failed |= not ok
        print(f"{comp}: max difference {worst:.5f}, limit {limit}  {'ok' if ok else 'FAIL'}")

sys.exit(failed)

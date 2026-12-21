"""Compare results/tec_*.csv with results_ref/tec_*.csv (same rows, max |diff| of vtec and stec)."""
from pathlib import Path

import numpy as np
import pandas as pd

REF, NEW = Path("results_ref"), Path("results")
KEYS = ["time", "prn", "arc"]
COLS = ["vtec", "stec"]

ok = True
ref_names = {p.name for p in REF.glob("tec_*.csv")}
new_names = {p.name for p in NEW.glob("tec_*.csv")}
for name in sorted(ref_names ^ new_names):
    print(f"{name}: only in {'results_ref' if name in ref_names else 'results'}")
    ok = False

for name in sorted(ref_names & new_names):
    a, b = pd.read_csv(REF / name), pd.read_csv(NEW / name)
    if len(a) != len(b) or not a[KEYS].equals(b[KEYS]):
        print(f"{name}: rows differ ({len(a)} vs {len(b)})")
        ok = False
        continue
    diffs = []
    for c in COLS:
        if not np.array_equal(a[c].isna(), b[c].isna()):
            print(f"{name}: NaN positions differ in {c}")
            ok = False
        diffs.append((a[c] - b[c]).abs().max())
    ok &= max(diffs) == 0
    print(f"{name}: {len(a):6d} rows  max|dvtec| {diffs[0]:.4f}  max|dstec| {diffs[1]:.4f}")

print("ALL IDENTICAL" if ok else "DIFFERENCES FOUND")

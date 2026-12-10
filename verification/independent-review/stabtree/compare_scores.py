"""Compare the stabilizer-group search (stabtree.cpp) with the primary root scores.

Usage: python3 compare_scores.py
Reads scores-first-74.tsv and scores-remaining-3206.tsv from this folder and
../../root-scores.tsv, and checks that all 3,280 first directions have identical
(haar, strange, joint) scores.
"""
from pathlib import Path

here = Path(__file__).resolve().parent
ref = {}
for line in (here.parent.parent / "root-scores.tsv").read_text().splitlines()[1:]:
    if line.strip():
        d, *scores = line.split()
        ref[d] = scores
mine = {}
for name in ("scores-first-74.tsv", "scores-remaining-3206.tsv"):
    for line in (here / name).read_text().splitlines():
        if line.strip():
            d, *scores = line.split()
            assert d not in mine, f"duplicate direction {d}"
            mine[d] = scores
assert set(mine) == set(ref), "direction sets differ"
bad = [d for d in ref if ref[d] != mine[d]]
print(f"directions: {len(ref)}; mismatches: {len(bad)}")
if bad:
    raise SystemExit("FAIL")
print("PASS")

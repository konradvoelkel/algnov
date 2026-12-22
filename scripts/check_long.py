"""Pairs of classes surviving all computed d_r (r <= R) between which a longer differential is possible by degree. Left out are targets that are a class of
an h_1-tower and the only one in their tridegree. The class a_1^a a_3^i (stem - s = 4i, s >= i) has I-adic filtration 2i, and
a_1^a a_3^i a_4 with a >= 1 (stem - s = 4i + 6, s >= i + 2) has 2i + 1: at most that by the tail of the tower (check_h1.py), at least that
as a product. They are not zero (Andrews-Miller), so nothing hits them.

    python3 -I check_long.py OUT.csv R
"""

import csv, sys

left = {}


def tower(n, f, w):
    s, c = 2 * w - n, 2 * n - 2 * w
    e = c % 4 // 2
    i = (c - 6 * e) // 4
    return i >= 0 and s >= i + 2 * e and f - s == 2 * i + e and left[n, f, w] == 1


for r in csv.DictReader(open(sys.argv[1])):
    n = sum(int(x.split(":")[1]) for c in ("sources", "targets") for x in r[c].split())
    v = int(r["e2"]) - n
    if v:
        left[int(r["stem"]), int(r["f"]), int(r["weight"])] = v
R = int(sys.argv[2])
by = {}
for n, f, w in left:
    by.setdefault((n, w), []).append(f) if not tower(n, f, w) else None
out = [((n, f, w), g - f) for (n, f, w) in sorted(left) if n > 1 for g in by.get((n - 1, w), []) if g - f > R]
from collections import Counter

print("by r:", sorted(Counter(r for _, r in out).items()))
print(f"{len(out)} pairs with a possible d_r, r > {R}", out[:60])
short = [
    ((n, f, w), g - f)
    for (n, f, w) in sorted(left)
    if n > 1
    for g in by.get((n - 1, w), [])
    if 2 <= g - f <= R
]
print(f"(for comparison: {len(short)} pairs with r <= {R}, where the program says there is none)")

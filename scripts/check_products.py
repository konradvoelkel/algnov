"""Compare the ranks of h_0, h_1, h_2 on E_2 with the curated table of Isaksen, Wang and Xu.

usage: check_products.py FOLDER FOLDER-OF-algNovikov-E2.csv

Only degrees where both have the same number of classes, and rows whose targets have names."""

import sys
from collections import Counter, defaultdict

from named import Table, curated, rank

T = Table(sys.argv[1])
STEP = {0: (0, 0), 1: (1, 1), 2: (3, 2)}
R = curated(sys.argv[2], "E2")
at = defaultdict(list)
for n, r in R.items():
    at[int(r["stem"]), int(r["Adams filtration"]), int(r["weight"])].append(n)
c = Counter()
for d, names in sorted(at.items()):
    for i, (dn, dw) in STEP.items():
        texts = [[x for x in R[n][f"h{i}target"].split(" + ") if x] for n in names]
        mine = [T.times(i, x) for x in T.at[d]]
        # Their table ends at stem 110.
        if d[0] + dn > 110 or None in mine or any(x not in R for t in texts for x in t):
            c[f"h{i} not compared"] += 1
            continue
        if len(mine) != len(names) or len(T.at[d[0] + dn, d[1] + 1, d[2] + dw]) != len(
            at[d[0] + dn, d[1] + 1, d[2] + dw]
        ):
            c[f"h{i} not compared"] += 1
            continue
        a, b = rank(mine), rank(texts)
        c[f"h{i}, nonzero" if a or b else f"h{i}, zero", "same" if a == b else "different"] += 1
        if a != b:
            print(d, f"h{i}: ours {a}, theirs {b};", dict(zip(names, texts)))
for k in sorted(c, key=str):
    print(k, c[k])

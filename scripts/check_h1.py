"""On a line of slope one far from the start of the towers E_{R+1} must be h_1^{-1} of the Adams-Novikov E_2:
F_2[alpha_1^{+-1}, alpha_3, alpha_4]/(alpha_4^2) (Andrews-Miller), alpha_i in stem 2i-1 and s = 1.

    python3 -I check_h1.py OUT.csv STEM MAX_S
"""

import csv, sys
from collections import Counter

out, stem, max_s = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
left, tail_k = Counter(), {}
for r in csv.DictReader(open(out)):
    n = sum(int(x.split(":")[1]) for c in ("sources", "targets") for x in r[c].split())
    if int(r["e2"]) > n:
        tail_k.setdefault((int(r["stem"]) - int(r["s"])), {}).setdefault(int(r["s"]), []).append(int(r["k"]))
    left[int(r["stem"]), int(r["s"])] += int(r["e2"]) - n
want = Counter()  # by stem - s
for i in range(stem):
    want[4 * i] += 1  # alpha_3: stem - s = 4
    want[4 * i + 6] += 1  # alpha_4: stem - s = 6
rows = []
for c in range(0, stem, 2):
    got = [left[s + c, s] for s in range(max_s + 1) if s + c <= stem]
    # towers start at s <= about c/4 + 2
    tail = got[c // 4 + 3 :]
    if tail:
        rows.append((c, want[c], sorted(Counter(tail).items())))
print("stem - s, expected, {dimension: how often} on the tail")
print(rows)
bad = [
    (c, s, k)
    for c, by in tail_k.items()
    for s, k in by.items()
    if s >= c // 4 + 4 and c != 2 and k != [2 * (c // 4) if c % 4 == 0 else 2 * ((c - 6) // 4) + 1]
]
print("tail classes whose power of I is not 2i (stem - s = 4i) or 2i + 1 (4i + 6):", bad)

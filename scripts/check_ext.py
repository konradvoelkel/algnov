"""E_2 of the cofibre of tau from Ext over C: coker(tau) + ker(tau), against the program's E_2.

python3 -I check_ext.py OUT.csv motivic-c-large.csv.gz STEM MAX_S
"""

import csv, gzip, sys
from collections import Counter

out, table, stem, max_s = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
want = Counter()
tmax = 0
for r in csv.DictReader(gzip.open(table, "rt")):
    n, f, w = int(r["stem"]), int(r["filtration"]), int(r["weight"])
    tmax = max(tmax, n + f)
    want[n, f, w] += 1
    if r["tau_torsion"]:
        want[n + 1, f - 1, w - int(r["tau_torsion"])] += 1
have = Counter()
for r in csv.DictReader(open(out)):
    have[int(r["stem"]), int(r["f"]), int(r["weight"])] = int(r["e2"])
ok = lambda k: 0 < k[0] <= stem and 2 * k[2] - k[0] <= max_s and k[0] + k[1] <= tmax - 1
bad = sorted((k, have[k], want[k]) for k in set(want) | set(have) if ok(k) and want[k] != have[k])
good = [k for k in want if ok(k) and want[k] == have[k]]
print(
    f"E_2 against Ext over C: {len(good)} tridegrees with {sum(want[k] for k in good)} classes agree, {len(bad)} differ",
    bad[:20],
)

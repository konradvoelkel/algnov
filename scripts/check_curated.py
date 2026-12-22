"""E_2 of the curated table (stem <= 110; "loc" marks the first class of an h_1-tower) against the program, and
the differentials that are not in the machine table.

    python3 -I check_curated.py OUT.csv DIR_OF_6987227 STEM MAX_S
"""

import csv, sys
from collections import Counter, defaultdict

out, d, S, SMAX = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
key = lambda r, f="Adams filtration": (int(r["stem"]), int(r[f]), int(r["weight"]))
ours, src = Counter(), defaultdict(Counter)
for r in csv.DictReader(open(out)):
    ours[key(r, "f")] = int(r["e2"])
    src[key(r, "f")] = Counter({int(a): int(b) for a, b in (x.split(":") for x in r["sources"].split())})
m, md = Counter(), defaultdict(Counter)
for r in csv.DictReader(open(d + "/algNovikov-machine.csv")):
    m[key(r)] += 1
    if r["drinfo"]:
        md[key(r)][int(r["drinfo"])] += 1
plain, again, tower = Counter(), Counter(), Counter()
for r in csv.DictReader(open(d + "/algNovikov-E2.csv")):
    k = key(r)
    if "again" in r["name"]:
        again[k] += 1
    elif r["h1target"] == "loc":
        for j in range(S + 1):
            tower[k[0] + j, k[1] + j, k[2] + j] += 1
    else:
        plain[k] += 1
ok = lambda k, last: 0 < k[0] <= last and 2 * k[2] - k[0] <= SMAX
last = min(S, 110)
keys = sorted(k for k in set(ours) | set(plain) | set(tower) if ok(k, last))
bad = [(k, ours[k], plain[k] + tower[k], again[k]) for k in keys if ours[k] != plain[k] + tower[k]]
print(
    f"curated E_2 to stem {last} without 'again' lines, towers filled in: {len(keys)} tridegrees, {len(bad)} differ",
    bad[:20],
)
missing = [(k, dict(md[k] - src[k])) for k in sorted(md) if ok(k, S) and md[k] - src[k]]
print("published differentials we do not have:", missing)
extra = [(k, src[k] - md[k]) for k in sorted(src) if ok(k, S) and k[1] <= 40 and src[k] - md[k]]
print("differentials not in the machine table, by length:", dict(sum((e for _, e in extra), Counter())))
odd = [
    (k, dict(e), tower[k])
    for k, e in extra
    if k[0] <= last and (set(e) != {2} or e[2] > tower[k] or e[2] > tower[k[0] - 1, k[1] + 2, k[2]])
]
print(f"of these to stem {last}, not a d_2 between classes of h_1-towers: {len(odd)}", odd[:20])

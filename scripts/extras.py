"""Every differential of the program that is not in the machine table and is not a d_2 between h_1-tower classes.
python3 -I extras.py OUT.csv DIR_OF_6987227 STEM"""

import csv, sys
from collections import Counter, defaultdict

out, d, S = sys.argv[1], sys.argv[2], int(sys.argv[3])
key = lambda r, f="Adams filtration": (int(r["stem"]), int(r[f]), int(r["weight"]))
rd = lambda x: Counter({int(a): int(b) for a, b in (y.split(":") for y in x.split())})
R = {key(r, "f"): r for r in csv.DictReader(open(out))}
m, md, mt = defaultdict(list), defaultdict(Counter), defaultdict(Counter)
for r in csv.DictReader(open(d + "/algNovikov-machine.csv")):
    k = key(r)
    m[k].append((r["name"], r["h1target"] == "loc", r["drinfo"]))
    if r["drinfo"]:
        i = int(r["drinfo"])
        md[k][i] += 1
        mt[k[0] - 1, k[1] + i, k[2]][i] += 1
cur = defaultdict(list)
for f in ("E2", "h1periodic-E0"):
    for r in csv.DictReader(open(f"{d}/algNovikov-{f}.csv")):
        cur[key(r)].append((f, r["name"], r["h1target"], r["drinfo"], r["drtarget"]))
beyond = []
n2 = 0
for k in sorted(R):
    if not 0 < k[0] <= S or k[1] > 40:
        continue
    ex = rd(R[k]["sources"]) - md[k]
    for r in sorted(ex):
        t = (k[0] - 1, k[1] + r, k[2])
        # classes of ours in the two tridegrees that the machine table lacks
        a = int(R[k]["e2"]) - len(m[k])
        b = int(R[t]["e2"]) - len(m[t])
        if t[1] > 40:
            beyond.append((k, r))
            continue
        if r == 2 and a >= ex[2] and b >= ex[2]:
            n2 += ex[2]
            continue
        print(
            k,
            f"d_{r} x{ex[r]} s={2 * k[2] - k[0]}; not in the machine table: {a} of {R[k]['e2']} at the source, {b} of {R[t]['e2']} at the target",
        )
        if k[0] <= 110:
            print("    curated source", cur[k][:6], "\n    curated target", cur[t][:6])
        print("    machine source", m[k], "target", m[t])
print("d_2 between classes that the machine table omits:", n2)
print(
    "target above filtration 40, where the machine table ends:",
    Counter(r for _, r in beyond),
    sorted({k[0] for k, _ in beyond}),
)

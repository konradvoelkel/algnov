"""Compare the program's output with the machine table of Isaksen-Wang-Xu (Zenodo 6987227).

    python3 -I compare.py OUT.csv algNovikov-machine.csv STEM MAX_S PRECISION
"""
import csv
import sys
from collections import Counter, defaultdict

out, machine, stem, max_s, precision = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:6])
key = lambda r, f: (int(r["stem"]), int(r[f]), int(r["weight"]))
e2, sources = {}, {}
for r in csv.DictReader(open(out)):
    e2[key(r, "f")] = int(r["e2"])
    sources[key(r, "f")] = Counter({int(a): int(b) for a, b in (x.split(":") for x in r["sources"].split())})
pub, pub_d, loc = Counter(), defaultdict(Counter), set()
for r in csv.DictReader(open(machine)):
    k = key(r, "Adams filtration")
    if k[0] > stem or 2 * k[2] - k[0] > max_s:
        continue
    pub[k] += 1
    if r["h1target"] == "loc":
        loc.add(k)
    if r["drinfo"]:
        pub_d[k][int(r["drinfo"])] += 1
ours = {k: v for k, v in e2.items() if v and k[0] <= stem and k[1] <= 40}
same = [k for k in set(ours) | set(pub) if ours.get(k, 0) == pub[k]]
more = sorted(k for k in ours if ours[k] > pub[k])
less = sorted(k for k in pub if ours.get(k, 0) < pub[k])
print(f"E_2: {len(same)} tridegrees agree ({sum(pub[k] for k in same)} classes); ours larger in {len(more)}, smaller in {len(less)}")
print("smaller:", [(k, ours.get(k, 0), pub[k]) for k in less][:40])
print("larger where the table has the tridegree:", [(k, ours[k], pub[k]) for k in more if pub[k]][:40])
print("larger, not in the table, by (stem - f, or s, f):", len([k for k in more if not pub[k]]))
print([k for k in more if not pub[k]][:60])
bad = [(k, dict(sources.get(k, {})), dict(pub_d.get(k, {}))) for k in sorted(pub) if sources.get(k, Counter()) != pub_d.get(k, Counter())]
print(f"differentials in tridegrees of the table: {sum(sum(c.values()) for c in pub_d.values())} published; differing tridegrees: {len(bad)}")
print(bad[:40])
print("ours by length, in the table's tridegrees:", sorted(sum((sources.get(k, Counter()) for k in pub), Counter()).items()))
print("published by length:", sorted(sum(pub_d.values(), Counter()).items()))

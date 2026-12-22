"""The maps of sphere_map.py against the names of Isaksen, Wang and Xu.

usage: check_sphere_map.py FOLDER names-c-2.json motivic-c-large.csv.gz [-full]

A name x on the bottom cell of their table for the cofibre is the image of the class x of Ext over C, and a name
_x maps to x on the top cell. The names for Ext over C hold up to multiples of tau and classes that a smaller
power of tau kills, so a difference by the image of such classes is no contradiction. On the top cell x stands for tau^(m-1) x: classes that a smaller
power kills drop out, and multiples of tau give classes that only a higher power kills. FOLDER has published-names.csv (match_names.py) and both maps;
with -full those of `sphere_map.py ... exact` are used."""

import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from itertools import combinations

folder = sys.argv[1]
with open(sys.argv[2]) as f:
    sphere = {name: (n, s, i) for n, s, i, name in json.load(f)["rows"]}


torsion, near = {}, defaultdict(list)
with gzip.open(sys.argv[3], "rt") as f:
    for r in csv.DictReader(f):
        x = f"{r['stem']}.{r['filtration']}.{r['index']}"
        torsion[x] = int(r["tau_torsion"] or 10**6)
        near[r["stem"], r["filtration"], r["weight"]].append(x)
        if r["tau_torsion"]:
            w = int(r["weight"]) - int(r["tau_torsion"])
            near["top", r["stem"], r["filtration"], str(w)].append(x)


suffix = sys.argv[4] if len(sys.argv) > 4 else ""


def read(name):
    with open(f"{folder}/{name}.csv") as f:
        return list(csv.DictReader(f))


def terms(text):
    return frozenset() if text == "0" else frozenset(text.split(" + "))


bottom = {r["class"]: r for r in read("bottom-cell" + suffix)}
top = {r["class"]: r for r in read("top-cell" + suffix)}
c = Counter()
for r in read("published-names"):
    on_top = r["cell"] == "T"
    x = sphere.get(r["name"].removeprefix("_") if on_top else r["name"])
    if x is None:
        c[r["cell"], "name not in the table for the sphere"] += 1
        continue
    x = ".".join(map(str, x))
    if r["choices"] != "1":
        c[r["cell"], "name not fixed"] += 1
        continue
    if on_top:
        value = frozenset()
        for y in terms(r["class"]):
            row = top.get(y)
            value = None if value is None or row is None or row["choices"] != "1" else value ^ terms(row["image"])
        want = {x}
    else:
        row = bottom.get(x)
        value = None if row is None or row["choices"] != "1" else terms(row["image"])
        want = terms(r["class"])
    if value is None:
        c[r["cell"], "map open"] += 1
        continue
    if value == want:
        c[r["cell"], "agree"] += 1
        continue
    d = r["stem"], r["f"], r["weight"]
    others = []
    if on_top:
        others = [{y} for y in near["top", str(int(d[0]) - 1), str(int(d[1]) + 1), d[2]] if torsion[y] > torsion[x]]
    else:
        ys = [y for y in near[d] if y != x and torsion[y] < torsion[x]]
        others = [terms(bottom[y]["image"]) for y in ys if y in bottom and bottom[y]["choices"] == "1"]
    allowed = False
    for n in range(1, len(others) + 1):
        for some in combinations(others, n):
            total = frozenset()
            for y in some:
                total ^= frozenset(y)
            allowed |= total == value ^ want
    c[r["cell"], "differ by what the names leave open" if allowed else "DIFFER"] += 1
    if not allowed:
        print(
            r["cell"],
            r["name"],
            d,
            "map",
            set(value),
            "names",
            set(want),
            "torsion",
            torsion[x],
            [torsion[y] for y in near[d]],
        )
for k in sorted(c):
    print(*k, c[k])

"""Compare the names with the machine table of Isaksen, Wang and Xu.

usage: check_machine_names.py FOLDER algNovikov-machine.csv"""

import csv
import re
import sys
from collections import Counter, defaultdict

from named import Table, split

T = Table(sys.argv[1])


def ours(name):
    m = re.fullmatch(r"((?:v\d\^\d+)*)(\[\d+-\d+\])", name)
    return split(" ".join([*(x.removesuffix("^1") for x in re.findall(r"v\d\^\d+", m[1])), m[2]]))


rows = {}
with open(sys.argv[2]) as f:
    for r in csv.DictReader(f):
        rows[ours(r["name"])] = r, (int(r["stem"]), int(r["Adams filtration"]), int(r["weight"]))
at = defaultdict(list)
for x, (_, d) in rows.items():
    at[d].append(x)
c = Counter()
for d, xs in at.items():
    have = T.at[d]
    c["dimension", len(have) == len(xs)] += 1
    c["same names", set(have) == set(xs)] += 1
    for x in xs:
        c["name", x in have] += 1
    if set(have) != set(xs) and c["shown"] < 6:
        c["shown"] += 1
        print(d, "ours", have, "theirs", xs)
# Differentials whose source and target have the same names in both, by leading terms.
own = {}
with open(f"{sys.argv[1]}/differentials.csv") as f:
    for r in csv.DictReader(f):
        if r["r"] != "0":
            lead = [split(r[x].split(" + ")[0]) for x in ("source", "target")]
            own[lead[0], int(r["weight"])] = int(r["r"]), lead[1]
for x, (r, d) in rows.items():
    if r["drinfo"] and (x, d[2]) in own:
        same = own[x, d[2]] == (int(r["drinfo"]), ours(r["drvalue"].split("+")[0]))
        c["differential from a class of the same name to one of the same name", same] += 1
    elif r["drinfo"]:
        c["differential from another name"] += 1
for k in sorted(c, key=str):
    print(k, c[k])

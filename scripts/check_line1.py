"""The 1-line of the limit against the known Ext^{1,2t}(BP_*): cyclic of order 2 for t odd, 4 for t = 2 and
2^{v(t)+2} for t >= 4 even (Novikov; quoted from memory).   python3 -I check_line1.py OUT.csv STEM"""

import csv, sys
from collections import Counter

got = Counter()
for r in csv.DictReader(open(sys.argv[1])):
    if r["s"] == "1":
        got[int(r["weight"])] += int(r["e2"]) - sum(
            int(x.split(":")[1]) for c in ("sources", "targets") for x in r[c].split()
        )
v = lambda t: (t & -t).bit_length() - 1
want = lambda t: 1 if t % 2 else 2 if t == 2 else v(t) + 2
ts = range(1, (int(sys.argv[2]) + 1) // 2 + 1)
print("1-line, weights 1 to", ts[-1], "differ:", [(t, got[t], want(t)) for t in ts if got[t] != want(t)])

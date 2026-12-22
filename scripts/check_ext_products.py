"""The products with h_0, h_1, ... on E_2 of the cofibre of tau against those on Ext over C.

usage: check_ext_products.py FOLDER motivic-c-large.csv.gz STEM

E_2 is an extension of ker(tau) by coker(tau), and h_i maps one extension to another. If h_i has the ranks a on
coker(tau) and b on ker(tau), its rank on E_2 lies between a + b and a + b + m, where m is the smaller of the
dimensions of the kernel of h_i on ker(tau) and of its cokernel on coker(tau). For m = 0 it is known."""

import csv
import gzip
import sys
from collections import Counter, defaultdict

from named import Table, rank

T = Table(sys.argv[1])
last = int(sys.argv[3])
at, rows = defaultdict(list), {}
with gzip.open(sys.argv[2], "rt") as f:
    for r in csv.DictReader(f):
        n, s, i, w = (int(r[x]) for x in ("stem", "filtration", "index", "weight"))
        if n <= last + 1:
            rows[n, s, i] = w, int(r["tau_torsion"] or 0), r
free, torsion = defaultdict(list), defaultdict(list)
for (n, s, i), (w, m, _) in rows.items():
    free[n, s, w].append((n, s, i))
    if m:
        torsion[n + 1, s - 1, w - m].append((n, s, i))


def image(x, i, on_kernel):
    """h_i x modulo tau, or h_i tau^{m-1} x for x with tau^m x = 0."""
    n, s, _ = x
    _, m, r = rows[x]
    out = set()
    for term in filter(None, r[f"h{i}"].split("+")):
        p, _, term = term.rpartition("*")
        power = int(p.removeprefix("tau^") or 0)
        y = n + 2**i - 1, s + 1, int(term)
        if on_kernel:
            if rows[y][1] == m + power:
                out ^= {y}
        elif power == 0:
            out ^= {y}
    return out


c = Counter()
for d in set(free) | set(torsion):
    n, f, w = d
    if not 0 < n <= last or 2 * w - n >= 39:
        continue
    for i in range(7):
        e = n + 2**i - 1, f + 1, w + 2**i // 2
        if e[0] > last or not T.at[d] or not T.at[e]:
            continue
        mine = [T.times(i, x) for x in T.at[d]]
        if None in mine:
            c[f"h{i} not compared"] += 1
            continue
        a, b = rank([image(x, i, False) for x in free[d]]), rank([image(x, i, True) for x in torsion[d]])
        m = min(len(torsion[d]) - b, len(free[e]) - a)
        r = rank(mine)
        kind = ("known" if m == 0 else "between bounds") + (", nonzero" if a + b or r else ", zero")
        ok = a + b <= r <= a + b + m
        c[f"h{i} rank {kind}", ok] += 1
        if not ok and c["shown"] < 8:
            c["shown"] += 1
            print(d, f"h{i}: ours {r}, expected {a}+{b} to +{m}", [(x, rows[x]) for x in free[d] + torsion[d]])
for k in sorted(c, key=str):
    print(k, c[k])

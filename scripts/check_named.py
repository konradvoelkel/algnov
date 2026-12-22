"""Consistency of the named classes: python3 check_named.py FOLDER TABLE.csv

The classes are as many as the table says; the ends of the differentials and the cycles span E_2, and every
the h_i commute; and d_2(h_i x) = h_i d_2(x) + h_0 h_{i-1}^2 x, where the last term is there for i > 3."""

import csv
import sys
from collections import Counter, defaultdict

from named import Table, rank, total

T = Table(sys.argv[1])
c = Counter()
with open(sys.argv[2]) as f:
    for r in csv.DictReader(f):
        d = tuple(int(r[x]) for x in ("stem", "f", "weight"))
        c["dimension", len(T.at[d]) == int(r["e2"])] += d[0] > 0


def mul(i, x):
    out = frozenset()
    for y in x:
        z = T.times(i, y)
        if z is None:
            return None
        out ^= z
    return out


pairs = defaultdict(list)
with open(f"{sys.argv[1]}/differentials.csv") as f:
    for r in csv.DictReader(f):
        d = tuple(int(r[x]) for x in ("stem", "f", "weight"))
        pairs[d].append((int(r["r"]), total(r["source"]), total(r["target"]) if r["target"] else frozenset()))
last = max(d[0] for d in T.at)
for d, xs in list(T.at.items()):
    if 0 < d[0] and xs and d[1] <= d[2]:
        ok = rank([s for _, s, _ in pairs[d]]) == len(xs)
        c["sources and cycles span", ok] += 1
for x in T.towers:
    for i in range(8):
        for j in range(i):
            a, b = T.times(i, (x, 0)), T.times(j, (x, 0))
            a, b = (None if y is None else mul(z, y) for y, z in ((a, j), (b, i)))
            if a is not None and b is not None:
                c[f"h{j} h{i} = h{i} h{j}", a == b] += bool(a or b)


def solve(basis, x):
    """x in terms of the sources of all pairs of a degree: the d_2 of it."""
    rows, out, x = {}, frozenset(), x
    for s, t in basis:
        while s and max(s) in rows:
            p, q = rows[max(s)]
            s, t = s ^ p, t ^ q
        if s:
            rows[max(s)] = s, t
    while x:
        p, q = rows[max(x)]
        x, out = x ^ p, out ^ q
    return out


for d, ps in pairs.items():
    d2 = [(s, t if r == 2 else frozenset()) for r, s, t in ps]
    for s, t in d2:
        for i in range(8):
            y = mul(i, s)
            if not y:
                continue
            z = mul(i, t)
            if z is not None and i > 3:
                more = mul(0, mul(i - 1, mul(i - 1, s) or frozenset()) or frozenset())
                z = z ^ more
            e = (d[0] + (2**i - 1), d[1] + 1, d[2] + (2**i) // 2)
            if z is None or e[1] > e[2] or not pairs.get(e):
                continue
            ok = solve([(a, b if r == 2 else frozenset()) for r, a, b in pairs[e]], y) == z
            c[f"d2(h{i} x) by the Leibniz rule", ok] += 1
            if not ok:
                print(
                    "no Leibniz rule:",
                    d,
                    f"h{i}",
                    set(s),
                    "d2",
                    set(t),
                    "but d2 of the product is",
                    set(solve([(a, b if r == 2 else frozenset()) for r, a, b in pairs[e]], y)),
                    "at",
                    e,
                    "out of",
                    len(T.at[e]),
                    rank([a for _, a, _ in pairs[e]]),
                )
for k in sorted(c, key=str):
    print(k, c[k])

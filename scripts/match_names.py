"""Find the names of Isaksen, Wang and Xu among the named classes.

usage: match_names.py FOLDER FOLDER-OF-algNovikov-E*.csv [OUT.csv [LAST-STEM]]

A name can be any class of its degree whose products with h_0, h_1, h_2 and whose differential fit those of the
published table. Start with all nonzero classes and remove what does not fit, until nothing changes."""

import csv
import sys
from collections import Counter, defaultdict

from named import Table, curated, total

T = Table(sys.argv[1])
STEP = {0: (0, 0), 1: (1, 1), 2: (3, 2)}
INF = 99

LAST = int(sys.argv[4]) if len(sys.argv) > 4 else 110


def page(name):
    return curated(sys.argv[2], name, LAST)


R = page("E2")
# The differential of a name is in the file of the page where it happens; "" for a permanent cycle, "?" if the
# files do not say.
D = {n: ("?", "") for n in R}
for n in page("Einfty"):
    D[n] = "", ""
for file in ("E5", "E4", "E3", "E2"):
    for n, r in page(file).items():
        if r["drinfo"]:
            D[n] = r["drinfo"], r["drtarget"]
where = {n: (int(r["stem"]), int(r["Adams filtration"]), int(r["weight"])) for n, r in R.items()}
bit = {d: {x: 1 << i for i, x in enumerate(xs)} for d, xs in T.at.items()}


def mask(d, x):
    out = 0
    for y in x:
        out ^= bit[d][y]
    return out


def linear(images, v):
    out = 0
    while v:
        low = v & -v
        out ^= images[low.bit_length() - 1]
        v ^= low
    return out


def target_degree(d, i):
    return d[0] + STEP[i][0], d[1] + 1, d[2] + STEP[i][1]


products = {}
for d in set(where.values()):
    for i in STEP:
        images = [T.times(i, x) for x in T.at[d]]
        products[d, i] = None if None in images else [mask(target_degree(d, i), y) for y in images]

raw = defaultdict(list)
with open(f"{sys.argv[1]}/differentials.csv") as f:
    for r in csv.DictReader(f):
        d = int(r["stem"]), int(r["f"]), int(r["weight"])
        n = int(r["r"])
        e = d[0] - 1, d[1] + n, d[2]
        if n and e not in bit:
            continue  # the target lies beyond the last s of the table
        raw[d].append((n or INF, mask(d, total(r["source"])), mask(e, total(r["target"])) if n else 0))
echelon, images = {}, defaultdict(list)
for d, pairs in raw.items():
    # Longer differentials first, so that the length for a combination is the least one in it.
    rows = {}
    for n, s, t in sorted(pairs, reverse=True):
        if n != INF:
            images[d[0] - 1, d[1] + n, d[2]].append((n, t))
        parts = {n: t}
        while s and s.bit_length() in rows:
            s2, parts2 = rows[s.bit_length()]
            s ^= s2
            for m, t2 in parts2.items():
                parts[m] = parts.get(m, 0) ^ t2
        if s:
            rows[s.bit_length()] = s, parts
    echelon[d] = rows


def span(vectors):
    out = {0}
    for v in vectors:
        if v not in out:
            out |= {v ^ x for x in out}
    return out


def differential(d, v):
    """(r, d_r(v)) for the first r with d_r(v) != 0, or (INF, 0); None if not known."""
    parts = {}
    while v:
        if v.bit_length() not in echelon.get(d, {}):
            return None
        s, own = echelon[d][v.bit_length()]
        v ^= s
        for n, t in own.items():
            parts[n] = parts.get(n, 0) ^ t
    for n in sorted(parts):
        if n == INF:
            break
        e = d[0] - 1, d[1] + n, d[2]
        if parts[n] not in span(t for m, t in images[e] if m < n):
            return n, parts[n]
    return INF, 0


names_at = defaultdict(list)
for n, d in where.items():
    names_at[d].append(n)
C = {n: set(range(1, 1 << len(T.at[d]))) for n, d in where.items()}
c = Counter()
for d, ns in names_at.items():
    c["degrees"] += 1
    c["degrees with as many classes", len(T.at[d]) == len(ns)] += 1
constraints = []
for n, r in R.items():
    d = where[n]
    for i in STEP:
        text = r[f"h{i}target"]
        if products[d, i] is None or target_degree(d, i)[0] > LAST:
            c[f"h{i} out of range"] += 1
        elif text != "loc" and all(x in R for x in text.split(" + ") if x):
            constraints.append((n, i, [x for x in text.split(" + ") if x]))
        else:
            constraints.append((n, i, None))  # not zero, but not named
    if D[n][0].isdigit() or not D[n][0]:
        ts = [x for x in D[n][1].split(" + ") if x]
        constraints.append((n, "d", ts if all(x in R for x in ts) else None))


def sums(names):
    out = {0}
    for x in names:
        out = {a ^ b for a in out for b in C[x]}
        if len(out) > 5000:
            return None
    return out


contradictions = []
dropped = set()
while True:
    changed = False
    for number, (n, i, targets) in enumerate(constraints):
        if number in dropped:
            continue
        d = where[n]
        if i == "d":
            r = int(D[n][0] or INF)
            value = {v: differential(d, v) for v in C[n]}
            if r == INF:
                good = {v for v, x in value.items() if x is None or x[0] == INF}
            else:
                e = d[0] - 1, d[1] + r, d[2]
                want = sums(targets) if targets is not None else None
                lower = span(t for m, t in images[e] if m < r)
                good = {
                    v
                    for v, x in value.items()
                    if x is None or x[0] == r and (want is None or any(x[1] ^ u in want for u in lower))
                }
        else:
            value = {v: linear(products[d, i], v) for v in C[n]}
            want = sums(targets) if targets is not None else None
            good = {v for v, x in value.items() if (x != 0 if want is None else x in want)}
        if not good:
            dropped.add(number)
            contradictions.append((d, n, i, targets, D[n] if i == "d" else R[n][f"h{i}info"]))
            continue
        if len(good) < len(C[n]):
            C[n], changed = good, True
        if i != "d" and targets and len(targets) == 1:
            back = C[targets[0]] & {value[v] for v in good}
            if back and len(back) < len(C[targets[0]]):
                C[targets[0]], changed = back, True
    for ns in names_at.values():
        fixed = span(next(iter(C[n])) for n in ns if len(C[n]) == 1)
        for n in ns:
            if len(C[n]) > 1 and C[n] - fixed and C[n] & fixed:
                C[n], changed = C[n] - fixed, True
    if not changed:
        break
for n, d in where.items():
    size = len(C[n])
    c["names"] += 1
    c["one class" if size == 1 else "several classes"] += 1
    c["one class, alone in its degree"] += len(T.at[d]) == 1
c["conditions"] = len(constraints)
c["conditions that fail"] = len(contradictions)
for x in contradictions:
    print("does not fit:", *x)
for k, v in c.items():
    print(k, v)
print("choices left:", sorted(Counter(len(C[n]) for n in C).items()))
if len(sys.argv) > 3:
    with open(sys.argv[3], "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["name", "stem", "f", "weight", "cell", "choices", "class"])
        for n, d in where.items():
            v = min(C[n], key=lambda v: (v.bit_count(), v))
            parts = [x for x in T.at[d] if bit[d][x] & v]
            text = " + ".join(("" if not a else "v0 " if a == 1 else f"v0^{a} ") + m for m, a in parts)
            w.writerow([n, *d, R[n]["cell"], len(C[n]), text])

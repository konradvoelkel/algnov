"""Compares the groups written by `algnov groups` with (1) the table of the spectral sequence and (2) the published E_infinity
page of Isaksen, Wang and Xu (algNovikov-Einfty.csv, Zenodo 6987227) with its hidden extensions.

usage: check_groups.py GROUPS.csv TABLE.csv [algNovikov-Einfty.csv]

A comparison never needs a name. From the published list, in each tridegree or bidegree: the group with one generator for each
class and a relation 2x = target for each h0 entry, and the maps given by the h1 and h2 entries. Compared are the type of the
group and the orders of the images. An entry fixes a product only up to higher filtration, so a difference is a question first.
"""

import collections
import csv
import sys


def span(vectors, orders):
    """Size (log 2) of the subgroup of the sum of Z/2^e spanned by the vectors."""
    rows = [list(v) for v in vectors]
    # relations 2^e e_i, then echelon over Z_(2) by the least valuation
    n = len(orders)
    rows += [[(1 << orders[i]) if i == j else 0 for j in range(n)] for i in range(n)]
    total = sum(orders)
    big = 1 << 70

    def val(x):
        return (x & -x).bit_length() - 1 if x else 99

    size = 0
    for c in range(n):
        rows = [r for r in rows if any(r)]
        pivot = min((r for r in rows if r[c]), key=lambda r: val(r[c]))
        rows.remove(pivot)
        v = val(pivot[c])
        inv = pow(pivot[c] >> v, -1, big)
        for r in rows:
            if r[c]:
                k = (r[c] >> v) * inv
                for j in range(c, n):
                    r[j] = (r[j] - k * pivot[j]) % big
        size += v
    return total - size


def read_groups(path):
    out = {}
    for r in csv.DictReader(open(path)):
        e = [int(x) for x in r["exponents"].split()]
        filtered = [(int(k), [int(x) for x in v.split()]) for k, v in (x.split(":") for x in r["filtered"].split(";"))]
        maps = {}
        for f in ("eta", "nu", "sigma"):
            maps[f] = None if r[f] == "?" else [[int(x) for x in v.split()] for v in r[f].split(";")]
        out[int(r["stem"]), int(r["s"])] = (e, filtered, maps)
    return out


def power(filtered, k):
    """Generators of the subgroup of filtration at least k."""
    return [[x << max(0, k - j) for x in v] for j, v in filtered]


def main():
    groups = read_groups(sys.argv[1])
    last = max(n for n, _ in groups)
    alive = collections.Counter()
    for r in csv.DictReader(open(sys.argv[2])):
        n, s, f = int(r["stem"]), int(r["s"]), int(r["f"])
        ends = sum(int(x.split(":")[1]) for c in ("sources", "targets") for x in r[c].split())
        if 0 < n <= last and s >= 1:
            alive[n, s, f] += int(r["e2"]) - ends
    alive = +alive
    have = collections.Counter()
    for (n, s), (e, filtered, _) in groups.items():
        sizes = [span(power(filtered, k), e) for k in range(0, 72)]
        assert sizes[0] == sum(e) and sizes[-1] == 0
        for k in range(71):
            if sizes[k] > sizes[k + 1]:
                have[n, s, k] = sizes[k] - sizes[k + 1]
    print(f"groups: {len(groups)}, E_infinity degrees: {len(alive)}, different: {len(set(alive.items()) ^ set(have.items()))}")
    if len(sys.argv) < 4:
        return
    classes = collections.defaultdict(list)
    where, info = {}, {}
    for r in csv.DictReader(open(sys.argv[3])):
        n, f, w = int(r["stem"]), int(r["Adams filtration"]), int(r["weight"])
        where[r["name"]] = (n, 2 * w - n)
        classes[n, 2 * w - n].append(r["name"])
        info[r["name"]] = r
    # The multiples by eta of the classes marked "loc" are not listed: x, eta x, eta^2 x, ...
    for name in [x for x in info if info[x]["h1target"] == "loc"]:
        n, s = where[name]
        r, old = info[name], name
        for i in range(1, last + 4 - n):
            new = f"{name} * eta^{i}"
            where[new] = (n + i, s + i)
            classes[n + i, s + i].append(new)
            info[new] = dict.fromkeys(r, "")
            info[old] = {**info[old], "h1target": new}
            old = new
    top = int(sys.argv[4]) if len(sys.argv) > 4 else last
    count = collections.Counter()
    ours_length = {d: sum(e) for d, (e, _, _) in groups.items()}
    complete = {d for d in classes if len(classes[d]) == ours_length.get(d, 0)}
    count["bidegrees with all classes in the published list"] = sum(1 for d in complete if d[0] <= top)
    count["bidegrees not complete there"] = sum(1 for d in ours_length if d[0] <= top and d not in complete)

    def targets(name, column):
        text = info[name][column]
        # A name can contain a plus sign, as P(A+A').
        parts = [text] if text in where else [p.strip() for p in text.split("+")] if text else []
        lost.update(p for p in parts if p not in where)
        return [p for p in parts if p in where]

    bad, lost = [], set()
    for d in sorted(complete):
        if not 0 < d[0] <= top:
            continue
        names = classes[d]
        # orders: a chain x, 2x, 4x, ... by the first target; the type of Z^names/(2x - target)
        rel = []
        for i, x in enumerate(names):
            row = [0] * len(names)
            row[i] = 2
            for y in targets(x, "h0target"):
                row[names.index(y)] -= 1
            rel.append(row)
        kind = smith(rel)
        ours = sorted(groups[d][0])
        count["groups compared"] += 1
        hidden = any(info[x]["h0info"] == "h" for x in names)
        count["of these with a hidden 2-extension"] += hidden
        if kind != ours:
            bad.append((d, "group", kind, ours))
        for f, column, tag, by in (("eta", "h1target", "h1info", 1), ("nu", "h2target", "h2info", 3)):
            t = (d[0] + by, d[1] + 1)
            m = groups[d][2][f]
            if m is None or t[0] > top or t[1] > max(s for _, s in groups) or (t not in complete and t in ours_length):
                continue
            if t not in groups:
                rank = 0
            else:
                rank = span(m, groups[t][0]) if any(map(any, m)) else 0
            theirs = 0
            if t in classes:
                other = classes[t]
                rel2 = []
                for i, x in enumerate(other):
                    row = [0] * len(other)
                    row[i] = 2
                    for y in targets(x, "h0target"):
                        row[other.index(y)] -= 1
                    rel2.append(row)
                img = []
                for x in names:
                    row = [0] * len(other)
                    for y in targets(x, column):
                        if y in other:
                            row[other.index(y)] += 1
                    img.append(row)
                theirs = sum(smith(rel2)) - sum(smith(rel2 + img))
            count[f"{f}: maps compared"] += 1
            count[f"{f}: with a hidden extension"] += any(info[x][tag] == "h" for x in names)
            count[f"{f}: not zero"] += rank > 0
            if rank != theirs:
                bad.append((d, f, theirs, rank))
    for k, v in count.items():
        print(f"{k}: {v}")
    print("targets not in the list:", sorted(lost))
    print("different:", len(bad))
    for b in bad:
        print("  ", *b)


def smith(rows):
    """Exponents > 0 of the 2-part of the cokernel, the rows being the relations."""
    rows = [list(r) for r in rows]
    n = len(rows[0]) if rows else 0
    out = []
    columns = list(range(n))
    while columns:
        best = min(((r[c] & -r[c], i, c) for i, r in enumerate(rows) for c in columns if r[c]), default=None)
        assert best, "not finite"
        p, i, c = best
        pivot = rows.pop(i)
        u = pivot[c] // p
        for r in rows:
            if r[c]:
                k = r[c] // p
                for j in columns:
                    r[j] = r[j] * u - k * pivot[j]
        columns.remove(c)
        if p > 1:
            out.append(p.bit_length() - 1)
    return sorted(out)


main()

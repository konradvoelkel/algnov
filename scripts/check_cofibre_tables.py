"""Check what cofibre_tables.py wrote: check_cofibre_tables.py OUT TABLE.txt SPHERE

OUT has the folders C2, Ceta and Cnu, SPHERE is what cmot_basis.py wrote. Only the files are read. For each complex:

1. Every degree in which the long exact sequence of h = h_0, h_1, h_2 on `cmot`'s E_2 of the sphere modulo tau gives a class is there,
   with the dimensions coker h (bottom cell) and ker h (top cell), and there is no other.
2. The two cell maps are exact: j h = 0, p j = 0, the kernel of j is the image of h, the image of p the kernel of h.
3. j and p are linear over h_0, ..., h_3.
4. j and p commute with all d_r, up to targets of shorter differentials.
5. d_r is linear over h_0, ..., h_3 in the same sense.
6. d_r vanishes on the classes in permanent.csv, and these and the sources are a basis.
7. The products with h_0, ..., h_3 commute and satisfy h_0 h_1 = h_1 h_2 = h_2 h_3 = 0, h_0^2 h_2 = 0, h_0 h_2^2 = 0, h_1 h_3^2 = 0 and
   h_1^2 h_3 = h_2^3, the relations of these classes modulo tau."""

import csv
import sys
from collections import Counter, defaultdict

from check_cmot_basis import solve, sums, total
from cmot_basis import rank, read_cmot, up

COMPLEXES = {"C2": (0, 1, 0), "Ceta": (1, 2, 1), "Cnu": (2, 4, 2)}


def read(path):
    with open(path) as f:
        for r in csv.DictReader(f):
            yield tuple(int(r[x]) for x in ("stem", "filtration", "weight")), r


def pages(folder):
    """The rows (page, source, target, shorter targets) of a basis of each degree; page 0 for no differential."""
    rows = defaultdict(list)
    for key, r in read(f"{folder}/differentials.csv"):
        rows[key].append((int(r["page"]), total(r["source"]), total(r["target"]), sums(r["target_modulo"])))
    for key, r in read(f"{folder}/permanent.csv"):
        rows[key].append((0, total(r["class"]), frozenset(), []))
    return rows


def apply(f, x):
    """The sum of f over x, None if a value is missing or not known."""
    if x is None:
        return None
    out = set()
    for k in x:
        y = f(k)
        if y is None:
            return None
        out ^= y
    return out


def natural(count, name, source, target, move, f, last):
    """f(d_r x) = d_r(f x) for a map f(key, k) of the bases, to the degree move(key)."""
    hit = defaultdict(list)
    for key, here in target.items():
        for page, _, y, _ in here:
            if page:
                hit[key[0] - 1, key[1] + page, key[2]].append((page, y))
    for key, here in source.items():
        to = move(key)
        for page, x, y, _ in here:
            fx = apply(lambda k: f(key, k), x)
            end = key[0] - 1, key[1] + page, key[2]
            fy = apply(lambda k: f(end, k), y) if page else set()
            unknown = fx and any(r[1] is None or r[2] is None for r in target[to])
            if fx is None or fy is None or None in (x, y) or unknown or None in [z for _, z in hit[to[0] - 1, to[1] + page, to[2]]]:
                count[name + ": outside"] += 1
                continue
            parts = [target[to][j] for j in solve([r[1] for r in target[to]], fx)] if fx else []
            if not page:
                assert all(q == 0 for q, *_ in parts), (name, key, "a permanent class goes to one that is not")
                count[name + ": permanent"] += 1
                continue
            assert all(q == 0 or q >= page for q, *_ in parts), (name, key, page)
            goal = set(fy)
            for q, _, z, _ in parts:
                if q == page:
                    goal ^= z
            to_end = to[0] - 1, to[1] + page, to[2]
            shorter = [z for q, z in hit[to_end] if q < page]
            assert not goal or solve(shorter, goal) is not None, (name, key, page, sorted(x))
            count[name + ": d_r"] += 1
            count[name + ": d_r, not 0 = 0"] += bool(fy)


def check(out, name, at, h, sphere, last):
    i, dn, dw = COMPLEXES[name]
    count = Counter()
    above = lambda key: (key[0] + dn, key[1], key[2] + dw)
    below = lambda key: (key[0] - dn, key[1], key[2] - dw)
    mine = {key: r for key, r in read(f"{out}/{name}/degrees.csv")}
    j = {(key, int(r["generator"])): total(r["image"]) for key, r in read(f"{out}/{name}/bottom.csv")}
    p = {(key, int(r["class"])): total(r["image"]) for key, r in read(f"{out}/{name}/top.csv")}
    times_m = {(n, key, int(r["class"])): total(r[f"h{n}"]) for key, r in read(f"{out}/{name}/products.csv") for n in range(4)}

    def times_s(n, key, k):
        return h.get((n, key[1], key[0] + key[1], k), set()) if up(key, n)[0] <= last else None

    numbers = defaultdict(list)
    for key, c in p:
        numbers[key].append(c)
    # 1.
    listed = lambda key: key[1] <= 40 or (key[0], key[2]) not in ((0, 0), (dn, dw))
    keys = {k for k in at if k[0] <= last} | {above(k) for k in at if k[0] + dn <= last}
    for key in keys:
        if not listed(key):
            assert key not in mine
            count["1. degrees in towers above filtration 40, not listed"] += 1
            continue
        under = up(key, i, -1)
        coker = len(at.get(key, ())) - rank([times_s(i, under, k) for k in at.get(under, ())])
        there = below(key)
        ker = len(at.get(there, ())) - rank([h.get((i, there[1], there[0] + there[1], k), set()) for k in at.get(there, ())])
        have = mine.pop(key, None)
        assert (int(have["bottom"]), int(have["top"])) == (coker, ker) if have else coker + ker == 0, (name, key, coker, ker, have)
        assert not have or int(have["dimension"]) == coker + ker
        count["1. degrees with the right dimensions"] += bool(have)
        count["1. of these with differentials complete"] += bool(have) and have["differentials"] in ("complete", "h1")
        # 2.
        images = [j[key, k] for k in at.get(key, ()) if (key, k) in j]
        assert len(images) == len(at.get(key, ())), key
        tops = [p[key, c] for c in numbers[key]]
        assert len(tops) == coker + ker
        if None in images + tops:
            count["2. degrees with an unknown name"] += 1
            continue
        count["2. degrees where the maps are exact"] += 1
        assert rank(images) == coker
        for k in at.get(under, ()):
            assert not apply(lambda g: j[key, g], times_s(i, under, k)), (name, key)
        for x in images:
            assert not apply(lambda c: p[key, c], x), (name, key)
        assert rank(tops) == ker
        for x in tops:
            assert not apply(lambda k: h.get((i, there[1], there[0] + there[1], k), set()), x), (name, key)
    assert not mine, (name, list(mine)[:3])

    # 3.
    def linear(label, maps, first, second, move):
        for (key, k), y in maps.items():
            if y is None:
                count[label + ": outside"] += 4
                continue
            for n in range(4):
                product, right = first(n, key, k), apply(lambda c: second(n, move(key), c), y)
                left = None if product is None else apply(lambda c: maps.get((up(key, n), c)), product)
                if left is None or right is None:
                    count[label + ": outside"] += 1
                    continue
                assert left == right, (name, label, key, k, n, left, right)
                count[label] += 1
                count[label + ", not 0 = 0"] += bool(left)

    module = lambda n, key, k: times_m.get((n, key, k))
    linear("3. j linear", j, times_s, module, lambda key: key)
    linear("3. p linear", p, module, times_s, below)

    # 4., 5. and 6.
    rows, theirs = pages(f"{out}/{name}"), pages(sphere)
    for key, here in rows.items():
        if all(x is not None for _, x, *_ in here):
            count["6. degrees where these are a basis"] += 1
            assert rank([x for _, x, *_ in here]) == len(here), key
    count["6. classes proved permanent"] = sum(r["zero_through"] == "all" for _, r in read(f"{out}/{name}/permanent.csv"))
    count["6. classes with d_r = 0 for r <= R only"] = sum(r["zero_through"] != "all" for _, r in read(f"{out}/{name}/permanent.csv"))
    theirs = defaultdict(list, {k: v for k, v in theirs.items() if k[0] <= last})
    natural(count, "4. j", theirs, rows, lambda k: k, lambda key, k: j.get((key, k)), last)
    natural(count, "4. p", rows, theirs, below, lambda key, k: p.get((key, k)), last)
    for n in range(4):
        natural(count, "5. linear", rows, rows, lambda k, n=n: up(k, n), lambda key, k, n=n: module(n, key, k), last)
    # 7.
    def word(ns, key, x):
        for n in ns:
            x, key = x and apply(lambda k, n=n, key=key: module(n, key, k), x), up(key, n)
            if x is None:
                return None
        return x

    equal = [((a, b), (b, a)) for a in range(4) for b in range(a)] + [((1, 1, 3), (2, 2, 2))]
    zero = [(0, 1), (1, 2), (2, 3), (0, 0, 2), (0, 2, 2), (1, 3, 3)]
    for key, k in p:
        for left, right in equal + [(w, None) for w in zero]:
            x, y = word(left, key, {k}), set() if right is None else word(right, key, {k})
            if x is None or y is None:
                count["7. relations: outside"] += 1
                continue
            assert x == y, (name, key, k, left, right)
            count["7. relations"] += 1
            count["7. relations, not 0 = 0"] += bool(x)
    print(name)
    for line in sorted(count):
        print(f"  {line}: {count[line]}")


def main():
    out, table, sphere = sys.argv[1:4]
    at, h = read_cmot(table)
    last = max(key[0] for key, _ in read(f"{out}/C2/degrees.csv"))
    for name in COMPLEXES:
        check(out, name, at, h, sphere, last)


if __name__ == "__main__":
    main()

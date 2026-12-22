"""The maps Ext over C -> E_2 of the cofibre of tau -> Ext over C from a chain map.

usage: exact_map.py FOLDER TABLE.txt motivic-c-large.csv.gz VALUES.csv

TABLE.txt is the output of `cmot` (generators and the terms of the differential without operations), VALUES.csv that of
`algnov chain-map`: for each named class the generators on which it is not zero. A class over C is a set of generators at
tau = 1; its image is the part of least weight. The second map is the coboundary divided by tau. Writes
FOLDER/bottom-exact.csv and FOLDER/top-exact.csv in the format of sphere_map.py and compares them with its files."""

import csv
import gzip
import os
import sys
from collections import Counter, defaultdict


class Classes:
    """The classes of one bidegree as in cmot_table.py: a basis of the cocycles by leading bit, bits by falling weight."""

    def __init__(self, weights):
        order = sorted(range(len(weights)), key=lambda j: (-weights[j], j))
        self.bit = {j: b for b, j in enumerate(order)}
        self.w = [weights[j] for j in order]
        self.pivot = {}

    def express(self, x, weight):
        out = []
        while x:
            b = x.bit_length() - 1
            cocycle, kill, index = self.pivot[b]
            p = self.w[b] - weight
            assert p >= 0
            if kill is None or p < kill:
                out.append((p, index))
            x ^= cocycle
        return out


def read(path, last):
    """The classes in all bidegrees with stem + filtration <= last, and the coboundary of each generator."""
    weights, delta = defaultdict(dict), defaultdict(list)
    with open(path) as f:
        for line in f:
            p = line.split()
            if p[0] in "GD" and int(p[2]) <= last:
                if p[0] == "G":
                    s, t, k, w = map(int, p[1:])
                    weights[s, t][k] = w
                else:
                    s, t, k, j, _ = map(int, p[1:])
                    delta[s - 1, t].append((j, k))
    ext = {key: Classes([w[k] for k in range(len(w))]) for key, w in weights.items()}
    columns = {}
    for (s, t), source in sorted(ext.items()):
        target = ext.get((s + 1, t))
        images = [0] * len(source.w)
        for j, k in delta[s, t]:
            images[source.bit[j]] ^= 1 << target.bit[k]
        columns[s, t] = images
        reduced = {}
        for b, y in enumerate(images):
            x = 1 << b
            while y and (c := y.bit_length() - 1) in reduced:
                y, x = y ^ reduced[c][0], x ^ reduced[c][1]
            if y:
                c = y.bit_length() - 1
                reduced[c] = (y, x)
                target.pivot[c] = (y, target.w[c] - source.w[b], None)
            else:
                source.pivot.setdefault(b, (x, None, None))
    for c in ext.values():
        for index, b in enumerate(sorted(c.pivot)):
            c.pivot[b] = (*c.pivot[b][:2], index)
    return ext, columns


def compare(folder, name, exact):
    path = f"{folder}/{name}-cell.csv"
    if not os.path.exists(path):
        return
    c = Counter()
    with open(path) as f:
        for r in csv.DictReader(f):
            key = int(r["stem"]), int(r["f"]), int(r["weight"]), r["class"]
            if key not in exact:
                c["outside the range"] += 1
                continue
            have = frozenset(exact[key]) - {"0"}
            known = [frozenset(x.split(" + ")) - {"0"} for x in [r["image"], *r["other"].split(" | ")] if x]
            if r["choices"] == "1":
                c["one image: agrees" if known == [have] else "one image: DIFFERS"] += 1
                if known != [have]:
                    print(name, key, "exact", sorted(have), "partial", r["image"])
            elif r["choices"] == "many" or int(r["choices"]) > 8:
                c["many images: now settled"] += 1
            else:
                c["several images: one of them" if have in known else "several images: NONE of them"] += 1
    print(name, dict(c))


def main():
    folder, table, atlas, values = sys.argv[1:]
    named = defaultdict(list)
    with open(values) as f:
        for r in csv.DictReader(f):
            gens = [int(x) for x in r["generators"].split("+") if x]
            named[int(r["stem"]), int(r["f"]), int(r["weight"])].append((r["class"], gens))
    last = max(n + f for n, f, _ in named)
    ext, columns = read(table, last)

    # The indices must be those of the table in the atlas.
    have = {}
    for (s, t), c in ext.items():
        for b, (_, kill, index) in c.pivot.items():
            have[t - s, s, index] = c.w[b], kill
    with gzip.open(atlas, "rt") as f:
        want = {
            (int(r["stem"]), int(r["filtration"]), int(r["index"])): (
                int(r["weight"]),
                int(r["tau_torsion"]) if r["tau_torsion"] else None,
            )
            for r in csv.DictReader(f)
            if int(r["stem"]) + int(r["filtration"]) < last
        }
    # In the last degree the torsion is not known yet: the coboundaries come from generators of the same degree t.
    assert want == {k: v for k, v in have.items() if k[0] + k[1] < last}, "the classes are not those of the atlas"

    bottom, top = {}, {}
    for (n, f, w), classes in named.items():
        c = ext.get((f, n + f))
        rows = {}  # leading bit -> (value on the generators, set of names)
        for j, (_, gens) in enumerate(classes):
            v, names = sum(1 << c.bit[g] for g in gens), 1 << j
            while v and v.bit_length() in rows:
                v, names = v ^ rows[v.bit_length()][0], names ^ rows[v.bit_length()][1]
            assert v, "not independent"
            rows[v.bit_length()] = v, names
        for cocycle, _, index in c.pivot.values():
            lead = c.w[cocycle.bit_length() - 1]
            if lead != w:
                continue
            v, names = sum(1 << b for b in range(len(c.w)) if cocycle >> b & 1 and c.w[b] == w), 0
            while v:
                v, names = v ^ rows[v.bit_length()][0], names ^ rows[v.bit_length()][1]
            bottom[n, f, w, f"{n}.{f}.{index}"] = [x for j, (x, _) in enumerate(classes) if names >> j & 1]
        for name, gens in classes:
            y = 0
            for g in gens:
                y ^= columns[f, n + f][c.bit[g]]
            terms = ext[f + 1, n + f].express(y, w + 1) if y else []
            top[n, f, w, name] = [f"{n - 1}.{f + 1}.{i}" for _, i in terms]
            for p, i in terms:
                assert have[n - 1, f + 1, i][1] == p + 1, "not in the kernel of tau"
    for name, exact in ("bottom", bottom), ("top", top):
        with open(f"{folder}/{name}-exact.csv", "w") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(["stem", "f", "weight", "class", "choices", "image", "other"])
            for key in sorted(exact):
                out.writerow([*key, 1, " + ".join(exact[key]) or "0", ""])
        print(name, len(exact), "classes, stem + filtration up to", last)
        compare(folder, name, exact)


if __name__ == "__main__":
    main()

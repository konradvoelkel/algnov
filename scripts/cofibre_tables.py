"""The cofibres of 2, eta and nu modulo tau: tables with names that come from the basis of `cmot` for the sphere.

usage: cofibre_tables.py FOLDER TABLE.txt VALUES.csv SPHERE OUT [LAST [MAX_S [R]]]

FOLDER is what `algnov STEM MAX_S+1 R table.csv - FOLDER cofibres` wrote, with STEM >= LAST; TABLE.txt and VALUES.csv are as
for cmot_basis.py, and SPHERE is what cmot_basis.py wrote for the same stems. For each complex M there is a folder OUT/M.

A class is (stem, filtration, weight, index), a sum i+j+..., zero `-`. **`?` is something that is not known, never zero.**
The index counts first the classes from the bottom cell, then lifts of classes from the top cell. h = h_0, h_1, h_2.

  classes.csv        ..., index, cell, name        an index occurs once in each stem and filtration, as for `cmot`
      cell `bottom`: the class is the image of the generator `name` of the sphere modulo tau in the same degree.
      cell `top`: the class goes to the sum `name` of generators in the kernel of h. It is one lift; it could be changed by
      classes from the bottom cell. The choice has no meaning.
  bottom.csv         ..., generator, image         the map S/tau -> M/tau on every generator
  top.csv            ..., class, image             the map M/tau -> S/tau, shifted by the top cell, on every class
  products.csv       ..., class, h0, h1, h2, h3    `?` where the product lies above the last stem
  differentials.csv, permanent.csv, degrees.csv    as for cmot_basis.py; degrees.csv has the dimensions of both cells

permanent.csv uses the rules of cmot_basis.py for modules, and that the image of a permanent class from the bottom cell is
permanent. Classes with s > MAX_S + 1 are h_1 times those before; the program checks that this is right in all degrees.
Close to the last stems the named classes of the program may have no translation to the basis of `cmot`. Then the name and the images
are `?`, but the dimensions, the products and the differentials between the numbered classes are known.
The towers over the unit of a cell (weight 0 on that cell), which do not end, are listed up to filtration 40."""

import csv
import os
import sys
from collections import Counter, defaultdict

from cmot_basis import (
    Span,
    about,
    comparison,
    complement,
    extend,
    modulo,
    permanent,
    rank,
    read_cmot,
    read_permanent,
    reduced_basis,
    text,
    times,
    up,
)
from named import Table, total

# The number of h, and the stem and the weight of the top cell.
COMPLEXES = {"C2": (0, 1, 0), "Ceta": (1, 2, 1), "Cnu": (2, 4, 2)}
TOWER = 40
# As for `cmot`, a number occurs only once in each stem and filtration. While the tables are built it is this times the weight
# and the place among the classes of that weight.
STEP = 1000


def key_of(r):
    return int(r["stem"]), int(r.get("f") or r["filtration"]), int(r["weight"])


def numbers(x):
    return None if x == "?" else frozenset() if x == "-" else frozenset(map(int, x.split("+")))


def add_up(values):
    """The sum, None if one of the values is not known."""
    out = set()
    for v in values:
        if v is None:
            return None
        out ^= v
    return frozenset(out)


def inverse(pairs):
    span = Span()
    for x, y in pairs:
        span.add(y, x)
    return span


class Complex:
    """E_2 of one M/tau: `at` and `h` have the same form as for the sphere, j and p are the two cell maps."""

    def __init__(self, folder, name, sphere_at, sphere_h, names, last, max_s):
        self.i, self.dn, self.dw = COMPLEXES[name]
        self.sphere_at, self.sphere_h, self.last = sphere_at, sphere_h, last
        self.at, self.h, self.j, self.p, self.name = {}, {}, {}, {}, {}
        self.rows = defaultdict(list)
        raw = defaultdict(list)
        with open(f"{folder}/classes.csv") as f:
            for r in csv.DictReader(f):
                raw[key_of(r)].append(r)
        images = defaultdict(list)
        with open(f"{folder}/bottom.csv") as f:
            for r in csv.DictReader(f):
                images[key_of(r)].append((total(r["class"]), numbers(r["image"])))
        in_range = lambda k: 0 <= k[0] <= last and 2 * k[2] - k[0] <= max_s + 1 and self.listed(k)
        translate = {}
        for key, pairs in images.items():
            if in_range(key):
                # generator of cmot -> named classes -> their images
                back, image = inverse((x, y) for x, y in names[key].rows.values()), Span()
                for x, y in pairs:
                    image.add(x, y)
                for g in sphere_at[key]:
                    x = back[{g}]
                    # Not known where the named classes have no translation.
                    self.j[key, g] = None if x is None else image[x]
        for key, rows in raw.items():
            if not in_range(key):
                continue
            assert [int(r["index"]) for r in rows] == list(range(len(rows)))
            bottom, basis = Span(), []
            for g in sphere_at.get(key, ()):
                x = self.j[key, g]
                if x is not None and bottom[x] is None:
                    bottom.add(x, ())
                    basis.append(("bottom", frozenset([g]), x))
            for x in complement([x for _, _, x in basis], [x for _, x in images[key]]):
                basis.append(("bottom", None, x))
            below = key[0] - self.dn, key[1], key[2] - self.dw
            top, ends = Span(), [total(r["top"]) for r in rows]
            ends_here = [names[below][x] if x else frozenset() for x in ends]
            translated = None not in ends_here
            for k, y in enumerate(ends_here if translated else ends):
                if y and top[y] is None:
                    top.add(y, {k})
            # The reduced form, so that the names do not depend on the order.
            for x in reduced_basis(x for x, _ in top.rows.values()):
                basis.append(("top", frozenset(x) if translated else names[below][x], top[x]))
            assert len(basis) == len(rows), ("bottom and top cell together", key)
            new = translate[key] = Span()
            assert len(basis) < STEP
            for k, (_, _, x) in enumerate(basis, STEP * key[2]):
                new.add(x, {k})
            self.at[key] = [STEP * key[2] + k for k in range(len(basis))]
            for k, (cell, x, _) in enumerate(basis, STEP * key[2]):
                self.name[key, k] = cell, x
                self.p[key, k] = x if cell == "top" else frozenset()
        self.j = {(key, g): translate[key][x] if x else x for (key, g), x in self.j.items()}
        for key, new in translate.items():
            for i in range(4):
                to = up(key, i)
                if to not in translate:
                    continue
                values = [numbers(r[f"h{i}"]) for r in raw[key]]
                if None in values:
                    continue
                for x, y in new.rows.values():
                    # x is in the old numbers, y in the new ones.
                    values_x = translate[to][add_up(values[k] for k in x)]
                    self.h.setdefault((i, key), Span()).add(y, values_x)
        self.h = {
            (i, key[1], key[0] + key[1], k): set(span[{k}]) for (i, key), span in self.h.items() for k in self.at[key]
        }
        self.extend_by_h1(max_s)
        with open(f"{folder}/differentials.csv") as f:
            cycles = defaultdict(list)
            for r in csv.DictReader(f):
                key, page = key_of(r), int(r["r"])
                if key not in translate or 2 * key[2] - key[0] > max_s:
                    continue
                x = translate[key][numbers(r["source"])]
                if not page:
                    cycles[key].append(x)
                    continue
                to = key[0] - 1, key[1] + page, key[2]
                y = numbers(r["target"])
                self.rows[key].append((page, x, translate[to][y] if y is not None and to in translate else None))
        for key in self.at:
            if 2 * key[2] - key[0] <= max_s:
                self.rows[key] += [(0, frozenset(x), None) for x in reduced_basis(cycles[key])]
                assert rank([x for _, x, _ in self.rows[key]]) == len(self.rows[key]) == len(self.at[key]), key
        self.renumber()

    def renumber(self):
        """Number the classes of one stem and filtration by their weights."""
        new, count = {}, Counter()
        for key in sorted(self.at):
            for k in self.at[key]:
                new[key[0], key[1], k] = count[key[:2]]
                count[key[:2]] += 1

        def at(key, x):
            return x if x is None else frozenset(new[key[0], key[1], k] for k in x)

        self.h = {
            (i, f, t, new[t - f, f, k]): set(at((t - f + 2**i - 1, f + 1), x)) for (i, f, t, k), x in self.h.items()
        }
        self.j = {(key, g): at(key, x) for (key, g), x in self.j.items()}
        self.p = {(key, new[key[0], key[1], k]): x for (key, k), x in self.p.items()}
        self.name = {(key, new[key[0], key[1], k]): x for (key, k), x in self.name.items()}
        self.rows = defaultdict(list, {
            key: [(page, at(key, x), page and at((key[0] - 1, key[1] + page), y)) for page, x, y in here]
            for key, here in self.rows.items()
        })
        self.at = {key: sorted(at(key, x)) for key, x in self.at.items()}

    def listed(self, key):
        """The towers that do not end are cut off."""
        return key[1] <= TOWER or (key[0], key[2]) not in ((0, 0), (self.dn, self.dw))

    def extend_by_h1(self, max_s):
        """For s > max_s + 1 let the basis be h_1 times the one before."""
        s0 = max_s + 1
        start = [k for k in self.at if 2 * k[2] - k[0] == s0]
        # For the cofibre of 2 the top cell is there in the filtration s0 + 1 of the sphere, where the names stop. Go on by h_1.
        for key in start:
            unknown, below = [k for k in self.at[key] if self.name[key, k][1] is None], up(key, 1, -1)
            if unknown and below in self.at:
                back = inverse(({k}, times(self.h, 1, below, [k])) for k in self.at[below])
                for k in unknown:
                    y = back[{k}]
                    x = None if y is None else add_up(self.p[below, c] for c in y)
                    if self.name[key, k][0] == "top" and x is not None:
                        there = below[0] - self.dn, below[1], below[2] - self.dw
                        self.p[key, k] = frozenset(times(self.sphere_h, 1, there, x))
                        self.name[key, k] = "top", self.p[key, k]
        chain = []
        for key in start:
            while key[0] < self.last:
                below, key = key, up(key, 1)
                self.at[key] = [k + STEP for k in self.at[below]]
                for k in self.at[key]:
                    self.h[1, below[1], below[0] + below[1], k - STEP] = {k}
                    cell, x = self.name[below, k - STEP]
                    assert x is not None, ("a class without a translation", below)
                    self.name[key, k] = cell, times(self.sphere_h, 1, self.cell(below, k - STEP), x)
                    self.p[key, k] = self.name[key, k][1] if self.name[key, k][0] == "top" else frozenset()
                chain.append(key)
        for key in sorted(start + chain, key=lambda k: 2 * k[2] - k[0]):
            below = up(key, 1, -1)
            if below not in self.at:
                assert not self.at[key] or key[0] == 0, ("not h_1 times something", key)
                continue
            back = inverse(({k}, times(self.h, 1, below, [k])) for k in self.at[below])
            for i in (0, 2, 3):
                to = up(up(below, i), 1)
                if to[0] > self.last:
                    continue
                for k in self.at[key]:
                    y = back[{k}]
                    assert y is not None, ("h_1 is not surjective", key)
                    self.h[i, key[1], key[0] + key[1], k] = set(times(self.h, 1, up(below, i), times(self.h, i, below, y)))
            if key in chain:
                back = inverse(({k}, times(self.sphere_h, 1, below, [k])) for k in self.sphere_at.get(below, ()))
                for g in self.sphere_at.get(key, ()):
                    y = back[{g}]
                    self.j[key, g] = frozenset(times(self.h, 1, below, add_up(self.j[below, x] for x in y)))
        for key, generators in self.sphere_at.items():
            if key[0] <= self.last and 2 * key[2] - key[0] > s0 and (key, generators[0]) not in self.j:
                # Nothing is there, and the long exact sequence agrees.
                below = up(key, self.i, -1)
                onto = [times(self.sphere_h, self.i, below, [k]) for k in self.sphere_at.get(below, ())]
                assert key not in self.at and rank(onto) == len(generators), key
                self.j.update(((key, g), frozenset()) for g in generators)

    def cell(self, key, k):
        """The degree of the name of a class in the sphere."""
        return key if self.name[key, k][0] == "bottom" else (key[0] - self.dn, key[1], key[2] - self.dw)

    def product(self, i, key, k):
        """None if it is not known."""
        to = up(key, i)
        if to[0] > self.last or not self.listed(to):
            return None
        return frozenset(self.h.get((i, key[1], key[0] + key[1], k), ()))


def write(m, out, sphere, last, pages, max_s, inputs):
    known = [(key, add_up(m.j[key, g] for g in x)) for key, x in read_permanent(f"{sphere}/permanent.csv") if key[0] <= last and m.listed(key)]
    by_h1 = extend(m.rows, m.at, m.h, last, max_s) if m.i != 1 else set()
    targets = defaultdict(list)
    for (n, f, w), here in m.rows.items():
        for page, _, y in here:
            if page:
                targets[n - 1, f + page, w].append((page, y))
    proved = permanent(m.rows, targets, m.at, m.h, last, pages, known)
    os.makedirs(out, exist_ok=True)
    about(out, last, max_s, pages, inputs, "cofibre_tables.py")
    head = {
        "classes": "index,cell,name",
        "bottom": "generator,image",
        "top": "class,image",
        "products": "class,h0,h1,h2,h3",
        "differentials": "page,source,target,source_modulo,target_modulo",
        "permanent": "class,zero_through",
        "degrees": "dimension,bottom,top,differentials",
    }
    files = {name: open(f"{out}/{name}.csv", "w") for name in head}
    for name, columns in head.items():
        files[name].write(f"stem,filtration,weight,{columns}\n")
    count = Counter()

    def line(name, key, *rest):
        files[name].write(",".join(map(str, (*key, *rest))) + "\n")

    for key in sorted({k for k, _ in m.j}):
        for g in m.sphere_at[key]:
            line("bottom", key, g, text(m.j[key, g]))
    for key in sorted(k for k in m.at if m.at[k]):
        here, cells = m.rows.get(key, []), Counter(m.name[key, k][0] for k in m.at[key])
        for k in m.at[key]:
            cell, x = m.name[key, k]
            line("classes", key, k, cell, text(x))
            line("top", key, k, text(m.p[key, k]))
            line("products", key, k, *(text(m.product(i, key, k)) for i in range(4)))
        assert len(here) == len(m.at[key]), key
        blank = any(x is None or page and y is None for page, x, y in here)
        state = "h1" if key in by_h1 else "partial" if blank else "complete"
        count[state] += 1
        line("degrees", key, len(m.at[key]), cells["bottom"], cells["top"], state)
        for page, x, y in sorted((r for r in here if r[0]), key=lambda r: (r[0], text(r[1]))):
            longer = [z for q, z, _ in here if q == 0 or q > page]
            shorter = [z for q, z in targets[key[0] - 1, key[1] + page, key[2]] if q < page]
            line("differentials", key, page, text(x), text(y), modulo(longer), modulo(shorter))
            count[f"d_{page}"] += 1
        zero = [x for page, x, _ in here if page == 0]
        first = reduced_basis(y for _, y in proved[key].rows.values())
        count["classes without a name"] += sum(m.name[key, k][1] is None for k in m.at[key])
        for x, through in [(x, "all") for x in first] + [(x, pages) for x in complement(first, zero)]:
            line("permanent", key, text(x), through)
            count[f"d_r = 0, proved for r <= {through}"] += 1
    for f in files.values():
        f.close()
    return dict(count)


def main():
    folder, table, values, sphere, out = sys.argv[1:6]
    last, max_s, pages = (int(a) for a in (sys.argv[6:9] + ["112", "40", "14"][len(sys.argv[6:9]) :]))
    at, h = read_cmot(table)
    names = comparison(Table(folder, height=300), at, h, values, last)
    for name in COMPLEXES:
        m = Complex(f"{folder}/{name}", name, at, h, names, last, max_s)
        inputs = [table, values] + [f"{folder}/{name}/{x}.csv" for x in ("classes", "bottom", "differentials")]
        print(name, write(m, f"{out}/{name}", sphere, last, pages, max_s, inputs + [f"{sphere}/permanent.csv"]))


if __name__ == "__main__":
    main()

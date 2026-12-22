"""The maps Ext over C -> E_2 of the cofibre of tau -> Ext over C on the named classes.

usage: sphere_map.py FOLDER motivic-c-large.csv.gz STEM [MAX_S [exact]]

Writes FOLDER/bottom-cell.csv and FOLDER/top-cell.csv. The long exact sequence of tau is
0 -> coker(tau) -> E_2 -> ker(tau) -> 0, and both maps are linear over the h_i. So the images of the elements
that are not products are unknown vectors, and every relation between products is a linear equation for them.
The first map is also injective, the second surjective, and their composite is zero. The first one comes from a
map of spectra, so d_2 maps its image to its image. What these conditions leave open is written with all its choices; nothing is guessed. With the word `exact` the images in FOLDER/bottom-exact.csv and top-exact.csv (exact_map.py)
are used too, and the equations carry them further."""

import csv
import gzip
import sys
from collections import Counter, defaultdict

from named import Table, total

LIMIT = 10  # at most 2^LIMIT assignments of the unknowns of one degree are tried


def step(d, i):
    return d[0] + 2**i - 1, d[1] + 1, d[2] + 2**i // 2


class Module:
    """basis[d]: the basis elements; times(i, x): a set of basis elements, or None if not known."""

    def __init__(self, basis, times, inside):
        self.basis, self.inside = basis, inside
        self.number = {d: {x: j for j, x in enumerate(xs)} for d, xs in basis.items()}
        self.raw, self.cache = times, {}

    def matrix(self, i, d):
        """h_i on the basis of degree d as bit masks, or None if it leaves the range."""
        if (i, d) not in self.cache:
            e, out = step(d, i), []
            for x in self.basis.get(d, ()):
                y = self.raw(i, x) if self.inside(e) else None
                if y is None:
                    out = None
                    break
                out.append(sum(1 << self.number[e][z] for z in y))
            self.cache[i, d] = out
        return self.cache[i, d]


class Map:
    """A linear map of modules. The coordinates of the images are linear forms: bit 0 is the constant."""

    def __init__(self, source, target, name):
        self.source, self.target, self.name = source, target, name
        self.count, self.pivots, self.images = 0, {}, {}
        self.contradictions = 0
        self.seen = {}

    def reduce(self, form):
        out = 0
        while form > 1:
            top = form.bit_length() - 1
            if top in self.pivots:
                form ^= self.pivots[top]
            else:
                out |= 1 << top
                form ^= 1 << top
        return out | form

    def demand(self, form):
        """The form is zero."""
        form = self.reduce(form)
        if form == 1:
            self.contradictions += 1
            return False
        if form:
            self.pivots[form.bit_length() - 1] = form
        return bool(form)

    def build(self):
        for d in sorted(self.source.basis, key=lambda d: (d[1], d)):
            if not self.source.inside(d):
                continue
            n, width = len(self.source.basis[d]), len(self.target.basis.get(d, ()))
            rows, relations = {}, []
            for i in range(8):
                c = d[0] - 2**i + 1, d[1] - 1, d[2] - 2**i // 2
                if c not in self.images:
                    continue
                here, there = self.source.matrix(i, c), self.target.matrix(i, c)
                if here is None or there is None:
                    continue
                for mask, image in zip(here, self.images[c]):
                    value = [0] * width
                    for form, column in zip(image, there):
                        while column:
                            low = column & -column
                            value[low.bit_length() - 1] ^= form
                            column ^= low
                    while mask and mask.bit_length() - 1 in rows:
                        other, value2 = rows[mask.bit_length() - 1]
                        mask ^= other
                        value = [a ^ b for a, b in zip(value, value2)]
                    if mask:
                        rows[mask.bit_length() - 1] = mask, value
                    else:
                        relations.append(value)
            images = []
            for j in range(n):
                if j not in rows:
                    images.append([1 << (self.count + 1 + k) for k in range(width)])
                    self.count += width
                    continue
                mask, value = rows[j]
                for k in range(j):
                    if mask >> k & 1:
                        value = [a ^ b for a, b in zip(value, images[k])]
                images.append(value)
            for value in relations:
                for form in value:
                    self.demand(form)
            self.images[d] = images

    def forms(self, d):
        self.images[d] = [[self.reduce(x) for x in row] for row in self.images[d]]
        return self.images[d]

    def assignments(self, d, row=None):
        """The unknowns in degree d (or of one row there) and the possible matrices, or None if there are too many."""
        forms = self.forms(d) if row is None else [self.forms(d)[row]]
        used = 0
        for row in forms:
            for x in row:
                used |= x
        free = [b for b in range(1, used.bit_length()) if used >> b & 1]
        if len(free) > LIMIT:
            return None
        out = []
        for a in range(1 << len(free)):
            on = 1 + sum(1 << b for j, b in enumerate(free) if a >> j & 1)
            out.append((a, [sum(((x & on).bit_count() & 1) << k for k, x in enumerate(row)) for row in forms]))
        return free, out

    def sharpen(self, good):
        """Use a condition on the whole matrix of each degree until nothing changes."""
        work = set(self.images)
        while work:
            changed = False
            for d in sorted(work):
                forms = self.forms(d)
                if self.seen.get(d) == forms:
                    continue  # nothing new since the last time
                self.seen[d] = forms
                found = self.assignments(d)
                if found is None:
                    continue
                free, matrices = found
                if not free:
                    work.discard(d)
                    if not good(d, matrices[0][1]):
                        self.contradictions += 1
                    continue
                kept = [a for a, m in matrices if good(d, m)]
                if not kept:
                    self.contradictions += 1
                    work.discard(d)
                    continue
                # The affine span of what is left: its equations hold.
                span = {}
                for a in kept:
                    v = a ^ kept[0]
                    while v and v.bit_length() in span:
                        v ^= span[v.bit_length()]
                    if v:
                        span[v.bit_length()] = v
                if len(span) == len(free):
                    continue
                for form in annihilator(list(span.values()), len(free)):
                    value = (form & kept[0]).bit_count() & 1
                    changed |= self.demand(value | sum(1 << b for j, b in enumerate(free) if form >> j & 1))
            if not changed:
                return


def annihilator(vectors, n):
    """A basis of the forms on F_2^n that vanish on the vectors."""
    rows = {}
    for v in vectors:
        for p, r in rows.items():
            if v >> p & 1:
                v ^= r
        if v:
            p = v.bit_length() - 1
            rows = {q: r ^ v if r >> p & 1 else r for q, r in rows.items()}
            rows[p] = v
    return [1 << j | sum(1 << p for p, r in rows.items() if r >> j & 1) for j in range(n) if j not in rows]


def bit_rank(rows):
    basis = {}
    for v in rows:
        while v and v.bit_length() in basis:
            v ^= basis[v.bit_length()]
        if v:
            basis[v.bit_length()] = v
    return len(basis)


def second_differential(folder, middle):
    """d_2 on the basis of each degree of E_2, as masks."""
    pairs = defaultdict(list)
    with open(f"{folder}/differentials.csv") as f:
        for r in csv.DictReader(f):
            d = int(r["stem"]), int(r["f"]), int(r["weight"])
            e = d[0] - 1, d[1] + 2, d[2]
            if d not in middle.number or r["r"] == "2" and e not in middle.number:
                continue
            source = sum(1 << middle.number[d][x] for x in total(r["source"]))
            target = sum(1 << middle.number[e][x] for x in total(r["target"])) if r["r"] == "2" else 0
            pairs[d].append((source, target))
    out = {}
    for d, xs in pairs.items():
        rows = {}
        for a, b in xs:
            for p, (a2, b2) in rows.items():
                if a >> p & 1:
                    a, b = a ^ a2, b ^ b2
            if a:
                p = a.bit_length() - 1
                rows = {q: (a2 ^ a, b2 ^ b) if a2 >> p & 1 else (a2, b2) for q, (a2, b2) in rows.items()}
                rows[p] = a, b
        if len(rows) == len(middle.basis[d]):
            out[d] = [rows[j][1] for j in range(len(rows))]
    return out


def image_space(m, d, good):
    """The image in degree d as a reduced basis, if all choices have the same one."""
    if d not in m.images:
        return ()
    found = m.assignments(d)
    spaces = set()
    for _, matrix in found[1] if found else ():
        if good(d, matrix):
            rows = {}
            for v in matrix:
                for p, x in rows.items():
                    if v >> p & 1:
                        v ^= x
                if v:
                    p = v.bit_length() - 1
                    rows = {q: x ^ v if x >> p & 1 else x for q, x in rows.items()}
                    rows[p] = v
            spaces.add(tuple(sorted(rows.values())))
            if len(spaces) > 1:
                return None
    return spaces.pop() if spaces else None


def load(folder, path, last, max_s):
    """coker(tau), E_2 and ker(tau) as modules, with ker(tau) in the degrees of E_2."""
    T = Table(folder)
    rows = {}
    with gzip.open(path, "rt") as f:
        for r in csv.DictReader(f):
            n, s, i = (int(r[x]) for x in ("stem", "filtration", "index"))
            if n <= last + 1:
                rows[n, s, i] = int(r["weight"]), int(r["tau_torsion"] or 0), r
    top = max(n + s for n, s, _ in rows)

    def inside(d):
        n, f, w = d
        return 0 <= n <= last and 0 <= 2 * w - n < max_s and n + f < top - 1 and f <= 100

    bottom, kernel = defaultdict(list), defaultdict(list)
    for (n, s, i), (w, m, _) in rows.items():
        if inside((n, s, w)):
            bottom[n, s, w].append((n, s, i))
        if m and inside((n + 1, s - 1, w - m)):
            kernel[n + 1, s - 1, w - m].append((n, s, i))

    def times(on_kernel):
        def product(i, x):
            n, s, _ = x
            _, m, r = rows[x]
            out = set()
            if r[f"h{i}"] == "?":
                return None
            for term in filter(None, r[f"h{i}"].split("+")):
                p, _, j = term.rpartition("*")
                power, y = int(p.removeprefix("tau^") or 0), (n + 2**i - 1, s + 1, int(j))
                if y not in rows:
                    return None
                if rows[y][1] == m + power if on_kernel else power == 0:
                    out ^= {y}
            return out

        return product

    middle = {d: xs for d, xs in T.at.items() if xs and inside(d)}
    return (
        Module(dict(bottom), times(False), inside),
        Module(middle, T.times, inside),
        Module(dict(kernel), times(True), inside),
    )


def use_exact(m, path):
    """Demand the images that a chain map gave."""
    values = defaultdict(dict)
    with open(path) as f:
        for r in csv.DictReader(f):
            values[int(r["stem"]), int(r["f"]), int(r["weight"])][r["class"]] = set(r["image"].split(" + ")) - {"0"}
    for d, known in values.items():
        if d not in m.images:
            continue
        ys = [text(d, [y], 1) for y in m.target.basis.get(d, ())]
        for x, row in zip(m.source.basis[d], m.images[d]):
            image = known.get(text(d, [x], 1))
            if image is None:
                continue
            assert image <= set(ys)
            for y, form in zip(ys, row):
                m.demand(form ^ (y in image))


def text(d, xs, mask):
    parts = []
    for j, x in enumerate(xs):
        if mask >> j & 1:
            parts.append(
                ("v0 " if x[1] == 1 else f"v0^{x[1]} ") * (x[1] > 0) + x[0] if len(x) == 2 else f"{x[0]}.{x[1]}.{x[2]}"
            )
    return " + ".join(parts) or "0"


def long_tower(module, d, j):
    """Whether h_1^6 x != 0, or the table ends before."""
    v = 1 << j
    for _ in range(6):
        rows = module.matrix(1, d)
        if rows is None:
            return True
        w = 0
        for k, row in enumerate(rows):
            if v >> k & 1:
                w ^= row
        if not w:
            return False
        v, d = w, step(d, 1)
    return True


def write(path, m, good):
    c, by_stem = Counter(), Counter()
    with open(path, "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["stem", "f", "weight", "class", "choices", "image", "other"])
        for d in sorted(m.images):
            found = m.assignments(d)
            matrices = [x for _, x in found[1] if good(d, x)] if found else []
            for j, x in enumerate(m.source.basis[d]):
                values = {x[j] for x in matrices}
                if not found:
                    # Without the condition on the whole degree.
                    alone = m.assignments(d, j)
                    values = {x[0] for _, x in alone[1]} if alone else ()
                values = sorted(values, key=lambda v: (v.bit_count(), v))
                c["one image" if len(values) == 1 else "several images" if values else "too many choices"] += 1
                if values and len(values) == 1:
                    c["one image, only class of its degree"] += len(m.target.basis.get(d, ())) == 1
                kind = "on an h1-tower" if long_tower(m.source, d, j) else "not on an h1-tower"
                c[kind, "one image" if len(values) == 1 else "open"] += 1
                by_stem[d[0] // 20 * 20, kind, len(values) == 1] += 1
                ys = m.target.basis.get(d, ())
                own = text(d, [x], 1)
                w.writerow(
                    [*d, own, len(values) or "many"]
                    + (
                        [text(d, ys, values[0]), " | ".join(text(d, ys, v) for v in values[1:8])]
                        if values
                        else ["", ""]
                    )
                )
    for b in range(0, max(d[0] for d in m.images) + 1, 20):
        parts = [
            f"{kind} {by_stem[b, kind, True]} of {by_stem[b, kind, True] + by_stem[b, kind, False]}"
            for kind in ("not on an h1-tower", "on an h1-tower")
        ]
        print(f"  stems {b} to {b + 19}, one image:", ", ".join(parts))
    return c


def main():
    folder, path, last = sys.argv[1], sys.argv[2], int(sys.argv[3])
    bottom, middle, kernel = load(folder, path, last, int(sys.argv[4]) if len(sys.argv) > 4 else 40)
    bad = [
        d
        for d in set(bottom.basis) | set(middle.basis) | set(kernel.basis)
        if len(bottom.basis.get(d, ())) + len(kernel.basis.get(d, ())) != len(middle.basis.get(d, ()))
    ]
    print("degrees where the dimensions do not add up:", len(bad), sorted(bad)[:5])

    first = Map(bottom, middle, "bottom cell")
    first.build()
    first.demand(first.images[0, 0, 0][0][0] ^ 1)  # 1 goes to 1
    exact = sys.argv[5:] == ["exact"]
    suffix = "-full" if exact else ""
    if exact:
        use_exact(first, f"{folder}/bottom-exact.csv")

    def injective(d, m):
        return bit_rank(m) == len(m)

    first.sharpen(injective)
    d2 = second_differential(folder, middle)
    while True:
        left = len(first.pivots)
        for d, images in first.images.items():
            e = d[0] - 1, d[1] + 2, d[2]
            if d not in d2 or e not in middle.basis or not any(d2[d]):
                continue
            space = image_space(first, e, injective)
            if space is None:
                continue
            for equation in annihilator(list(space), len(middle.basis[e])):
                on = [j for j, x in enumerate(d2[d]) if (x & equation).bit_count() & 1]
                for image in images:
                    form = 0
                    for j in on:
                        form ^= image[j]
                    first.demand(form)
        if len(first.pivots) == left:
            break
        first.sharpen(injective)
    print(
        "bottom cell:",
        first.count,
        "unknowns,",
        first.count - len(first.pivots),
        "left,",
        first.contradictions,
        "contradictions",
    )
    print(dict(write(f"{folder}/bottom-cell{suffix}.csv", first, injective)))

    second = Map(middle, kernel, "top cell")
    second.build()
    if exact:
        use_exact(second, f"{folder}/top-exact.csv")
    # The image of the bottom cell goes to zero, where it is known.
    for d in second.images:
        for v in image_space(first, d, injective) or ():
            for k in range(len(kernel.basis.get(d, ()))):
                form = 0
                for j, row in enumerate(second.images[d]):
                    if v >> j & 1:
                        form ^= row[k]
                second.demand(form)

    def surjective(d, m):
        return bit_rank(m) == len(kernel.basis.get(d, ()))

    second.sharpen(surjective)
    print(
        "top cell:",
        second.count,
        "unknowns,",
        second.count - len(second.pivots),
        "left,",
        second.contradictions,
        "contradictions",
    )
    print(dict(write(f"{folder}/top-cell{suffix}.csv", second, surjective)))


if __name__ == "__main__":
    main()

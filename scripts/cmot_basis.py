"""The differentials of the cofibre of tau in the basis of `cmot`.

usage: cmot_basis.py FOLDER TABLE.txt VALUES.csv OUT [LAST [MAX_S [R [KNOWN]]]]

FOLDER is what `algnov STEM MAX_S R table.csv - FOLDER` wrote, TABLE.txt the output of `cmot`, VALUES.csv that of
`algnov chain-map`. A class is (stem, filtration, weight, index), where the index is the k of the lines `G s t k w` of
TABLE.txt, s being the filtration and t = stem + filtration; a sum is written as i+j+..., zero as `-`. **`?` is
something that is not known, never zero.** Writes for the stems up to LAST

  OUT/differentials.csv   stem, filtration, weight, page, source, target, source_modulo, target_modulo
      d_page(source) = target. The source is determined up to the sums of source_modulo (classes with longer or no
      differentials), the target up to those of target_modulo (targets of shorter ones); these are separated by `|`.
  OUT/permanent.csv       stem, filtration, weight, class, zero_through
      all d_r with r <= zero_through vanish on the class; `all` if it is proved for every r (see below).
  OUT/degrees.csv         stem, filtration, weight, dimension, translated, differentials
      every degree in which E_2 is not zero, the dimension of the part in which the two bases are compared, and
      `complete`, `partial` (rows with a `?`), `h1` (complete, by linearity over h_1) or `outside` (nothing is known).
  OUT/products.csv        stem, filtration, weight, class, h0, h1, h2, h3
      h_i times each class modulo tau, from TABLE.txt; `?` where that table ends.

  OUT/about.txt           the program with its commit, the range and the checksums of what was read

Beyond the range of VALUES.csv the comparison of the bases is carried on along the products by the h_i, which both programs
know. If these give two values for one class, the program stops.

s = 2*weight - stem is the Adams-Novikov filtration. If h_1 is an isomorphism on E_r from s to s + 1 for all s >= S, it is one
on E_{r+1} for s >= S + 1 (for S if d_r = 0). So if it is one on E_2 for s >= MAX_S - P, where d_P is the longest differential that
occurs, it is one on all pages up to R + 1 for s >= MAX_S - 1, and the rows for s >= MAX_S are h_1 times those before. The
program checks this condition in the stems up to LAST.

That d_r(x) = 0 for all r is proved in these ways, applied until nothing changes. KNOWN is the permanent.csv of another
run, whose rows with `all` are taken over. a is a product of h_0, ..., h_3, on which all d_r vanish.
  0. Only classes that go to zero when h_1 is inverted can be hit by a d_r with r >= 3: see h1_local.py.
  1. No such class is left after page R in the degrees in which a longer differential could end.
  2. x is the target of a differential, or a sum of h_i y with y proved, i <= 3.
  3. a x is proved, multiplication by a is injective on what is left after page R in those degrees, and nothing that is not
     proved could hit the product by a differential between page R and r."""

import csv
import hashlib
import os
import subprocess
import sys
from collections import Counter, defaultdict

from h1_local import Local
from named import Table, total


class Span:
    """A linear map on a subspace: pairs (x, y) of sets with different leading elements of x."""

    def __init__(self):
        self.rows = {}

    def reduce(self, x, y):
        x, y = set(x), set(y)
        while x and (p := max(x)) in self.rows:
            x, y = x ^ self.rows[p][0], y ^ self.rows[p][1]
        # Leading elements without a row stay; go on below them.
        for p in sorted(x, reverse=True):
            if p in x and p in self.rows:
                x, y = x ^ self.rows[p][0], y ^ self.rows[p][1]
        return x, y

    def add(self, x, y):
        x, y = self.reduce(x, y)
        if x:
            self.rows[max(x)] = x, y
        else:
            assert not y, "two values for one class"

    def __getitem__(self, x):
        """The value on x, None if it is not known."""
        rest, y = self.reduce(x, ())
        return None if rest else frozenset(y)


def read_cmot(path):
    """The generators by degree and weight, and h_i times each of them modulo tau."""
    weight, at, h = {}, defaultdict(list), defaultdict(set)
    with open(path) as f:
        for line in f:
            p = line.split()
            if p[0] == "G":
                s, t, k, w = map(int, p[1:])
                weight[s, t, k] = w
                at[t - s, s, w].append(k)
            elif p[0] == "H":
                i, s, t, k, j, tau = map(int, p[1:])
                if tau == 0:
                    h[i, s - 1, t - 2**i, j].add(k)
    return at, h


def write_products(out, at, h, last):
    end = max(n + f for n, f, _ in at)
    with open(f"{out}/products.csv", "w") as file:
        file.write("stem,filtration,weight,class,h0,h1,h2,h3\n")
        for key in sorted(k for k in at if k[0] <= last):
            for k in at[key]:
                images = (text(times(h, i, key, [k])) if sum(up(key, i)[:2]) <= end else "?" for i in range(4))
                file.write(",".join(map(str, (*key, k, *images))) + "\n")


def weight_of(i):
    return 2 ** (i - 1) if i else 0


def comparison(names, at, h, values, last):
    """For each degree the map from the named classes to sums of the generators of cmot."""
    maps = defaultdict(Span)
    with open(values) as f:
        for r in csv.DictReader(f):
            key = int(r["stem"]), int(r["f"]), int(r["weight"])
            if key[0] <= last:
                (x,) = total(r["class"])
                maps[key].add({x}, {int(k) for k in r["generators"].split("+") if k})
    for n, f, w in sorted((k for k in names.at if k[0] <= last), key=lambda k: (k[1], k[0])):
        span = maps[n, f, w]
        for i in range(8):
            if len(span.rows) == len(names.at[n, f, w]):
                break
            below = n - 2**i + 1, f - 1, w - weight_of(i)
            if below not in maps:
                continue
            for x, y in list(maps[below].rows.values()):
                products = [names.times(i, c) for c in x]
                if None in products:
                    continue
                left, right = set(), set()
                for p in products:
                    left ^= p
                for k in y:
                    right ^= h.get((i, f - 1, below[0] + f - 1, k), set())
                span.add(left, right)
    return maps


def text(x):
    return "?" if x is None else "+".join(map(str, sorted(x))) or "-"


def reduced_basis(sums):
    """The reduced echelon form, so that the output does not depend on the order."""
    basis = {}
    for x in map(set, sums):
        for p in sorted(basis, reverse=True):
            if p in x:
                x ^= basis[p]
        if x:
            p = max(x)
            for q in basis:
                if p in basis[q]:
                    basis[q] ^= x
            basis[p] = x
    return [basis[p] for p in sorted(basis)]


def modulo(sums):
    return "?" if None in sums else "|".join(map(text, reduced_basis(sums))) or "-"


def times(h, i, key, x):
    """h_i times a sum of generators of cmot in the degree key."""
    out = set()
    for k in x:
        out ^= h.get((i, key[1], key[0] + key[1], k), set())
    return frozenset(out)


def up(key, i, sign=1):
    return key[0] + sign * (2**i - 1), key[1] + sign, key[2] + sign * weight_of(i)


def rank(sums):
    return len(reduced_basis(sums))


def extend(rows, at, h, last, max_s):
    """The rows for s >= max_s as h_1 times those before; the degrees in which this was done."""
    longest = max(page for here in rows.values() for page, _, _ in here)
    start = max_s - longest
    degrees = [k for k in at if 1 <= k[0] <= last and 2 * k[2] - k[0] >= start]
    for key in degrees:
        above, below = up(key, 1), up(key, 1, -1)
        # In both directions: from key, and into key.
        if key[0] < last:
            assert rank([times(h, 1, key, [k]) for k in at[key]]) == len(at[key]) == len(at.get(above, ())), key
        if 2 * key[2] - key[0] > start:
            assert len(at.get(below, ())) == len(at[key]), key
    done = set()
    for key in sorted(degrees):
        if 2 * key[2] - key[0] < max_s:
            continue
        below = up(key, 1, -1)
        new = []
        for page, x, y in rows[below]:
            assert x is not None and (not page or y is not None), below
            to = below[0] - 1, below[1] + page, below[2]
            new.append((page, x and times(h, 1, below, x), y and times(h, 1, to, y)))
        rows[key] = new
        done.add(key)
    return done


def in_generators(maps, local):
    """The value of `local` on sums of generators of cmot in one degree, None where it is not known."""
    back = {}

    def value(key, y):
        if key not in back:
            back[key] = Span()
            for x, image in list(maps[key].rows.values()) if key in maps else ():
                if (v := local(x)) is not None:
                    back[key].add(image, {1} if v else ())
        x = back[key][y]
        return None if x is None else len(x)

    return value


def not_local(key, sums, local):
    """The sums on which `local` is zero, all of them where it is not known."""
    values = [local(key, x) for x in sums]
    if None in values or 1 not in values:
        return sums
    first = sums[values.index(1)]
    return [x ^ first if v else x for x, v in zip(sums, values, strict=True) if x is not first]


def permanent(rows, targets, at, h, last, pages, known, local=None):
    """For each degree the span of the classes on which all differentials are proved to vanish."""
    proved = defaultdict(Span)

    def learn(key, x):
        """Whether this is new."""
        if x and proved[key][x] is None:
            proved[key].add(x, x)
            return True
        return False

    for key, x in known:
        learn(key, x)
    cycles = {}
    for key, here in rows.items():
        zero = [x for page, x, _ in here if page == 0]
        if None not in zero:
            cycles[key] = zero
        for _, y in targets.get(key, ()):
            if y:
                learn(key, y)

    left_after = {}

    def left(key):
        """What a longer differential can hit: a complement of the targets among the classes left after the last page, None
        if not known. Not for the last stem."""
        if key not in left_after:
            ok = key in cycles and key[0] < last and all(y is not None for _, y in targets.get(key, ()))
            left_after[key] = complement([y for _, y in targets.get(key, ())], cycles[key]) if ok else None
            if ok and local and pages >= 2:
                left_after[key] = not_local(key, left_after[key], local)
        return left_after[key] if key in at else []

    def ends(key):
        """The pages after the last one with something left to hit."""
        n, f, w = key
        return [r for r in range(pages + 1, n + 1) if left((n - 1, f + r, w)) != []]

    def all_proved(key):
        return key not in at or key in cycles and all(proved[key][x] is not None for x in cycles[key])

    def by_multiple(key, x, long):
        """Rule 3 with a = h_i^m."""
        for i in range(4):
            here, y, there = key, x, {r: (key[0] - 1, key[1] + r, key[2]) for r in long}
            values = {r: left(k) for r, k in there.items()}
            if None in values.values():
                return False
            while True:
                y = times(h, i, here, y)
                here = up(here, i)
                if here[0] >= last or here[0] + here[1] > 230:
                    break
                values = {r: [times(h, i, there[r], v) for v in vs] for r, vs in values.items()}
                there = {r: up(k, i) for r, k in there.items()}
                hit = [[z for _, z in targets.get(k, ())] for k in there.values()]
                if any(None in z for z in hit):
                    break
                if any(rank(z + values[r]) < rank(z) + len(values[r]) for z, r in zip(hit, there, strict=True)):
                    break  # not injective; it does not get better
                if y and proved[here][y] is None:
                    continue
                # Sources of d_q, pages < q < r, that end where d_r(a x) does.
                if all(
                    all_proved((k[0] + 1, k[1] - q, k[2])) for r, k in there.items() for q in range(pages + 1, r)
                ):
                    return True
        return False

    order = sorted(cycles)
    for key in order:
        if not ends(key):
            for x in cycles[key]:
                learn(key, x)
    change = True
    while change:
        change = False
        for key in order:
            if all_proved(key):
                continue
            for i in range(4):
                below = up(key, i, -1)
                if below in proved:
                    for x, _ in list(proved[below].rows.values()):
                        change |= learn(key, times(h, i, below, x))
            if all_proved(key):
                continue
            long = ends(key)
            for x in cycles[key]:
                if proved[key][x] is None and by_multiple(key, x, long):
                    change |= learn(key, x)
    return proved


def read_permanent(path):
    """The classes in a permanent.csv on which all d_r vanish."""
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["zero_through"] == "all" and r["class"] != "?":
                yield (int(r["stem"]), int(r["filtration"]), int(r["weight"])), frozenset(map(int, r["class"].split("+")))


def complement(first, sums):
    """Those of the sums that are needed to span the same together with the first ones."""
    span, out = Span(), []
    for x in first:
        if span[x] is None:
            span.add(x, ())
    for x in sums:
        if span[x] is None:
            span.add(x, ())
            out.append(x)
    return out


def about(out, last, max_s, pages, inputs, script="cmot_basis.py"):
    here = os.path.dirname(os.path.abspath(__file__))
    git = ["git", "-C", here, "describe", "--always", "--dirty"]
    commit = subprocess.run(git, capture_output=True, text=True).stdout.strip() or "unknown"
    with open(f"{out}/about.txt", "w") as f:
        f.write(f"algnov, scripts/{script}, commit {commit}\n")
        f.write(f"stems <= {last}, Adams-Novikov filtration s = 2*weight - stem <= {max_s}, differentials d_r with r <= {pages}\n")
        for path in inputs:
            with open(path, "rb") as g:
                f.write(f"{hashlib.file_digest(g, 'sha256').hexdigest()}  {os.path.basename(path)}\n")


def main():
    folder, table, values, out = sys.argv[1:5]
    last, max_s, pages = (int(a) for a in (sys.argv[5:8] + ["112", "40", "14"][len(sys.argv[5:8]) :]))
    known = sys.argv[8] if len(sys.argv) > 8 else None
    names = Table(folder, height=300)
    at, h = read_cmot(table)
    # Proved in NOTE.md; so no differential from stem n is longer than d_n.
    assert all(f <= w <= n for n, f, w in at if w), "a class above the vanishing line"
    maps = comparison(names, at, h, values, last)
    rows, cycles = defaultdict(list), defaultdict(list)
    with open(f"{folder}/differentials.csv") as f:
        for r in csv.DictReader(f):
            n, f_, w = int(r["stem"]), int(r["f"]), int(r["weight"])
            if n > last:
                continue
            page = int(r["r"])
            if not page:
                cycles[n, f_, w].append(total(r["source"]))
                continue
            to = n - 1, f_ + page, w
            target = maps[to][total(r["target"])] if to in maps else None
            rows[n, f_, w].append((page, maps[n, f_, w][total(r["source"])], target))
    for key, named in names.at.items():
        if key[0] <= last and key in at:
            # The elements with r = 0 span the permanent cycles. In stem 0 only the first is listed; there is nothing in stem -1.
            span = [{x} for x in named] if key[0] == 0 else cycles[key]
            rows[key] += [(0, maps[key][x], None) for x in reduced_basis(span)]
    by_h1 = extend(rows, at, h, last, max_s)
    targets = defaultdict(list)
    for (n, f, w), here in rows.items():
        for page, _, target in here:
            if page:
                targets[n - 1, f + page, w].append((page, target))
    proved = permanent(rows, targets, at, h, last, pages, read_permanent(known) if known else (), in_generators(maps, Local(folder, names)))

    os.makedirs(out, exist_ok=True)
    inputs = [f"{folder}/towers.csv", f"{folder}/differentials.csv", table, values]
    about(out, last, max_s, pages, inputs + [known] * bool(known))
    write_products(out, at, h, last)
    count = Counter()
    with (
        open(f"{out}/differentials.csv", "w") as d,
        open(f"{out}/permanent.csv", "w") as p,
        open(f"{out}/degrees.csv", "w") as g,
    ):
        d.write("stem,filtration,weight,page,source,target,source_modulo,target_modulo\n")
        p.write("stem,filtration,weight,class,zero_through\n")
        g.write("stem,filtration,weight,dimension,translated,differentials\n")
        for key in sorted(k for k in at if k[0] <= last):
            n, f, w = key
            here, dimension = rows.get(key, []), len(at[key])
            known = len(maps[key].rows) if key in maps else 0
            if key in by_h1:
                assert len(here) == dimension
                state = "h1"
            elif 2 * w - n > max_s:
                assert not here
                state = "outside"
            else:
                assert len(here) == dimension == len(names.at[key]), key  # so sources and cycles are a basis
                blank = any(x is None or page and y is None for page, x, y in here)
                state = "partial" if blank else "complete"
            count[state] += 1
            g.write(f"{n},{f},{w},{dimension},{known},{state}\n")
            for page, x, y in sorted((r for r in here if r[0]), key=lambda r: (r[0], text(r[1]))):
                longer = [z for q, z, _ in here if q == 0 or q > page]
                shorter = [z for q, z in targets[n - 1, f + page, w] if q < page]
                d.write(f"{n},{f},{w},{page},{text(x)},{text(y)},{modulo(longer)},{modulo(shorter)}\n")
                count["differentials"] += 1
                count["differentials with ? in the source or target"] += x is None or y is None
            zero = [x for page, x, _ in here if page == 0]
            first = reduced_basis(y for _, y in proved[key].rows.values())
            rest = [] if None in zero else complement(first, zero)
            for x, through in [(x, "all") for x in first] + [(x, pages) for x in rest]:
                p.write(f"{n},{f},{w},{text(x)},{through}\n")
                count["d_r = 0 for r <= R"] += 1
                count["of these proved for all r"] += through == "all"
            missing = zero.count(None) and len(zero) - len(first)
            for _ in range(missing):
                p.write(f"{n},{f},{w},?,{pages}\n")
                count["d_r = 0 for r <= R, class not known"] += 1
    print(dict(count))


if __name__ == "__main__":
    main()

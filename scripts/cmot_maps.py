"""The maps i and p between the sphere and the cofibre of tau in the basis of `cmot`, from its output alone.

usage: cmot_maps.py TABLE.txt OUT.csv STEM MAX [MAPS.csv]

For the stems <= STEM and stem + filtration <= MAX, which must be less than the range of TABLE.txt. One row per class: map, stem,
filtration, weight, index, image. For i the index is that of the sphere (the table of the atlas) and the image a sum of generators; for p
it is the other way round, the image lying in (stem - 1, filtration + 1, weight + 1). Sums are written as in cmot_basis.py. In an image under
p, x of torsion order m stands for tau^(m-1) x. A class over C is a set of generators at tau = 1, its image the part of least weight;
the second map is the coboundary divided by tau. With MAPS.csv the result is compared with a file made from algnov's own classes."""

import csv
import sys
from collections import Counter

from cmot_basis import text
from exact_map import read


def main():
    table, out, stem, last = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    ext, columns = read(table, last + 1)
    rows = {}
    for (s, t), c in ext.items():
        n = t - s
        if n > stem or t > last:
            continue
        generator = {b: k for k, b in c.bit.items()}
        for cocycle, _, index in c.pivot.values():
            bits = [b for b in range(cocycle.bit_length()) if cocycle >> b & 1]
            w = c.w[bits[-1]]
            rows["i", n, s, w, index] = {generator[b] for b in bits if c.w[b] == w}
        for b, y in enumerate(columns[s, t]):
            w = c.w[b]
            image = ext[s + 1, t].express(y, w + 1) if y else []
            rows["p", n, s, w, generator[b]] = {index for _, index in image}
    with open(out, "w") as f:
        f.write("map,stem,filtration,weight,index,image\n")
        for key in sorted(rows):
            f.write(",".join(map(str, key)) + f",{text(rows[key])}\n")
    print(Counter(key[0] for key in rows))
    if len(sys.argv) > 5:
        count = Counter()
        with open(sys.argv[5]) as f:
            for r in csv.DictReader(f):
                key = r["map"], *(int(r[x]) for x in ("stem", "filtration", "weight", "index"))
                if key in rows and r["image"] != "?":
                    count[r["map"], text(rows[key]) == r["image"]] += 1
        print("compared:", dict(count))


if __name__ == "__main__":
    main()

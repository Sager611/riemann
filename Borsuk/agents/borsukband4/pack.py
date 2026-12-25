"""pack.py: collect solved contact boxes into one text file. usage: python pack.py OUT BOXFILE...
Format of OUT: first line: number of boxes. Then for every box one header line
    id n0 n1 nz lambda dl rho sigma delta half_rho half_sigma half_delta
(decimal strings, copied unchanged) and 6*(n0+n1) rows, one for each (patch, part, s-index), in the order patch 0..5,
cap rows first. A row has 2*nz characters: for each zeta-index the two characters chr(35+f/dl), chr(35+g/dl); 34 means absent."""
import sys
out, files = sys.argv[1], sys.argv[2:]
with open(out, "w") as w:
    w.write("%d\n" % len(files))
    for name in files:
        lines = open(name).read().split("\n")
        head = lines[0].split()
        assert len(head) == 11
        n0, n1, nz = map(int, head[:3])
        cells = 6 * (n0 + n1) * nz
        values = [tuple(map(int, l.split())) for l in lines[1:1 + cells]]
        assert len(values) == cells and all(len(v) == 2 and -1 <= v[0] <= 90 and -1 <= v[1] <= 90 for v in values)
        w.write(name.split("/")[-1].split(".")[0] + " " + " ".join(head) + "\n")
        for r in range(6 * (n0 + n1)):
            w.write("".join(chr(35 + f) + chr(35 + g) for f, g in values[r * nz:(r + 1) * nz]) + "\n")
print("boxes", len(files))

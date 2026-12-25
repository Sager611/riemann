"""controls.py: controls for the two certificates. usage: python controls.py fans.txt CERT VERIFY2 [scratch directory]
A. Mutated data files: both programs must reject every one. They must accept the unchanged box and the box with f and g
   exchanged: that is the same fan after a reflection of the plane of b, with colours renamed.
B. Random changes of single cells: the two verdicts are compared. Certificate 1 may reject a borderline case that
   certificate 2 accepts, because it subdivides contact boxes only once; the opposite must not happen.
C. Direct search, using only the definitions of PROOF.md (sections 1-4), for uncovered points and for large distances
   between points of the outer body with a common colour. It shares no code with the certificates."""
import math
import os
import random
import subprocess
import sys
import tempfile

fans, cert, verify = sys.argv[1:4]
scratch = sys.argv[4] if len(sys.argv) > 4 else tempfile.mkdtemp()
LIMIT = "2.998"
TRI = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]


def read():
    lines, pos, out = open(fans).read().split("\n"), 1, {}
    for _ in range(int(lines[0])):
        head = lines[pos].split()
        n0, n1 = int(head[1]), int(head[2])
        rows = lines[pos + 1:pos + 1 + 6 * (n0 + n1)]
        out[head[0]] = (head, [[(ord(r[2 * j]) - 35, ord(r[2 * j + 1]) - 35) for j in range(len(r) // 2)] for r in rows])
        pos += 1 + 6 * (n0 + n1)
    return out


def verdicts(head, rows):
    name = os.path.join(scratch, "mutant.txt")
    with open(name, "w") as w:
        w.write("1\n" + " ".join(head) + "\n")
        for r in rows:
            w.write("".join(chr(35 + f) + chr(35 + g) for f, g in r) + "\n")
    return tuple("pass" if subprocess.run([p, name, LIMIT], capture_output=True).returncode == 0 else "reject" for p in (cert, verify))


def row_info(head, k):
    n0, n1 = int(head[1]), int(head[2])
    patch, i = divmod(k, n0 + n1)
    return patch, i < n0, i if i < n0 else i - n0


def mutate(kind, head, rows):
    head, rows = list(head), [list(r) for r in rows]
    top = round(90 / float(head[5]))
    for k, r in enumerate(rows):
        patch, cap, i = row_info(head, k)
        for j, (f, g) in enumerate(r):
            if kind == "f wider by 3 deg" and f >= 0:
                d = min(3, top - f)
                r[j] = (f + d, g if f + d + max(g, 0) <= top else (top - f - d if top - f - d > 0 else -1))
            elif kind == "g wider by 3 deg" and g >= 0:
                d = min(3, top - g)
                r[j] = (f if g + d + max(f, 0) <= top else (top - g - d if top - g - d > 0 else -1), g + d)
            elif kind == "f narrower by 4 deg" and f >= 4:
                r[j] = (f - 4, g)
            elif kind == "colour 3 on the cap of p0" and cap and TRI[patch][0] == 0:
                r[j] = (-1, -1)
            elif kind == "colours 1, 0 on the cap of p1" and cap and TRI[patch][0] == 1:
                r[j] = (top, -1)
            elif kind == "f and g exchanged":
                r[j] = (g, f)
    if kind == "rho larger by 0.02":
        head[6] = "%.8f" % (float(head[6]) + 0.02)
    if kind == "sigma larger by 5 deg":
        head[7] = "%.8f" % (float(head[7]) + 5)
    return head, rows


class Triangle:
    """One contact triangle and the fan of a box, evaluated from the definitions."""

    def __init__(self, box, rho, sigma, delta):
        self.head, self.rows = box
        self.n0, self.n1, self.nz = (int(x) for x in self.head[1:4])
        self.lam, self.step = float(self.head[4]), float(self.head[5])
        self.rho, self.R = rho, math.sqrt(rho)
        t1, t2 = math.radians((sigma + delta) / 2), math.radians((sigma - delta) / 2)
        self.w = [0.0, t1, -t2]
        self.p = [(self.R * math.cos(a), self.R * math.sin(a), 0.0, 0.0) for a in self.w]

    def outer(self, d):
        """The point of the outer body farthest from 0 in direction d."""
        n = math.sqrt(sum(c * c for c in d))
        r = self.R
        for p in self.p:
            e = (d[0] * p[0] + d[1] * p[1]) / n
            r = min(r, e + math.sqrt(e * e + 3 - self.rho))
        return [r * c / n for c in d]

    def colours(self, x):
        r = math.sqrt(sum(c * c for c in x))
        n = (x[0] / r, x[1] / r, math.hypot(x[2], x[3]) / r)
        theta = math.degrees(math.atan2(x[3], x[2]))
        cap = math.acos(1.5 / self.rho - 1)
        found = set()
        for patch, (l, m) in enumerate(TRI):
            c = (-math.cos(self.w[l]), -math.sin(self.w[l]))
            pm = (math.cos(self.w[m]), math.sin(self.w[m]))
            ca = c[0] * pm[0] + c[1] * pm[1]
            e = (pm[0] - ca * c[0], pm[1] - ca * c[1])
            sa = math.hypot(*e)
            a, b = n[0] * c[0] + n[1] * c[1], (n[0] * e[0] + n[1] * e[1]) / sa
            if b < -1e-12 or a * sa < b * ca - 1e-12:  # outside the triangle (c_l, p_m, pole)
                continue
            eta, zeta = math.acos(max(-1.0, min(1.0, a))), math.atan2(n[2], max(b, 0.0))
            if eta <= cap:
                part, s = 0, eta / cap
            else:
                far = math.atan2(sa, ca * math.cos(zeta))
                part, s = 1, math.log1p(min(1.0, (eta - cap) / (far - cap)) * math.expm1(self.lam)) / self.lam
            ns = self.n1 if part else self.n0
            row = patch * (self.n0 + self.n1) + (self.n0 if part else 0) + min(ns - 1, int(s * ns))
            f, g = self.rows[row][min(self.nz - 1, int(zeta / (math.pi / 2) * self.nz))]
            f, g = (f * self.step if f >= 0 else -1), (g * self.step if g >= 0 else -1)
            off = [abs((theta - t + 180) % 360 - 180) for t in (0, 180, 90, -90)]
            found |= {k for k, o, h in ((1, off[0], f), (0, off[1], f), (2, off[2], g), (4, off[3], g)) if h >= 0 and o <= h}
            reduced = min(off[0], off[1])
            if max(f, 0) + max(g, 0) < 90 and max(f, 0) <= reduced <= 90 - max(g, 0):
                found.add(3)
        return found


def search(box, seed, points, steps):
    rng = random.Random(seed)
    head = box[0]
    c, h = [float(x) for x in head[6:9]], [float(x) for x in head[9:12]]
    for _ in range(20000):  # a contact triangle of the box inside (K)
        rho, sigma, delta = (c[i] + h[i] * rng.uniform(-1, 1) for i in range(3))
        tmax = 2 * math.degrees(math.asin(math.sqrt(3) / (2 * math.sqrt(rho))))
        if 360 - tmax <= sigma <= 240 and 0 <= delta <= 720 - 3 * sigma:
            break
    else:
        return None  # the box meets (K) only in a sliver
    t = Triangle(box, rho, sigma, delta)
    pts = [t.outer([rng.gauss(0, 1) for _ in range(4)]) for _ in range(points)] + [list(p) for p in t.p]
    col = [t.colours(x) for x in pts]
    missing = sum(not k for k in col)
    pairs = sorted(((sum((a - b) ** 2 for a, b in zip(pts[i], pts[j])), i, j) for i in range(len(pts)) for j in range(i) if col[i] & col[j]), reverse=True)[:12]
    best = 0.0
    for d, i, j in pairs:  # climb: move both ends, keep a common colour
        x, y, k = pts[i], pts[j], next(iter(col[i] & col[j]))
        size = 0.08
        for _ in range(steps):
            u = t.outer([a + size * rng.gauss(0, 1) for a in x])
            v = t.outer([a + size * rng.gauss(0, 1) for a in y])
            e = sum((a - b) ** 2 for a, b in zip(u, v))
            if e > d and k in t.colours(u) and k in t.colours(v):
                x, y, d = u, v, e
            else:
                size = max(size * 0.985, 1e-4)
        best = max(best, d)
    return missing, best


def main():
    boxes, bad = read(), 0
    names = sorted(boxes)
    accept = ("unchanged", "f and g exchanged")
    kinds = ["unchanged", "f and g exchanged", "f wider by 3 deg", "g wider by 3 deg", "f narrower by 4 deg", "colour 3 on the cap of p0", "colours 1, 0 on the cap of p1", "rho larger by 0.02", "sigma larger by 5 deg"]
    for name in (names[0], names[-1]):
        for kind in kinds:
            v = verdicts(*mutate(kind, *boxes[name]))
            good = v == (("pass", "pass") if kind in accept else ("reject", "reject"))
            bad += not good
            print("A %s %-30s certificate 1 %s, certificate 2 %s%s" % (name, kind, v[0], v[1], "" if good else "   <-- UNEXPECTED"), flush=True)
    rng, tally = random.Random(3), {}
    name = names[0]
    for _ in range(24):
        head, rows = boxes[name][0], [list(r) for r in boxes[name][1]]
        while True:
            k, j = rng.randrange(len(rows)), rng.randrange(len(rows[0]))
            f, g = rows[k][j]
            if 0 <= f <= 80:
                break
        rows[k][j] = (f + 10, g if g < 0 or f + 10 + g <= 90 else 80 - f)
        v = verdicts(head, rows)
        tally[v] = tally.get(v, 0) + 1
        bad += v == ("pass", "reject")
    print("B single cells of %s, f wider by 10 deg: (certificate 1, certificate 2) ->" % name, tally, flush=True)
    missing, best, skipped = 0, 0.0, 0
    for n, name in enumerate(names):
        found = search(boxes[name], 100 + n, 1200, 1500)
        if found is None:
            skipped += 1
        else:
            missing, best = missing + found[0], max(best, found[1])
    print("C %d boxes, one contact triangle each (%d boxes skipped): uncovered points %d, largest squared distance found in one colour %.5f (limit %s)" % (len(names) - skipped, skipped, missing, best, LIMIT))
    bad += missing > 0 or best >= float(LIMIT)
    print("controls: %s" % ("ok" if not bad else "PROBLEM"))
    return 1 if bad else 0


sys.exit(main())

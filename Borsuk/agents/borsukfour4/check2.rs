// Certificate 2: integers only; half-space threshold 8 grid units.
// rustc -O -C overflow-checks=yes -o check2 check2.rs; check2 box.bin 2.99820027
use std::collections::HashMap;
use std::process::exit;

// Exact signed Q54 intervals. Positive divisors throughout.
const G: i128 = 1i128 << 54;
const DEN: i128 = 1_000_000_000;
const GRID: i128 = 1i128 << 24;
fn decimal(t: &str) -> i128 {
    let mut scale = DEN;
    let mut dot = false;
    let mut seen = false;
    let mut x = 0i128;
    for c in t.bytes() {
        if c == b'.' && !dot {
            dot = true;
            continue;
        }
        if !c.is_ascii_digit() || x > 360 * DEN {
            reject("decimal")
        }
        if dot {
            if scale == 1 {
                reject("digits")
            }
            scale /= 10;
        }
        x = x * 10 + (c - b'0') as i128;
        seen = true;
    }
    if !seen || x * scale > 360 * DEN {
        reject("range")
    }
    x * scale
}
#[derive(Clone, Copy)]
struct Range(i128, i128);
fn ceil(x: i128, m: i128) -> i128 {
    -(-x).div_euclid(m)
}
impl Range {
    fn add(self, r: Self) -> Self {
        Self(self.0 + r.0, self.1 + r.1)
    }
    fn neg(self) -> Self {
        Self(-self.1, -self.0)
    }
    fn mul(self, r: Self) -> Self {
        let w = [self.0 * r.0, self.0 * r.1, self.1 * r.0, self.1 * r.1];
        Self(
            (*w.iter().min().unwrap()).div_euclid(G),
            ceil(*w.iter().max().unwrap(), G),
        )
    }
    fn div(self, n: i128) -> Self {
        Self(self.0.div_euclid(n), ceil(self.1, n))
    }
    fn grid(self, bad: bool) -> i64 {
        let a = (self.0 * GRID + G / 2).div_euclid(G) + if bad { 4 } else { 0 };
        if self.0 > self.1
            || self.0 * GRID < (a - 1) * G
            || self.1 * GRID > (a + 1) * G
            || a.abs() > 2 * GRID
        {
            reject("contact enclosure")
        }
        a as i64
    }
}
fn root(n: i128) -> Range {
    // one exact integer division before the floor root; Q54^2*n could overflow.
    let z = (G * G / DEN) * n + (G * G % DEN) * n / DEN;
    let mut a = 0;
    let mut b = 2 * G;
    while a + 1 < b {
        let k = (a + b) / 2;
        if k * k <= z {
            a = k
        } else {
            b = k
        }
    }
    Range(a, b)
}
fn circle(deg: i128) -> (Range, Range) {
    // pi*2^54 lies strictly between the two displayed integers.
    let x = Range(56593902016227522 * deg, 56593902016227523 * deg).div(180 * 16 * DEN);
    let one = Range(G, G);
    let minus_sq = x.mul(x).neg();
    let mut c = one;
    let mut s = one;
    for j in (1..=9).rev() {
        c = one.add(minus_sq.mul(c).div((2 * j) * (2 * j - 1)));
        s = one.add(minus_sq.mul(s).div((2 * j + 1) * (2 * j)));
    }
    let tail = Range(-1, 1);
    c = c.add(tail);
    s = x.mul(s).add(tail);
    for _ in 0..4 {
        let cs = c.mul(s);
        c = c.mul(c).add(s.mul(s).neg());
        s = cs.add(cs);
    }
    (c, s)
}

const U: f64 = 16777216.0;
const MARGIN: i64 = 8;
fn reject(s: &str) -> ! {
    println!("REJECTED: {}", s);
    exit(1)
}
struct Rd {
    d: Vec<u8>,
    k: usize,
}
impl Rd {
    fn i32(&mut self) -> i64 {
        if self.k + 4 > self.d.len() {
            reject("short file")
        }
        let v = i32::from_le_bytes([
            self.d[self.k],
            self.d[self.k + 1],
            self.d[self.k + 2],
            self.d[self.k + 3],
        ]);
        self.k += 4;
        v as i64
    }
    fn u8(&mut self) -> u8 {
        if self.k >= self.d.len() {
            reject("short file")
        }
        self.k += 1;
        self.d[self.k - 1]
    }
    fn text(&mut self, n: usize) -> String {
        let s: Vec<u8> = (0..n).map(|_| self.u8()).collect();
        String::from_utf8(s.into_iter().take_while(|&c| c != 0).collect()).unwrap_or_default()
    }
}
type V = [i64; 4];
fn dot(a: &V, b: &V) -> i64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
fn sub(a: &V, b: &V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}
// determinant by the 2x2 minors of the first two and the last two rows
fn det(a: &V, b: &V, c: &V, d: &V) -> i128 {
    let m = |p: &V, q: &V, i: usize, j: usize| {
        (p[i] as i128) * (q[j] as i128) - (p[j] as i128) * (q[i] as i128)
    };
    m(a, b, 0, 1) * m(c, d, 2, 3) - m(a, b, 0, 2) * m(c, d, 1, 3)
        + m(a, b, 0, 3) * m(c, d, 1, 2)
        + m(a, b, 1, 2) * m(c, d, 0, 3)
        - m(a, b, 1, 3) * m(c, d, 0, 2)
        + m(a, b, 2, 3) * m(c, d, 0, 1)
}
// true if the direction is independent of every pair of the points while any three points are dependent
fn off_plane(q: &[&V; 4], ray: &V) -> bool {
    let rank3 = |a: &V, b: &V, c: &V| {
        (0..4).any(|k| {
            let mut w = [0i64; 4];
            w[k] = 1;
            det(a, b, c, &w) != 0
        })
    };
    for i in 0..4 {
        for j in 0..i {
            for k in 0..j {
                if rank3(q[i], q[j], q[k]) {
                    return false;
                }
            }
        }
    }
    let zero = |a: &V, b: &V| {
        (0..4).all(|i| (0..4).all(|j| a[i] as i128 * b[j] as i128 == a[j] as i128 * b[i] as i128))
    };
    let mut plane = false;
    for i in 0..4 {
        for j in 0..i {
            if !zero(q[i], q[j]) {
                plane = true;
                if !rank3(q[i], q[j], ray) {
                    return false;
                }
            }
        }
    }
    plane || !zero(q[0], ray)
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut f = Rd {
        d: std::fs::read(&a[1]).unwrap_or_else(|_| reject("no file")),
        k: 0,
    };
    let lim = decimal(&a[2]);
    if lim <= 0 || lim > 2998200270 {
        reject("limit")
    }
    if f.i32() != 0x42345431 {
        reject("magic")
    }
    let (nb, nc, nt, nl, nk) = (
        f.i32() as usize,
        f.i32() as usize,
        f.i32() as usize,
        f.i32() as usize,
        f.i32(),
    );
    if !(4..=200000).contains(&nb) || nc > 200000 || !(1..=200000).contains(&nt) {
        reject("counts")
    }
    if nl != 16 || nk != 3 {
        reject("header")
    }
    let n = nb + nc;
    let text: Vec<String> = (0..8).map(|_| f.text(24)).collect();
    let bx: Vec<i128> = text.iter().map(|z| decimal(z)).collect();
    for j in (0..8).step_by(2) {
        if bx[j] >= bx[j + 1] || bx[j + 1] - bx[j] > if j == 0 { 10_000_000 } else { 6_100_000_000 }
        {
            reject("bad box")
        }
    }
    if bx[0] < 300_000_000 || bx[1] > 334_000_000 || bx[3] > 24_200_000_000 {
        reject("box size")
    }
    let rad: Vec<Range> = (0..16).map(|l| root(3 * bx[l & 1])).collect();
    let rp: Vec<i64> = rad.iter().map(|x| x.grid(false)).collect();
    let s3 = root(3 * DEN).grid(false);
    let rmin = *rp.iter().min().unwrap();
    let one = GRID as i64;
    let limit = (lim * GRID * GRID / DEN) as i64;
    let mut big = 0i64;
    let perturb = std::env::var_os("B4_BAD_CONTACT").is_some();
    let mut con = [[[0i64; 4]; 3]; 16];
    for l in 0..16 {
        let (c, s) = circle(bx[2 + ((l >> 1) & 1)]);
        let r = rad[l];
        for i in 0..3 {
            let (u, v) = circle(if i == 0 {
                0
            } else {
                bx[2 + 2 * i + ((l >> (i + 1)) & 1)]
            });
            con[l][i] = [
                r.mul(c).mul(u).grid(perturb && l == 0 && i == 0),
                r.mul(c).mul(v).grid(false),
                r.mul(s).neg().grid(false),
                0,
            ];
        }
    }
    let ty: Vec<u8> = (0..nb).map(|_| f.u8()).collect();
    let mirror: Vec<bool> = (0..n).map(|_| f.u8() != 0).collect();
    if ty.iter().any(|&t| t > 3) {
        reject("type")
    }
    // cut points: map from the sorted corner set to the index
    let mut cut: HashMap<Vec<usize>, usize> = HashMap::new();
    for c in 0..nc {
        let v: Vec<usize> = (0..4)
            .map(|_| f.i32())
            .filter(|&x| x >= 0)
            .map(|x| x as usize)
            .collect();
        if v.len() < 2 || v.iter().any(|&x| x >= nb) || v.windows(2).any(|w| w[0] >= w[1]) {
            reject("cut point")
        }
        let mut t: Vec<u8> = v.iter().map(|&x| ty[x]).collect();
        t.sort();
        t.dedup();
        if t.len() != v.len() {
            reject("cut point types")
        }
        if cut.insert(v, nb + c).is_some() {
            reject("cut point repeated")
        }
    }
    let tet: Vec<([usize; 4], usize)> = (0..nt)
        .map(|_| {
            let v = [
                f.i32() as usize,
                f.i32() as usize,
                f.i32() as usize,
                f.i32() as usize,
            ];
            (v, f.i32() as usize)
        })
        .collect();
    let y: Vec<Vec<V>> = (0..16)
        .map(|_| {
            (0..n)
                .map(|_| [f.i32(), f.i32(), f.i32(), f.i32()])
                .collect()
        })
        .collect();
    if y.iter().flatten().flatten().any(|&v| v.abs() > 20971520) {
        reject("coordinate")
    }
    if y.iter().flatten().any(|v| dot(v, v) > limit) {
        reject("point norm")
    }
    // which faces of a simplex carry a cut point
    let distinct = |s: &[usize]| {
        let mut m = 0u8;
        for &x in s {
            if m >> ty[x] & 1 == 1 {
                return false;
            }
            m |= 1 << ty[x];
        }
        true
    };
    let point = |s: &[usize]| -> usize {
        let mut k = s.to_vec();
        k.sort();
        *cut.get(&k).unwrap_or_else(|| reject("cut point missing"))
    };
    // pieces, colours of points, faces
    let mut pieces: Vec<(usize, usize, Vec<usize>)> = vec![];
    let mut has = vec![0u8; n];
    let mut face: HashMap<[usize; 3], (i32, i32)> = HashMap::new();
    for (v, c) in &tet {
        if v.iter().any(|&x| x >= nb) || *c > 3 {
            reject("tet")
        }
        for i in 0..4 {
            for j in 0..i {
                if v[i] == v[j] {
                    reject("tet corner repeated")
                }
            }
        }
        for t in 0..4u8 {
            let mut p: Vec<usize> = v.iter().cloned().filter(|&x| ty[x] == t).collect();
            if p.is_empty() {
                continue;
            }
            for m in 1usize..16 {
                if m.count_ones() < 2 {
                    continue;
                }
                let s: Vec<usize> = (0..4).filter(|i| m >> i & 1 == 1).map(|i| v[i]).collect();
                if distinct(&s) && s.iter().any(|&x| ty[x] == t) {
                    p.push(point(&s))
                }
            }
            for &x in &p {
                has[x] |= 1 << c
            }
            pieces.push((*c, t as usize, p));
        }
        // induced orientation of the four faces: (b,c,d), -(a,c,d), (a,b,d), -(a,b,c)
        for (g, s0) in [
            ([v[1], v[2], v[3]], 1),
            ([v[0], v[2], v[3]], -1),
            ([v[0], v[1], v[3]], 1),
            ([v[0], v[1], v[2]], -1),
        ] {
            let mut h = g;
            let mut s = s0;
            if h[0] > h[1] {
                h.swap(0, 1);
                s = -s
            }
            if h[1] > h[2] {
                h.swap(1, 2);
                s = -s
            }
            if h[0] > h[1] {
                h.swap(0, 1);
                s = -s
            }
            let e = face.entry(h).or_insert((0, 0));
            e.0 += 1;
            e.1 += s;
        }
    }
    let mut rim = 0;
    for (h, (k, s)) in &face {
        match (k, s) {
            (2, 0) => {}
            (1, _) => {
                rim += 1;
                let mut l: Vec<usize> = h.to_vec();
                for q in [
                    vec![h[0], h[1]],
                    vec![h[0], h[2]],
                    vec![h[1], h[2]],
                    h.to_vec(),
                ] {
                    if distinct(&q) {
                        l.push(point(&q))
                    }
                }
                if l.iter().any(|&x| !mirror[x]) {
                    reject("free face off the mirror")
                }
            }
            _ => reject("not an oriented pseudomanifold"),
        }
    }
    for l in 0..16 {
        for x in 0..n {
            let h = y[l][x][3];
            if h < 0 || (mirror[x] && h != 0) {
                reject("height")
            }
            if y[l][x].iter().any(|c| c.abs() > 1 << 25) {
                reject("size")
            }
        }
    }
    let rlow = rmin - 1;
    let r = rp;
    // half-spaces. All products carry the scale 2^48.
    let mut least = i64::MAX;
    let e: Vec<Vec<V>> = (0..16)
        .map(|_| {
            (0..pieces.len())
                .map(|_| [f.i32(), f.i32(), f.i32(), f.i32()])
                .collect()
        })
        .collect();
    if f.k != f.d.len() {
        reject("extra data")
    }
    for (q, (_, t, p)) in pieces.iter().enumerate() {
        let g: Vec<V> = (0..16).map(|l| e[l][q]).collect();
        if g.iter().flatten().any(|&u| u.abs() > one) {
            reject("normal coordinate")
        }
        if g.iter().any(|v| dot(v, v) > one * one) {
            reject("normal longer than 1")
        }
        let mut c = [0i64; 4];
        for v in &g {
            for j in 0..4 {
                c[j] += v[j]
            }
        }
        for j in 0..4 {
            c[j] = c[j].div_euclid(16)
        }
        let d2 = g
            .iter()
            .map(|v| {
                let w = sub(v, &c);
                dot(&w, &w)
            })
            .max()
            .unwrap();
        let slow = if *t == 0 { rlow } else { s3 - 1 };
        if *t > 0 {
            for v in &g {
                for l in 0..16 {
                    if dot(v, &con[l][t - 1]) > -(7 * one / 10 + 5) * one {
                        reject("normal does not face away from the contact")
                    }
                }
            }
        }
        for l in 0..16 {
            for m in l..16 {
                let w = sub(&g[l], &g[m]);
                let gap = dot(&w, &w) - d2; // |e_l - e_m|^2 - D^2
                let s2 = if *t == 0 { r[l] + r[m] } else { 2 * s3 };
                // twice the condition: e_l.z_m + e_m.z_l - (s_l + s_m) + s_low (|e_l - e_m|^2 - D^2) >= 2 margin ; s_low * gap / 2^24 rounded down
                let base = if gap >= 0 { slow } else { slow + 2 };
                let corr = ((base as i128 * gap as i128) >> 24) as i64;
                for &x in p {
                    let (mut zm, mut zl) = (y[m][x], y[l][x]);
                    if *t > 0 {
                        zm = sub(&zm, &con[m][t - 1]);
                        zl = sub(&zl, &con[l][t - 1])
                    }
                    let v = dot(&g[l], &zm) + dot(&g[m], &zl) - s2 * one + corr;
                    if v < least {
                        least = v
                    }
                }
            }
        }
    }
    let marg = least / (2 * one);
    if marg < MARGIN {
        reject(&format!("half-space margin {} units", marg))
    }
    // distances
    for l in 0..16 {
        for k in 0..4 {
            let z: Vec<V> = (0..n)
                .filter(|&x| has[x] >> k & 1 == 1)
                .map(|x| y[l][x])
                .collect();
            for i in 0..z.len() {
                let mut p = z[i];
                if k < 3 {
                    p[3] = -p[3]
                }
                let m = z[..=i]
                    .iter()
                    .map(|q| {
                        let d = sub(&p, q);
                        dot(&d, &d)
                    })
                    .max()
                    .unwrap()
                    .max(dot(&p, &p));
                if m > big {
                    big = m
                }
            }
        }
    }
    if big > limit {
        reject(&format!("squared distance {:.6}", big as f64 / U / U))
    }
    // degree of the piecewise linear map at corner 15, one fixed direction, all 24 nt simplices of the subdivision, exact
    let ray: V = [-1741, 3527, 2659, 4243];
    let yy = &y[15];
    let mut deg = 0i64;
    let flags: Vec<([usize; 4], i64)> = {
        let mut o = vec![];
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    for d in 0..4 {
                        let p = [a, b, c, d];
                        let mut s = 1;
                        let mut ok = true;
                        for i in 0..4 {
                            for j in 0..i {
                                if p[i] == p[j] {
                                    ok = false
                                }
                                if p[j] > p[i] {
                                    s = -s
                                }
                            }
                        }
                        if ok {
                            o.push((p, s))
                        }
                    }
                }
            }
        }
        o
    };
    for (v, _) in &tet {
        let mut c = [[0i64; 4]; 16];
        for m in 1usize..16 {
            let s: Vec<usize> = (0..4).filter(|i| m >> i & 1 == 1).map(|i| v[i]).collect();
            let mut ts: Vec<u8> = s.iter().map(|&x| ty[x]).collect();
            ts.sort();
            ts.dedup();
            if ts.len() == 1 {
                for &x in &s {
                    for j in 0..4 {
                        c[m][j] += yy[x][j]
                    }
                }
            } else {
                for w in 1usize..16 {
                    if w & m != w || (w.count_ones() as usize) != ts.len() {
                        continue;
                    }
                    let q: Vec<usize> = (0..4).filter(|i| w >> i & 1 == 1).map(|i| v[i]).collect();
                    if distinct(&q) {
                        let x = point(&q);
                        for j in 0..4 {
                            c[m][j] += yy[x][j]
                        }
                    }
                }
            }
        }
        for (p, s) in &flags {
            let q = [
                &c[1 << p[0]],
                &c[1 << p[0] | 1 << p[1]],
                &c[1 << p[0] | 1 << p[1] | 1 << p[2]],
                &c[15],
            ];
            let g = [
                det(&ray, q[1], q[2], q[3]),
                det(q[0], &ray, q[2], q[3]),
                det(q[0], q[1], &ray, q[3]),
                det(q[0], q[1], q[2], &ray),
            ];
            if g.iter().any(|&x| x > 0) && g.iter().any(|&x| x < 0) {
                continue;
            }
            let d = det(q[0], q[1], q[2], q[3]);
            // a flat simplex: some g != 0 puts the direction outside its span; otherwise all points span a plane at most and the direction must leave it
            if d == 0 {
                if g.iter().any(|&x| x != 0) || off_plane(&q, &ray) {
                    continue;
                }
                reject("direction not generic")
            }
            if g.iter().any(|&x| x == 0) {
                reject("direction not generic")
            }
            if (d > 0) != (g[0] > 0) {
                continue;
            }
            deg += if d > 0 { *s } else { -*s };
        }
    }
    if deg.abs() != 1 {
        reject(&format!("degree {}", deg))
    }
    println!("ACCEPTED r {} {} beta {} {} phi2 {} {} phi3 {} {}  D^2 {:.6} margin {} units, rim {} degree {}", text[0], text[1], text[2], text[3], text[4], text[5], text[6], text[7], big as f64 / U / U, marg, rim, deg);
}

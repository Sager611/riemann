// verify2.rs: certificate 2 for (*) of PROOF.md, section 5. Independent of cert.c: other language, no shared code, other bound.
//
// Bound (section 7). For |c| <= 1 the form D(X,X') = |X|^2 + |X'|^2 - 2(X1 X1' + X2 X2' + c X3 X3') is positive semidefinite on R^6,
// so sqrt(D) is a seminorm with sqrt(D(e,e')) <= |e| + |e'|. On a box of the variables (s, zeta, s', zeta', rho, sigma, delta) the pair
// (X, X') is a convex combination of its values at the corners, up to errors eps, eps' of multilinear interpolation. Hence
//      sqrt(D) <= max over corners sqrt(D) + eps + eps',     eps = sum over the 5 variables of (half length)^2 / 2 * sup |second derivative|.
// The second derivatives are bounded by hand (section 7), not by automatic differentiation. Contact boxes are halved where needed.
// sin, cos, arctan, exp are computed here from series; only + - * / sqrt of the hardware are used.
//
// build: rustc -O -o verify2 verify2.rs        usage: verify2 fans.txt LIMIT [box id]      exit code 0 iff every tested box passes
use std::env;
use std::fs;
use std::process::exit;

const PI: f64 = 3.141592653589793;

fn sin_cos(x: f64) -> (f64, f64) {
    // reduction modulo pi/2 with a two-part constant, then Taylor sums on [-pi/4, pi/4]
    let q = (x / (PI / 2.0)).round();
    let y = (x - q * 1.5707963267948966) - q * 6.123233995736766e-17;
    let z = y * y;
    let (mut s, mut c, mut ts, mut tc) = (0.0, 0.0, y, 1.0);
    for k in 0..12 {
        s += ts;
        c += tc;
        let n = (2 * k) as f64;
        ts *= -z / ((n + 2.0) * (n + 3.0));
        tc *= -z / ((n + 1.0) * (n + 2.0));
    }
    match (q as i64).rem_euclid(4) {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}
fn arctan(x: f64) -> f64 {
    // three half-angle steps, then the series
    let mut t = x;
    for _ in 0..3 {
        t = t / (1.0 + (1.0 + t * t).sqrt());
    }
    let z = t * t;
    let mut s = 0.0;
    for k in (0..26).rev() {
        s = 1.0 / (2 * k + 1) as f64 - z * s;
    }
    8.0 * t * s
}
fn exp(x: f64) -> f64 {
    let y = x / 64.0;
    let mut s = 1.0;
    for k in (1..16).rev() {
        s = 1.0 + y * s / k as f64;
    }
    for _ in 0..6 {
        s *= s;
    }
    s
}

#[derive(Clone, Copy)]
struct Contact {
    lo: [f64; 3],
    hi: [f64; 3],
} // rho, sigma, delta (degrees)

// The six triangles (l, m): centre c_l = -p_l/|p_l|, second vertex p_m/|p_m|.
const TRI: [(usize, usize); 6] = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)];

struct Grid {
    n0: usize,
    n1: usize,
    nz: usize,
    lam: f64,
    cells: usize,
}

/// Unit vectors of the contacts in W and the cosine m of the cap radius for given parameters.
fn contacts(par: [f64; 3]) -> ([[f64; 2]; 3], f64) {
    let rad = PI / 180.0;
    let t1 = 0.5 * (par[1] + par[2]) * rad;
    let t2 = 0.5 * (par[1] - par[2]) * rad;
    let (s1, c1) = sin_cos(t1);
    let (s2, c2) = sin_cos(t2);
    ([[1.0, 0.0], [c1, s1], [c2, -s2]], (3.0 - 2.0 * par[0]) / (2.0 * par[0]))
}

/// X = rbar * n for all grid corners of one patch at fixed contact parameters. Row (s-index), column (zeta-index).
fn patch_corners(g: &Grid, par: [f64; 3], tri: usize, cap: bool, out: &mut Vec<[f64; 3]>) {
    let (p, m) = contacts(par);
    let (l, k) = TRI[tri];
    let c = [-p[l][0], -p[l][1]];
    // e: component of p_k orthogonal to c, normalised ; cos/sin of alpha = angle(c, p_k)
    let ca = c[0] * p[k][0] + c[1] * p[k][1];
    let w = [p[k][0] - ca * c[0], p[k][1] - ca * c[1]];
    let sa = (w[0] * w[0] + w[1] * w[1]).sqrt();
    let e = [w[0] / sa, w[1] / sa];
    let rho = par[0];
    let sr = rho.sqrt();
    let eta_cap = PI / 2.0 - arctan(m / (1.0 - m * m).sqrt());
    let ns = if cap { g.n0 } else { g.n1 };
    out.clear();
    for i in 0..=ns {
        let s = i as f64 / ns as f64;
        let grade = if cap { s } else { (exp(g.lam * s) - 1.0) / (exp(g.lam) - 1.0) };
        for j in 0..=g.nz {
            let (sz, cz) = sin_cos(PI / 2.0 * j as f64 / g.nz as f64);
            let eta = if cap {
                eta_cap * grade
            } else {
                let far = PI / 2.0 - arctan(cz * ca / sa); // cot(far) = cos(zeta) cot(alpha)
                eta_cap + (far - eta_cap) * grade
            };
            let (se, ce) = sin_cos(eta);
            let r = if cap { -sr * ce + (rho * ce * ce + 3.0 - rho).sqrt() } else { sr };
            out.push([r * (ce * c[0] + se * cz * e[0]), r * (ce * c[1] + se * cz * e[1]), r * se * sz]);
        }
    }
}

/// Upper bounds for the interpolation error of every cell on a contact box (section 7).
/// For X = r(t) * (rotations by w(t), zeta(t), eta(t)) u0:  |X''| <= |r''| + 2|r'| v + r (v^2 + a), v = |w'|+|zeta'|+|eta'|, a = |w''|+|zeta''|+|eta''|.
fn errors(g: &Grid, b: &Contact) -> Vec<f64> {
    let rad = PI / 180.0;
    let (r0, r1) = (b.lo[0], b.hi[0]);
    let hr = 0.5 * (r1 - r0);
    let hs = 0.5 * (b.hi[1] - b.lo[1]) * rad;
    let hd = 0.5 * (b.hi[2] - b.lo[2]) * rad;
    // m = 1.5/rho - 1 is decreasing in rho, 0 < m < 1
    let (m0, m1) = (1.5 / r1 - 1.0, 1.5 / r0 - 1.0);
    let q = (1.0 - m1 * m1).sqrt(); // smallest value of sqrt(1-m^2)
    let dm = 1.5 / (r0 * r0);
    let ddm = 3.0 / (r0 * r0 * r0);
    let e1 = dm / q; // |d eta_cap / d rho|
    let e2 = ddm / q + m1 * dm * dm / (q * q * q); // |second derivative|
    let eta_cap_max = PI / 2.0 - arctan(m0 / (1.0 - m0 * m0).sqrt());
    let sr = r1.sqrt();
    let (sr1, sr2) = (0.5 / r0.sqrt(), 0.25 / (r0 * r0.sqrt())); // derivatives of sqrt(rho)
    // cap radius r = -sqrt(rho) C + sqrt(rho C^2 + 3 - rho), C = cos eta. With h = rho C^2 + 3 - rho >= 3 - rho1 =: h0:
    let h0 = 3.0 - r1;
    let sh = h0.sqrt();
    let re = sr + r1 / sh; // |dr/deta|
    let ree = sr + 2.0 * r1 / sh + r1 * r1 / (h0 * sh); // |d2r/deta2|
    let rr = sr1 + 0.5 / sh; // |dr/drho|
    let rrr = sr2 + 0.25 / (h0 * sh); // |d2r/drho2|
    let rer = sr1 + 1.0 / sh + 0.5 * r1 / (h0 * sh); // |d2r/(deta drho)|
    let hz = PI / 4.0 / g.nz as f64;
    let total = |ddr: f64, dr: f64, v: f64, a: f64| ddr + 2.0 * dr * v + sr * (v * v + a);
    let mut out = Vec::with_capacity(g.cells);
    for tri in 0..6 {
        let (l, k) = TRI[tri];
        // alpha: 180 - t1, 180 - t2 or sigma - 180 ; smallest value on the box
        let (a_min, a_max) = match (l, k) {
            (0, 1) | (1, 0) => (180.0 - 0.5 * (b.hi[1] + b.hi[2]), 180.0 - 0.5 * (b.lo[1] + b.lo[2])),
            (0, 2) | (2, 0) => (180.0 - 0.5 * (b.hi[1] - b.lo[2]), 180.0 - 0.5 * (b.lo[1] - b.hi[2])),
            _ => (b.lo[1] - 180.0, b.hi[1] - 180.0),
        };
        assert!(a_min > 46.0 && a_max < 90.0);
        let (sa, ca) = sin_cos(a_min * rad);
        let ct = ca / sa; // largest cot(alpha)
        // derivatives of far = pi/2 - arctan(cos zeta cot alpha)
        let fz = ct;
        let fzz = ct + 2.0 * ct * ct * ct;
        let fa = 1.0; // valid because alpha > 45 degrees
        let faa = 0.3850 / (sa * sa * sa * sa); // c(1-c^2) <= 0.3850, |sin 2 alpha| <= 1
        // speeds of w (position angle of c_l) and alpha in sigma and delta
        let w_speed = if l == 0 { 0.0 } else { 0.5 };
        let (as_, ad) = if (l, k) == (1, 2) || (l, k) == (2, 1) { (1.0, 0.0) } else { (0.5, 0.5) };
        for cap in [true, false] {
            let ns = if cap { g.n0 } else { g.n1 };
            for i in 0..ns {
                let hs_cell = 0.5 / ns as f64;
                let s1 = (i + 1) as f64 / ns as f64;
                let (mut e_s, mut e_z, mut e_r, mut e_sig, mut e_del): (f64, f64, f64, f64, f64);
                if cap {
                    let v = eta_cap_max; // eta = eta_cap * s
                    e_s = total(ree * v * v, re * v, v, 0.0);
                    e_z = sr;
                    let (v, a) = (s1 * e1, s1 * e2);
                    let dr = rr + re * v;
                    let ddr = rrr + 2.0 * rer * v + ree * v * v + re * a;
                    e_r = total(ddr, dr, v, a);
                    e_sig = sr * w_speed * w_speed;
                    e_del = e_sig;
                } else {
                    let gmax = (exp(g.lam * s1) - 1.0) / (exp(g.lam) - 1.0);
                    let gmin = (exp(g.lam * (s1 - 2.0 * hs_cell)) - 1.0) / (exp(g.lam) - 1.0);
                    let g1 = g.lam * exp(g.lam * s1) / (exp(g.lam) - 1.0);
                    let g2 = g.lam * g1;
                    // |far - eta_cap| <= max(90 deg - smallest cap radius, largest cap radius - smallest alpha)
                    let width = arctan(m1 / (1.0 - m1 * m1).sqrt()).max(eta_cap_max - a_min * rad);
                    e_s = total(0.0, 0.0, width * g1, width * g2);
                    e_z = total(0.0, 0.0, 1.0 + gmax * fz, gmax * fzz);
                    e_r = total(sr2, sr1, (1.0 - gmin) * e1, (1.0 - gmin) * e2);
                    e_sig = total(0.0, 0.0, w_speed + gmax * fa * as_, gmax * faa * as_ * as_);
                    e_del = total(0.0, 0.0, w_speed + gmax * fa * ad, gmax * faa * ad * ad);
                }
                e_s *= 0.5 * hs_cell * hs_cell;
                e_z *= 0.5 * hz * hz;
                e_r *= 0.5 * hr * hr;
                e_sig *= 0.5 * hs * hs;
                e_del *= 0.5 * hd * hd;
                let e = (e_s + e_z + e_r + e_sig + e_del) * 1.000001 + 1e-9;
                for _ in 0..g.nz {
                    out.push(e);
                }
            }
        }
    }
    out
}

struct Level {
    corners: Vec<[[f64; 3]; 32]>, // 8 contact corners x 4 position corners
    centre: Vec<[f64; 4]>,        // mean of the corners, radius of a ball containing all X of the cell on this contact box
    err: Vec<f64>,
}
fn level(g: &Grid, b: &Contact) -> Level {
    let err = errors(g, b);
    let mut corners = vec![[[0.0; 3]; 32]; g.cells];
    let mut buf = Vec::new();
    for mu in 0..8 {
        let mut par = [0.0; 3];
        for k in 0..3 {
            par[k] = if mu >> k & 1 == 1 { b.hi[k] } else { b.lo[k] };
        }
        let mut base = 0;
        for tri in 0..6 {
            for cap in [true, false] {
                patch_corners(g, par, tri, cap, &mut buf);
                let ns = if cap { g.n0 } else { g.n1 };
                let w = g.nz + 1;
                for i in 0..ns {
                    for j in 0..g.nz {
                        let c = &mut corners[base + i * g.nz + j];
                        c[4 * mu] = buf[i * w + j];
                        c[4 * mu + 1] = buf[i * w + j + 1];
                        c[4 * mu + 2] = buf[(i + 1) * w + j];
                        c[4 * mu + 3] = buf[(i + 1) * w + j + 1];
                    }
                }
                base += ns * g.nz;
            }
        }
    }
    let mut centre = Vec::with_capacity(g.cells);
    for (c, e) in corners.iter().zip(&err) {
        let mut m = [0.0; 3];
        for v in c {
            for k in 0..3 {
                m[k] += v[k] / 32.0;
            }
        }
        let mut r: f64 = 0.0;
        for v in c {
            r = r.max(((v[0] - m[0]).powi(2) + (v[1] - m[1]).powi(2) + (v[2] - m[2]).powi(2)).sqrt());
        }
        centre.push([m[0], m[1], m[2], r + e + 1e-12]);
    }
    Level { corners, centre, err }
}
#[inline(always)]
fn form(a: &[f64], b: &[f64], c: f64) -> f64 {
    a[0] * a[0] + a[1] * a[1] + a[2] * a[2] + b[0] * b[0] + b[1] * b[1] + b[2] * b[2] - 2.0 * (a[0] * b[0] + a[1] * b[1] + c * a[2] * b[2])
}
/// Does the ball test already give sqrt(D) <= s?
#[inline(always)]
fn ball_ok(l: &Level, i: usize, j: usize, c: f64, s: f64) -> bool {
    let (a, b) = (&l.centre[i], &l.centre[j]);
    let q = s - a[3] - b[3];
    q > 0.0 && form(&a[..3], &b[..3], c) + 1e-12 <= q * q
}
/// Upper bound of sqrt(D) from the 128 corners.
fn corner_bound(l: &Level, i: usize, j: usize, c: f64) -> f64 {
    let mut m: f64 = 0.0;
    for mu in 0..8 {
        for a in &l.corners[i][4 * mu..4 * mu + 4] {
            for b in &l.corners[j][4 * mu..4 * mu + 4] {
                m = m.max(form(a, b, c));
            }
        }
    }
    (m + 1e-12).sqrt() + l.err[i] + l.err[j] + 1e-12
}

type Pair = (u32, u32, u16); // cells and angle index

struct Run<'a> {
    g: &'a Grid,
    cosines: Vec<f64>,
    s: f64,
    max_depth: usize,
    largest: f64,
    failing: u64,
    fine: u64,
}
impl Run<'_> {
    /// Test the listed pairs on a contact box; pairs that stay open are tested on its eight halves.
    fn refine(&mut self, b: &Contact, pairs: &[Pair], depth: usize) {
        self.fine += pairs.len() as u64;
        let l = level(self.g, b);
        let mut open = Vec::new();
        for &(i, j, a) in pairs {
            let c = self.cosines[a as usize];
            if ball_ok(&l, i as usize, j as usize, c, self.s) {
                continue;
            }
            let v = corner_bound(&l, i as usize, j as usize, c);
            if v <= self.s {
                self.largest = self.largest.max(v);
            } else {
                open.push((i, j, a));
            }
        }
        drop(l);
        self.split(b, open, depth);
    }
    fn split(&mut self, b: &Contact, open: Vec<Pair>, depth: usize) {
        if open.is_empty() {
            return;
        }
        if depth == self.max_depth {
            self.failing += open.len() as u64;
            return;
        }
        for k in 0..8 {
            let mut h = *b;
            for d in 0..3 {
                let mid = 0.5 * (b.lo[d] + b.hi[d]);
                if k >> d & 1 == 1 {
                    h.lo[d] = mid;
                } else {
                    h.hi[d] = mid;
                }
            }
            self.refine(&h, &open, depth + 1);
            if self.failing > 0 {
                return;
            }
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: verify2 fans.txt LIMIT [box id]");
        exit(3);
    }
    let limit: f64 = args[2].parse().unwrap();
    let text = fs::read_to_string(&args[1]).unwrap();
    let mut lines = text.lines();
    let n_boxes: usize = lines.next().unwrap().trim().parse().unwrap();
    let (mut tested, mut failed, mut largest) = (0, 0, 0.0f64);
    for _ in 0..n_boxes {
        let head: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
        assert!(head.len() == 12);
        let num = |k: usize| -> f64 { head[k].parse().unwrap() };
        let (n0, n1, nz) = (num(1) as usize, num(2) as usize, num(3) as usize);
        let g = Grid { n0, n1, nz, lam: num(4), cells: 6 * (n0 + n1) * nz };
        let step = num(5);
        let top = (90.0 / step).round() as i32;
        assert!(top as f64 * step == 90.0);
        // read the two profiles
        let (mut f, mut h) = (Vec::with_capacity(g.cells), Vec::with_capacity(g.cells));
        for _ in 0..6 * (n0 + n1) {
            let row = lines.next().unwrap().as_bytes();
            assert!(row.len() == 2 * nz);
            for z in row.chunks(2) {
                let (u, v) = (z[0] as i32 - 35, z[1] as i32 - 35);
                assert!(u >= -1 && v >= -1 && u <= top && v <= top && u.max(0) + v.max(0) <= top);
                f.push(u);
                h.push(v);
            }
        }
        if args.len() > 3 && args[3] != head[0] {
            continue;
        }
        // contact box, slightly enlarged so that it contains the decimal box
        let mut b = Contact { lo: [0.0; 3], hi: [0.0; 3] };
        for k in 0..3 {
            let (c, r) = (num(6 + k), num(9 + k) * (1.0 + 1e-9) + 1e-11);
            b.lo[k] = c - r;
            b.hi[k] = c + r;
        }
        let cosines: Vec<f64> = (0..=2 * top).map(|k| sin_cos(k as f64 * step * PI / 180.0).1).collect();
        let mut run = Run { g: &g, cosines, s: limit.sqrt(), max_depth: 3, largest: 0.0, failing: 0, fine: 0 };
        let whole = level(&g, &b);
        let mut open: Vec<Pair> = Vec::new();
        let mut pairs: u64 = 0;
        for colour in 0..3 {
            // colour 0: the pair 1/0 with half width f; 1: the pair 2/4 with half width h; 2: the reserve colour 3
            let list: Vec<usize> = (0..g.cells)
                .filter(|&i| match colour {
                    0 => f[i] >= 0,
                    1 => h[i] >= 0,
                    _ => f[i].max(0) + h[i].max(0) < top,
                })
                .collect();
            for (x, &i) in list.iter().enumerate() {
                for &j in &list[x..] {
                    // largest difference of bearings of two points of this colour (Lemma 4)
                    let a = match colour {
                        0 => f[i] + f[j],
                        1 => h[i] + h[j],
                        _ => {
                            let (lo1, hi1) = (f[i].max(0), top - h[i].max(0));
                            let (lo2, hi2) = (f[j].max(0), top - h[j].max(0));
                            2 * top - (lo2 - hi1).max(lo1 - hi2).max(0)
                        }
                    };
                    let c = run.cosines[a as usize];
                    if ball_ok(&whole, i, j, c, run.s) {
                        continue;
                    }
                    let v = corner_bound(&whole, i, j, c);
                    if v <= run.s {
                        run.largest = run.largest.max(v);
                    } else {
                        open.push((i as u32, j as u32, a as u16));
                    }
                }
                pairs += (list.len() - x) as u64;
                if open.len() > 2_000_000 {
                    break;
                }
            }
        }
        let n_open = open.len();
        drop(whole);
        if n_open > 2_000_000 {
            run.failing = n_open as u64; // hopeless: far too many open pairs
        } else {
            run.split(&b, open, 0);
        }
        tested += 1;
        if run.failing > 0 {
            failed += 1;
        }
        largest = largest.max(run.largest * run.largest);
        println!(
            "{} cells {} pairs {} open after the whole box {} fine tests {} largest corner bound {:.6} {}",
            head[0], g.cells, pairs, n_open, run.fine, run.largest * run.largest, if run.failing > 0 { "FAIL" } else { "ok" }
        );
    }
    println!("boxes tested {}, failed {}, limit {}, T = {:.6}", tested, failed, limit, (limit / 3.0).sqrt());
    if failed > 0 || tested == 0 {
        exit(1);
    }
}

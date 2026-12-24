// Second, independent check of the one-step inequality (OSI), REDUCTION.md section 5, for the rows of table.txt.
// Differences from certify.c: exact integer arithmetic only (no floating point), Cartesian squares for both points
// instead of (lambda, nu) boxes, four-way splitting, quotients cleared by multiplication. No slack: exactly (OSI).
// Build: rustc -O -C overflow-checks=on -o verify2 verify2.rs   (an overflow aborts)
// Run: ./verify2 table.txt [mutation]
// Mutations (must make the check fail): 1 = drop the clause on alpha, 2 = factor 3/2 in (F) replaced by 2, 3 = drop T2 and T3.
use std::env;
use std::fs;
const Q: i64 = 1 << 20; // one unit of length
type R = (i64, i64);
struct Dir { c: i64, s: i64, h: i64, l: i64 } // cos = c/h, sin = s/h, L = l/1024
#[derive(Clone, Copy)]
struct Cell { x: i64, y: i64, d: i64 }
struct Row { dirs: Vec<Dir>, mmax: i64, msub: i64, has_sub: bool }
struct Pt { cell: Cell, m: R, sub: bool, r2lo: i64 }
fn lin(a: i64, b: i64, k: &Cell) -> R { // range of a x + b y on the square
    let v = a * k.x + b * k.y; let p = a * k.d; let q = b * k.d;
    (v + p.min(0) + q.min(0), v + p.max(0) + q.max(0)) }
fn sqr(u: i64, d: i64) -> R { let v = u + d; let (p, q) = (u * u, v * v); (if u <= 0 && v >= 0 { 0 } else { p.min(q) }, p.max(q)) }
fn norm2(k: &Cell) -> R { let (a, b) = (sqr(k.x, k.d), sqr(k.y, k.d)); (a.0 + b.0, a.1 + b.1) }
fn prod(a: R, b: R) -> R { let v = [a.0 * b.0, a.0 * b.1, a.1 * b.0, a.1 * b.1]; (*v.iter().min().unwrap(), *v.iter().max().unwrap()) }
fn ceil_div(a: i128, b: i128) -> i128 { let q = a.div_euclid(b); if a.rem_euclid(b) > 0 { q + 1 } else { q } }
// Ms(r2) = 2 r2/(3 r2 - 1) >= value/Q, rounded down, for r2 <= hi
fn ms_floor(hi: i64) -> i64 { let r = hi.max(Q * Q) as i128; let one = (Q as i128) * (Q as i128); ((2 * r * Q as i128).div_euclid(3 * r - one)) as i64 }
// Membership in S(beta, mu): false only if no point of the square (with some admissible M <= mhi) belongs to it.
fn member(k: &Cell, g: &Dir, sub: bool, mhi: i64, mmax: i64, mutation: i32) -> bool {
    if k.y > 0 { return false; }
    let p = lin(g.c, -g.s, k); let q = lin(g.s, g.c, k); if p.1 < 0 || q.1 < 0 { return false; }
    if !sub { if k.x > mhi.min(mmax) { return false; } mutation == 3 || q.1 >= g.s * Q }
    else { let r = norm2(k); if k.x > Q || r.1 < Q * Q { return false; } if mutation == 3 { return true; }
        let ms = ms_floor(r.1); mhi >= ms && q.1 as i128 * Q as i128 >= g.s as i128 * Q as i128 * ms as i128 } }
// Is lhs <= max(1, M_t/M_c) rhs possible for some M_c >= mmin?  Returns the largest useful M_c (0 if K = 1 suffices), or None.
fn factor(lhs: i64, rhs: i64, t: &Pt, csub: bool, mmin: i64, mtop: i64) -> Option<i64> {
    if lhs <= rhs { return Some(0); }
    if rhs <= 0 || (t.sub && !csub) { return None; }
    let m = ceil_div(t.m.1 as i128 * rhs as i128, lhs as i128).min(mtop as i128) as i64;
    if m >= mmin { Some(m) } else { None } }
struct Ctx<'a> { row: &'a Row, mutation: i32, nt: u64, nc: u64 }
impl<'a> Ctx<'a> {
    // true if some c in the square may satisfy (A) or (B) with t
    fn search(&mut self, t: &Pt, n: usize, i: usize, csub: bool, k: Cell, te: i64, xi: i64) -> bool {
        self.nc += 1; let row = self.row; let (g, e) = (&row.dirs[i], &row.dirs[n]);
        let top = if csub { Q } else { row.mmax };
        if !member(&k, g, csub, top, row.mmax, self.mutation) { return false; }
        let ce = lin(g.c, -g.s, &k); if ce.0 * 1024 > (g.c * 1024 + g.l * g.h) * Q { return false; } // lambda_c <= L
        let r2 = norm2(&k); let mmin = if csub { row.msub.max(ms_floor(r2.1)) } else { Q.max(k.x) };
        let (tx, ty): (R, R) = ((t.cell.x, t.cell.x + t.cell.d), (t.cell.y, t.cell.y + t.cell.d));
        let (cx, cy): (R, R) = ((k.x, k.x + k.d), (k.y, k.y + k.d));
        let (u, v) = (prod(tx, cy), prod(ty, cx)); let cross = (u.0 - v.1, u.1 - v.0); let mut pos = false;
        if cross.1 >= 0 { if let Some(m) = factor(te, ce.1, t, csub, mmin, top) {
            if m == 0 || t.sub || self.mutation == 1 { pos = true; } else {
                // nu_t >= alpha (P_c - b).f with alpha from N >= nn/nd, D <= dn/dd
                let pj = lin(e.s, e.c, &k).0 - e.s * Q; let nu = lin(e.s, e.c, &t.cell).1 - e.s * Q;
                let (at, ac) = ((3 * Q - 2 * t.m.0) as i128 * Q as i128, (3 * Q - 2 * m) as i128 * Q as i128);
                let nn = t.r2lo as i128 - at; let dn = r2.1 as i128 - ac; // N = nn/at, D = dn/ac
                let excluded = if pj <= 0 { false }
                    else if at <= 0 { nu < pj }                                  // N infinite, alpha = 1
                    else if nn <= 0 { nu < 0 }                                   // alpha = 0
                    else if ac <= 0 { nu < 0 }                                   // D unbounded, alpha >= 0
                    else if dn * at <= nn * ac { nu < pj }                       // D <= N, alpha = 1
                    else { (nu as i128) * at * dn < nn * ac * (pj as i128) };
                if !excluded { pos = true; } } } }
        if !pos && cross.0 <= 0 { let cj = lin(e.c, -e.s, &k); if factor(xi, cj.1, t, csub, mmin, top).is_some() { pos = true; } }
        if !pos { return false; }
        if k.d <= Q >> 11 { return true; }
        let d = k.d / 2; for (a, b) in [(d, d), (d, 0), (0, d), (0, 0)] { if self.search(t, n, i, csub, Cell { x: k.x + a, y: k.y + b, d }, te, xi) { return true; } }
        false }
    fn cover(&mut self, t: &Pt, n: usize, i: usize, csub: bool, te: i64, xi: i64) -> bool { // c ranges over x in [-8, 2], y in [-8, 0]
        let w = 2 * Q; for a in -4..1 { for b in -4..0 { if self.search(t, n, i, csub, Cell { x: a * w, y: b * w, d: w }, te, xi) { return true; } } } false }
    fn kills(&mut self, t: &Pt, n: usize, i: usize) -> bool {
        let g = &self.row.dirs[i]; let e = &self.row.dirs[n]; let te = lin(g.c, -g.s, &t.cell).0;
        let (fa, fb) = if self.mutation == 2 { (1, 2) } else { (2, 3) };
        if fa * te <= fb * g.c * Q { return false; }
        if te * 1024 <= (g.c * 1024 + g.l * g.h) * Q { return false; }
        let xi = lin(e.c, -e.s, &t.cell).0;
        !self.cover(t, n, i, false, te, xi) && !(self.row.has_sub && self.cover(t, n, i, true, te, xi)) }
    fn exclude(&mut self, n: usize, sub: bool, k: Cell, m: R, last: &mut usize) -> bool {
        self.nt += 1; let e = &self.row.dirs[n];
        if !member(&k, e, sub, m.1, self.row.mmax, self.mutation) { return true; }
        let p = lin(e.c, -e.s, &k); if p.1 * 1024 < (e.c * 1024 + e.l * e.h) * Q { return true; } // lambda_t < L
        let t = Pt { cell: k, m, sub, r2lo: norm2(&k).0 };
        if *last > 0 && *last < n && self.kills(&t, n, *last) { return true; }
        for i in (1..n).rev() { if i != *last && self.kills(&t, n, i) { *last = i; return true; } }
        if k.d <= Q >> 17 { return false; }
        let (d, mid) = (k.d / 2, (m.0 + m.1) / 2); let split = (m.1 - m.0) > k.d / 2 && m.1 - m.0 > 8;
        for (a, b) in [(0, 0), (0, d), (d, 0), (d, d)] { let c = Cell { x: k.x + a, y: k.y + b, d };
            if split { if !self.exclude(n, sub, c, (m.0, mid), last) || !self.exclude(n, sub, c, (mid, m.1), last) { return false; } }
            else if !self.exclude(n, sub, c, m, last) { return false; } }
        true }
}
fn main() {
    let a: Vec<String> = env::args().collect(); let text = fs::read_to_string(&a[1]).unwrap(); let mutation: i32 = if a.len() > 2 { a[2].parse().unwrap() } else { 0 };
    let mut prev = 1024i64; let mut all = true;
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let v: Vec<i64> = line.split_whitespace().map(|z| z.parse().unwrap()).collect(); let (k0, k1, j) = (v[0], v[1], v[2] as usize); assert!(v.len() == 3 + 3 * j);
        let mut dirs = vec![Dir { c: 1, s: 0, h: 1, l: 0 }];
        for q in 0..j { let (n, d, l) = (v[3 + 3 * q], v[4 + 3 * q], v[5 + 3 * q]); assert!(n > 0 && d > 0 && n < 1024 && d < 1024 && l >= 0 && l <= 1024); dirs.push(Dir { c: d * d - n * n, s: 2 * n * d, h: d * d + n * n, l }); }
        for q in 1..=j { let (g, f) = (&dirs[q - 1], &dirs[q]); let (cr, dt) = (g.c * f.s - g.s * f.c, g.c * f.c + g.s * f.s); assert!(cr > 0 && dt > 0 && cr * 10000 < 1736 * g.h * f.h); }
        let e = &dirs[j]; assert!(e.c < 0 && e.c * 10000 > -7933 * e.h); let end_ok = e.l * e.h <= -1024 * e.c;
        let mmax = (1536 * Q + k0 - 1) / k0; let msub = 1024 * Q / k1;
        let row = Row { dirs, mmax, msub, has_sub: k1 > 1024 }; let mut cx = Ctx { row: &row, mutation, nt: 0, nc: 0 };
        let mut good = end_ok && k0 == prev && k1 >= k0; prev = k1; let mut fail = 0; let w = 2 * Q;
        'dirs: for n in 1..=j { for sub in [false, true] { if sub && !row.has_sub { continue; } let m = if sub { (msub, Q) } else { (Q, mmax) }; let mut last = 0;
            for a in -4..1 { for b in -4..0 { if !cx.exclude(n, sub, Cell { x: a * w, y: b * w, d: w }, m, &mut last) { good = false; fail = n; break 'dirs; } } } } }
        all &= good; println!("mu_b in [{}, {}]/1024: directions {}, cells t {} c {}: {}", k0, k1, j, cx.nt, cx.nc, if good { "verified".to_string() } else { format!("FAILED at direction {}", fail) }); }
    all &= prev == 1536; println!("{}", if all { "ALL VERIFIED: (OSI) for every mu_b in [1, 3/2]" } else { "NOT VERIFIED" }); std::process::exit(if all { 0 } else { 1 });
}

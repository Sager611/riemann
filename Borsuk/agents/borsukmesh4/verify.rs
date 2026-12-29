// Independent verifier. Work in four affine coordinates; compute polynomial
// coefficients directly, not by inspecting the producer's reference geometry.
#![deny(warnings)]
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::str::SplitWhitespace;

const Q: i128 = 10_000_000;
const LIMIT: i128 = 9_998_000;
type Point = [i64; 5];
type Face = [usize; 3];

struct Input<'a>(SplitWhitespace<'a>);
impl Input<'_> {
    fn num(&mut self, max: usize) -> usize {
        let n = self.0.next().expect("number").parse().expect("integer");
        assert!(n <= max);
        n
    }
    fn pt(&mut self, max: i64) -> Point {
        let mut p = [0; 5];
        for i in [0, 1, 2, 4] {
            let x: i64 = self.0.next().expect("entry").parse().expect("signed");
            assert!((-max..=max).contains(&x));
            p[i] = x;
        }
        p[3] = -p[0] - p[1] - p[2];
        assert!((-max..=max).contains(&p[3]));
        p
    }
}

fn cross(v: Point, w: Point, u: Point) -> [i128; 4] {
    let mut res = [0; 4];
    for j in 0..4 {
        let k = |i: usize| [0, 1, 2, 4][(j + i) % 4];
        let (a, b, c) = (k(1), k(2), k(3));
        let m = |i: usize, j: usize| {
            i128::from(w[i]) * i128::from(u[j]) - i128::from(w[j]) * i128::from(u[i])
        };
        res[j] = (i128::from(v[a]) * m(b, c) - i128::from(v[b]) * m(a, c)
            + i128::from(v[c]) * m(a, b))
            * if j % 2 == 0 { 1 } else { -1 };
    }
    res
}
fn sign(a: [i128; 4], b: Point) -> i128 {
    let [x, y, z, _, t] = b.map(i128::from);
    (a[0] * x + a[1] * y + a[2] * z + a[3] * t).signum()
}
fn positive(u: Point, v: Point) -> bool {
    u.iter().zip(v).map(|(x, y)| x * y).sum::<i64>() > 0
}

struct Domain {
    mid: [i128; 6],
    half: [i128; 6],
    total: i64,
}
impl Domain {
    fn new(name: &str, w: i128) -> Domain {
        assert!((0..500000).contains(&w));
        let lower = match name {
            "regular" => [400000; 6],
            "one" => [3364485, 0, 0, 0, 0, 0],
            _ => panic!("shape"),
        };
        let mut d = Domain {
            mid: [0; 6],
            half: [0; 6],
            total: 0,
        };
        for j in 0..6 {
            let a = (lower[j] - w).max(0);
            let b = lower[j] + w + i128::from(j == 0 && name == "one");
            d.mid[j] = 2 * Q - a - b;
            d.half[j] = b - a;
            d.total += i64::try_from(b).unwrap();
        }
        assert!(i128::from(d.total) < Q);
        d
    }
    fn support(&self, y: Point, n: Point, id: usize) {
        if id == 4 {
            assert!(2 * i128::from(y[4]) <= -Q);
            return;
        }
        let v = n.map(i128::from);
        let mut a = [0_i128; 5];
        for i in 0..5 {
            a[i] = 2 * i128::from(y[i]) - v[i];
            if i < 4 {
                a[i] += Q / 2;
            }
        }
        a[id] -= 2 * Q;
        let mut lower = 4 * Q * v[4] * a[4];
        let mut h = 0;
        for i in 0..4 {
            for j in i + 1..4 {
                let value = v[i] * a[j] + v[j] * a[i];
                lower -= self.mid[h] * value + self.half[h] * value.abs();
                h += 1;
            }
        }
        assert!(lower >= 4 * Q * Q * Q, "support");
    }
    fn diam(&self, u: Point, v: Point) {
        let diff: [i64; 5] = std::array::from_fn(|i| u[i] - v[i]);
        let x = diff[4] * diff[4];
        let a = diff[..4].iter().map(|t| t * t).sum::<i64>();
        if i128::from(x) * 2 * Q + i128::from(a) * (Q + i128::from(self.total))
            <= 2 * Q * LIMIT * LIMIT
        {
            return;
        }
        let mut upper = 2 * Q * i128::from(x);
        let mut h = 0;
        for i in 0..4 {
            for j in i + 1..4 {
                let k = i128::from(diff[i] * diff[j]);
                upper += self.half[h] * k.abs() - self.mid[h] * k;
                h += 1;
            }
        }
        assert!(upper <= 2 * Q * LIMIT * LIMIT, "diameter");
    }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 4);
    let box6 = Domain::new(&args[2], args[3].parse().unwrap());
    let mut text = String::new();
    std::fs::File::open(&args[1])
        .unwrap()
        .take(40_000_001)
        .read_to_string(&mut text)
        .unwrap();
    assert!(text.len() <= 40_000_000);
    let mut inp = Input(text.split_whitespace());
    let base = inp.num(50000);
    let n = inp.num(120000);
    let nt = inp.num(200000);
    let pieces = inp.num(600000);
    assert!(base >= 5 && n >= base && nt > 0 && pieces >= nt);
    let (dirs, tags): (Vec<_>, Vec<_>) = (0..base).map(|_| (inp.pt(50000), inp.num(4))).unzip();
    let x: Vec<_> = (0..n).map(|_| inp.pt(20_000_000)).collect();
    let cells: Vec<([usize; 4], usize)> = (0..nt)
        .map(|_| (std::array::from_fn(|_| inp.num(base - 1)), inp.num(4)))
        .collect();
    let mut mask = vec![0u8; n];
    let mut index: BTreeMap<Vec<usize>, usize> = (0..base).map(|i| (vec![i], i)).collect();
    let mut boundary = BTreeSet::<Face>::new();
    let mut degree = 0;
    let mut nseen = 0;
    for (row, c) in cells {
        let t = row.map(|i| tags[i]);
        let mut interior = true;
        let carrier: Point = std::array::from_fn(|i| row.iter().map(|&j| dirs[j][i]).sum());
        for i in 0..4 {
            let mut f = [row[(i + 1) % 4], row[(i + 2) % 4], row[(i + 3) % 4]];
            f.sort_unstable();
            let [a, b, d] = f.map(|j| dirs[j]);
            let normal = cross(a, b, d);
            let start = sign(normal, dirs[row[i]]);
            let hit = sign(normal, [17, 41, 97, -348, 193]);
            assert!(start != 0 && hit != 0);
            interior &= hit == start;
            if !boundary.remove(&f) {
                boundary.insert(f);
            }
            assert!(positive(carrier, dirs[row[i]]));
        }
        if interior {
            degree += 1;
        }
        for tp in 0..5 {
            if !t.contains(&tp) {
                continue;
            }
            let normal = inp.pt(30_000_000);
            nseen += 1;
            for set in 1usize..16 {
                let mut key = Vec::new();
                let mut chosen = BTreeSet::<usize>::new();
                for j in 0..4 {
                    if set & (1 << j) != 0 {
                        key.push(row[j]);
                        chosen.insert(t[j]);
                    }
                }
                if key.len() != chosen.len() || !chosen.contains(&tp) {
                    continue;
                }
                key.sort_unstable();
                let num = index.len();
                let id = *index.entry(key).or_insert(num);
                assert!(id < n && positive(carrier, x[id]));
                mask[id] |= 1 << c;
                box6.support(x[id], normal, tp);
            }
        }
    }
    assert!(
        inp.0.next().is_none()
            && index.len() == n
            && boundary.is_empty()
            && nseen == pieces
            && degree % 2 == 1
    );
    let mut tested = 0_u64;
    for i in 0..n {
        assert!(mask[i] != 0);
        box6.diam(x[i], [0; 5]);
        for j in 0..i {
            if mask[i] & mask[j] != 0 {
                box6.diam(x[i], x[j]);
                tested += 1;
            }
        }
    }
    println!(
        "PASS {}: {} ray hits, {} coloured pairs",
        args[2], degree, tested
    );
}

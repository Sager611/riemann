// Independent lifted-Gram packing count. Label weights in units 1/12.
#![deny(warnings)]
use std::cmp::max;

type Row = [i64; 4];
type Minors = [i64; 6];

fn cross(u: Row, v: Row) -> Minors {
    [
        u[0] * v[1] - u[1] * v[0],
        u[0] * v[2] - u[2] * v[0],
        u[0] * v[3] - u[3] * v[0],
        u[1] * v[2] - u[2] * v[1],
        u[1] * v[3] - u[3] * v[1],
        u[2] * v[3] - u[3] * v[2],
    ]
}
fn det(x: Minors, y: Minors) -> i128 {
    let [a, b, c, d, e, f] = x.map(i128::from);
    let [g, h, i, j, k, l] = y.map(i128::from);
    a * l - b * k + c * j + d * i - e * h + f * g
}
fn qualifies(d: Row, a: Row, b: Row, c: Row, f: Row) -> bool {
    let ab = cross(a, b);
    let cd = cross(c, f);
    let den = det(ab, cd);
    if den <= 0
        || ab[0] <= 0
        || a[0] <= 0
        || i128::from(ab[0]) * i128::from(c[2]) + i128::from(ab[3]) * i128::from(c[0])
            <= i128::from(ab[1]) * i128::from(c[1])
    {
        return false;
    }
    let x = det(cross(d, b), cd);
    let y = det(cross(a, d), cd);
    let z = det(ab, cross(d, f));
    let t = det(ab, cross(c, d));
    // We solved (1000*lower4-aa^t) x=d, a=1000-d.
    let [g, h, i, j] = d.map(i128::from);
    let total = den + g * x + h * y + i * z + j * t;
    let first = total - 1000 * (x + y + z + t);
    if total <= 0 || 10 * first < total || 10000 * x.min(y).min(z).min(t) < total {
        return false;
    }
    100000 * den < 38156 * total && 10000 * den > 2682 * total
}

fn main() {
    let n = std::env::args()
        .nth(1)
        .map_or(8, |s| s.parse::<i64>().expect("grid size"));
    assert!((2..=16).contains(&n));
    let mut checked = 0i64;
    let mut passed = 0i64;
    for i in 0..n {
        for j in i..n {
            for k in j..n {
                for m in k..n {
                    // The distinguished vertex has maximal distance sum, minimal index sum.
                    let mut divisor = 1;
                    for v in 0..n {
                        let copies = [i, j, k, m].iter().filter(|&&w| v == w).count();
                        divisor *= [1, 1, 2, 6, 24][copies];
                    }
                    let d = [i, j, k, m].map(|x| 967 - 41 * x);
                    let a = d.map(|x| 1000 - x);
                    let base = i + j + k + m;
                    for u in 0..n {
                        for v in 0..n {
                            for w in max(0, base - i - u - v)..n {
                                let aa = [
                                    1000000 - a[0] * a[0],
                                    1000 * (33 + 41 * u) - a[0] * a[1],
                                    1000 * (33 + 41 * v) - a[0] * a[2],
                                    1000 * (33 + 41 * w) - a[0] * a[3],
                                ];
                                for l in 0..n {
                                    for b in max(0, base - j - u - l)..n {
                                        let bb = [
                                            aa[1],
                                            1000000 - a[1] * a[1],
                                            1000 * (33 + 41 * l) - a[1] * a[2],
                                            1000 * (33 + 41 * b) - a[1] * a[3],
                                        ];
                                        for c in max(0, max(base - k - v - l, base - m - w - b))..n
                                        {
                                            let cc = [
                                                aa[2],
                                                bb[2],
                                                1000000 - a[2] * a[2],
                                                1000 * (33 + 41 * c) - a[2] * a[3],
                                            ];
                                            let dd = [aa[3], bb[3], cc[3], 1000000 - a[3] * a[3]];
                                            let ties = 1 + [
                                                i + u + v + w,
                                                j + u + l + b,
                                                k + v + l + c,
                                                m + w + b + c,
                                            ]
                                            .iter()
                                            .filter(|&&z| z == base)
                                            .count()
                                                as i64;
                                            let count = 1440 / (divisor * ties);
                                            checked += count;
                                            if qualifies(d, aa, bb, cc, dd) {
                                                passed += count;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(checked, 12 * n.pow(10));
    assert_eq!(passed % 12, 0);
    println!(
        "{} levels: {} labelled, at least {} boxes",
        n,
        passed / 12,
        (passed + 1439) / 1440
    );
}

"""Exact FORM I features, harmonics, dual feasibility and clipped objective."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import comb, factorial, gcd, isqrt, lcm

from data import DEGREE_CUTOFF, DEN, NROWS, PAIRS, V, Mid, require


def dot(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    return sum(x*y for x, y in zip(a, b, strict=True))


G = tuple(tuple(dot(a, b) for b in V) for a in V)
S = tuple(G[i][i] for i in range(25))
Orbit = tuple[str, int, int, tuple[tuple[int, int, int], ...]]


@cache
def orbits() -> list[Orbit]:
    order = {p: j for j, p in enumerate(PAIRS)}
    group = []
    for p in permutations(range(5)):
        pairs = [(p[i], p[j]) for i, j in PAIRS]
        ix = [order[tuple(sorted(pair))] for pair in pairs]
        group.append(([*p, *(5+i for i in ix), *(15+i for i in ix)],
                      [1]*5+[1 if i < j else -1 for i, j in pairs]+[1]*10))
    out: list[Orbit] = []
    seen = set()
    for kind in ('f', 'ff', 'll', 'fl', 'xx'):
        for i in range(25):
            for j in [i] if kind == 'f' else range(25):
                if kind == 'fl' and i == j:
                    continue
                count: Counter[tuple[int, int]] = Counter()
                for perm, sign in group:
                    a, b = perm[i], perm[j]
                    pair = (a, b) if kind == 'fl' or a <= b else (b, a)
                    count[pair] += (sign[i] if kind == 'f' else
                                    sign[i]*sign[j] if kind in ('ff', 'xx') else 1)
                sig = tuple((a, b, w) for (a, b), w in sorted(count.items()) if w)
                if not sig or (kind, sig) in seen or (
                    kind, tuple((a, b, -w) for a, b, w in sig)
                ) in seen:
                    continue
                seen.add((kind, sig))
                out.append((kind, i, j, sig))
    assert Counter(o[0] for o in out) == {'f': 2, 'ff': 11, 'll': 15, 'fl': 19, 'xx': 11}
    return out


def features(a: Mid, den: int) -> list[Q]:
    # f_i = u_i/(den sqrt(S_i)), ell_i = l_i/(den S_i).
    u = [dot(x, v) for x, v in zip(a, V, strict=True)]
    l = [tuple(S[i]*x-u[i]*v for x, v in zip(a[i], V[i], strict=True)) for i in range(25)]
    lv = [[dot(x, v) for v in V] for x in l]

    def value(kind: str, i: int, j: int) -> Q:
        if kind == 'f':
            return Q(u[i], 5*den)
        if kind == 'ff':
            return Q(u[i]*u[j], 25*den**2)
        if kind == 'll':
            return Q(dot(l[i], l[j]), S[i]*S[j]*den**2)
        if kind == 'fl':
            return Q(u[i]*lv[j][i], 25*S[j]*den**2)
        return Q(lv[i][j]*lv[j][i], 25*S[i]*S[j]*den**2)

    return [sum((w*value(kind, i, j) for i, j, w in sig), Q(0))/120
            for kind, _, _, sig in orbits()]


def harmonic(k: int) -> list[Q]:
    # K(t) = t P(t²), K'(t) = v(t²), K''(t) = t B(t²).
    assert 1 <= k <= DEGREE_CUTOFF and k % 2 == 1
    p = tuple(Q((-1)**m*comb(k-m, m)*2**(k-2*m), k+1)
              for m in range(k//2, -1, -1))

    @cache
    def terms(s: Q) -> tuple[Q, Q, Q]:
        u = sum((c*s**j for j, c in enumerate(p)), Q(0))
        v = sum(((2*j+1)*c*s**j for j, c in enumerate(p)), Q(0))
        b = sum((2*j*(2*j+1)*c*s**(j-1) for j, c in enumerate(p) if j), Q(0))
        return u, v, b

    def value(kind: str, i: int, j: int) -> Q:
        s = Q(G[i][j]**2, S[i]*S[j])
        g, t_scaled = 1-s, Q(G[i][j], 25)
        u, v, b = terms(s)
        if kind == 'ff':
            return t_scaled*u
        if kind == 'll':
            return (2+s)*v-s*g*b
        if kind == 'fl':
            return Q(S[i], 25)*g*v
        if kind == 'xx':
            return t_scaled*g*(g*b-v)
        return Q(0)

    return [sum((w*value(kind, i, j) for i, j, w in sig), Q(0))/120
            for kind, _, _, sig in orbits()]


def solve(matrix: list[list[Q]], rhs: list[int]) -> list[Q]:
    """Fraction-free elimination, with independent verification of every equation."""
    m, n = len(matrix), len(matrix[0])
    rows = []
    for row, b in zip(matrix, rhs, strict=True):
        d = lcm(*(x.denominator for x in row))
        r = [x.numerator*(d//x.denominator) for x in row] + [b*d]
        content = gcd(*r) or 1
        rows.append([x//content for x in r])
    prev = 1
    pivot_cols = []
    for j in range(n):
        k = len(pivot_cols)
        active = [i for i in range(k, m) if rows[i][j]]
        if not active:
            continue
        pivot = min(active, key=lambda i: rows[i][j].bit_length())
        rows[k], rows[pivot] = rows[pivot], rows[k]
        head = rows[k]
        p = head[j]
        for r in rows[k+1:]:
            b = r[j]
            for t in range(j+1, n+1):
                r[t], rem = divmod(p*r[t]-b*head[t], prev)
                assert rem == 0
            r[j] = 0
        prev = p
        pivot_cols.append(j)
    rank = len(pivot_cols)
    if any(row[-1] for row in rows[rank:]):
        raise ValueError(f'exact inconsistency; matrix rank {rank}, augmented rank {rank+1}')
    if rank != n:
        raise ValueError(f'exact consistent dependence: rank {rank}/{n}; pivots {pivot_cols}')
    x = [Q(0)]*n
    for i in range(n-1, -1, -1):
        r = rows[i]
        x[i] = (r[-1]-sum((r[j]*x[j] for j in range(i+1, n)), Q(0)))/r[i]
    assert all(sum(a*z for a, z in zip(row, x, strict=True)) == b
               for row, b in zip(matrix, rhs, strict=True))
    return x


C_SCALE = 10**15
ROOT_SCALE = 10**24
ROOT_LO = Q(isqrt(5*ROOT_SCALE**2), ROOT_SCALE)
ROOT_HI = ROOT_LO + Q(1, ROOT_SCALE)
EXP_TAIL = Q(2*3**33, factorial(33))


def exp_clip(t: Q) -> tuple[Q, Q]:
    # Taylor to degree 32 for 0 <= t <= 3: tail <= 2 * 3^33/33!.
    assert sum(Q(3**j, factorial(j)) for j in range(10)) > 20
    if t >= 3:
        return Q(20), Q(20)
    if t <= -3:
        return Q(1, 20), Q(1, 20)
    x = abs(t)
    lo = term = Q(1)
    for j in range(1, 33):
        term *= x/j
        lo += term
    hi = lo + EXP_TAIL
    if t < 0:
        lo, hi = 1/hi, 1/lo
    return max(Q(1, 20), min(Q(20), lo)), max(Q(1, 20), min(Q(20), hi))


def c_interval(a: Mid, den: int) -> tuple[Q, Q]:
    # At vertices f_i = (A_i)_i sqrt(5)/2.
    v = [a[i][i] for i in range(5)]
    b = Q(20*sum(v)+40*min(v), 2*den)
    t0, t1 = sorted((1+b*ROOT_LO, 1+b*ROOT_HI))
    lo, hi = exp_clip(t0)[0], exp_clip(t1)[1]
    return Q(lo.numerator*C_SCALE//lo.denominator, C_SCALE), Q(
        -(-hi.numerator*C_SCALE//hi.denominator), C_SCALE)


def check_weights(y: list[Q], z: list[Q]) -> None:
    require(min(y) > Q("0.00124487"), "dual y sign/margin")
    require(min(z) > Q("0.000000212835"), "dual z sign/margin")


def check_clip() -> None:
    require(ROOT_LO**2 < 5 < ROOT_HI**2, "sqrt(5) interval")
    require(Q(3, 34) < Q(1, 2), "Taylor tail ratio")
    require(exp_clip(Q(3)) == (Q(20), Q(20))
            and exp_clip(Q(-3)) == (Q(1, 20), Q(1, 20)), "clip saturation")


def certify(mid: list[Mid], degrees: list[int], counts: list[int]) -> list[Q]:
    check_clip()
    feat = [features(a, DEN) for a in mid]
    harm = [[-x for x in harmonic(k)] for k in degrees]
    matrix = [[Q(1)]*NROWS+[Q(0)]*len(degrees), *map(list, zip(*(feat+harm), strict=True))]
    x = solve(matrix, [1]+[0]*58)
    y, z = x[:NROWS], x[NROWS:]
    check_weights(y, z)
    rhs = Q(0)
    for w, count, a in zip(y, counts, mid, strict=True):
        lo, hi = c_interval(a, DEN)
        require(Q(1, 20) <= lo <= hi <= 20, "clip interval bounds")
        rhs += w * (1-count) * (lo if count > 1 else hi)
    require(rhs < Q("-1.79991484"), "dual objective cutoff")
    print("Certified: rank 56, 58 balances and mass 1; "
          "min y > 0.00124487, min z > 0.000000212835, RHS < -1.79991484.")
    return x

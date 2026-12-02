"""Build Borsuk/agents/lean6/T4Chk.lean (agent lean6):
T4Red.lean (verbatim, built by build_t4red.py) + t4chk_part1/2/3.txt + [certificate data + final theorems].
Usage: uv run --no-project python Borsuk/agents/lean6/build_t4chk.py [--test | CERT OUT]
  --test: no certificate (compile the checker and its soundness only) -> T4Chk_test.lean
  CERT: output of t4cert.c (T4CERT=... run), OUT: Lean file (default T4Cell_0369.lean)."""
import hashlib
import pathlib
import sys
from fractions import Fraction

D = pathlib.Path(__file__).resolve().parent


def frac_lit(q: Fraction) -> str:
    return '(%d / %d : ℚ)' % (q.numerator, q.denominator) if q.denominator != 1 else '(%d : ℚ)' % q.numerator


def real_lit(q: Fraction) -> str:
    return '(%d / %d : ℝ)' % (q.numerator, q.denominator) if q.denominator != 1 else '(%d : ℝ)' % q.numerator


def fx(h: str) -> Fraction:
    return Fraction(*float.fromhex(h).as_integer_ratio())


def convert(cert: str) -> tuple[list[Fraction], str, int]:
    toks = open(cert).read().split()
    pos = 0

    def nxt() -> str:
        nonlocal pos
        t = toks[pos]
        pos += 1
        return t
    assert nxt() == 'T4CERT' and nxt() == 'GK' and nxt() == '28'
    assert nxt() == 'R0'; nxt(); assert nxt() == 'DMAX'; assert fx(nxt()) == Fraction(1653, 16384)
    assert nxt() == 'C'; assert fx(nxt()) == Fraction(-7, 32); assert nxt() == 'ZT'; assert fx(nxt()) == Fraction(1, 2)
    assert nxt() == 'T3'
    T3 = [[fx(nxt()) for _ in range(3)] for _ in range(3)]
    assert T3[1][0] == 0 and T3[2][0] == 0 and T3[2][1] == 0
    out: list[str] = []
    nleaf = 0

    def tree() -> object:
        nonlocal nleaf
        t = nxt()
        if t == 'L':
            nleaf += 1
            return [nxt() for _ in range(30)]
        assert t == 'N', t
        return [tree() for _ in range(8)]

    def emit(node: object) -> None:
        if isinstance(node[0], str):
            out.append('L ' + ' '.join(node))
            return
        ch = node

        def sub(b0: int, b1: int | None, b2: int | None) -> None:
            if b1 is None:
                out.append('N 1'); sub(b0, 0, None); sub(b0, 1, None)
            elif b2 is None:
                out.append('N 2'); sub(b0, b1, 0); sub(b0, b1, 1)
            else:
                emit(ch[b0 + 2 * b1 + 4 * b2])
        out.append('N 0')
        sub(0, None, None)
        sub(1, None, None)
    for cell in range(2):
        for ax in range(4):
            for sg in (-1, 1):
                assert nxt() == 'FACE' and int(nxt()) == cell and int(nxt()) == ax and int(nxt()) == sg
                emit(tree())
    assert nxt() == 'END' and nxt() == 'OK' and pos == len(toks)
    Tl = [T3[0][0], T3[0][1], T3[0][2], T3[1][1], T3[1][2], T3[2][2]]
    return Tl, ' '.join(out), nleaf


def tail(Tl: list[Fraction], data: str) -> str:
    t00, t01, t02, t11, t12, t22 = Tl
    i00, i11, i22 = 1 / t00, 1 / t11, 1 / t22
    i01 = -t01 / (t00 * t11)
    i12 = -t12 / (t11 * t22)
    i02 = (t01 * t12 - t02 * t11) / (t00 * t11 * t22)
    T = [[t00, t01, t02], [0, t11, t12], [0, 0, t22]]
    I = [[i00, i01, i02], [0, i11, i12], [0, 0, i22]]
    for a in range(3):
        for b in range(3):
            assert sum(T[a][k] * I[k][b] for k in range(3)) == (1 if a == b else 0)
    tm = ', '.join(frac_lit(q) for q in Tl)
    inv = ('![![%s, %s, %s, 0], ![0, %s, %s, 0], ![0, 0, %s, 0], ![0, 0, 0, 1]]'
           % tuple(real_lit(q) for q in (i00, i01, i02, i11, i12, i22)))
    return '''
/-! ## 8. Certificate (crux's t4vert.c run with dyadic multipliers: t4cert.c, r₀ = 0.369, D = 1653/16384, C = -7/32)
and Theorem T4 -/

namespace T4Chk
open T4Red T4Red.L6

/-- crux's direction matrix T3 (exact binary64 entries of t4vert.c). -/
def T3c : TMat := ⟨%(tm)s⟩

/-- Certificate: per (cell, facet) a binary tree, preorder; tokens "N ax" | "L" + 30 integers. -/
def certData : String := "%(data)s"

theorem cert_ok : certOK T3c (1653 / 16384) (-7 / 32) (certTrees certData) = true := by native_decide

theorem Tsurj : Function.Surjective (TmatR T3c).mulVec := by
  refine surj_of_rightInv _ (Matrix.of %(inv)s) ?_
  ext i j
  fin_cases i <;> fin_cases j <;> simp [TmatR, T3c, Matrix.mul_apply, Fin.sum_univ_four] <;> norm_num

theorem cover_0369 : ∀ (cyl : Bool) (u : Fin 4 → ℝ), (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
    DirGood4 (1653 / 16384) (-7 / 32) cyl (fun j => (TmatR T3c).mulVec u j.castSucc)
      ((TmatR T3c).mulVec u (Fin.last 3)) := by
  have h := cert_sound T3c (1653 / 16384) (-7 / 32) (by norm_num) (by norm_num) _ cert_ok
  have e1 : (((1653 / 16384 : ℚ)) : ℝ) = 1653 / 16384 := by norm_num
  have e2 : (((-7 / 32 : ℚ)) : ℝ) = -7 / 32 := by norm_num
  rw [e1, e2] at h
  exact h

end T4Chk

/-- **Theorem T4 (agent crux) in Lean.** Four contacts at pairwise distance ≤ 1 on S(o, √r), r ≥ 0.369, holding
o with positive weights: the deep cap {⟨x - o, n⟩ ≤ -7/32} and the four contact cylinders have diameter < 1. -/
theorem T4Cell_0369 : T4Red.T4Cell (369 / 1000) (-7 / 32) :=
  T4Red.T4Cell_of_cover (369 / 1000) (-7 / 32) (1653 / 16384) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (T4Chk.TmatR T4Chk.T3c) T4Chk.Tsurj T4Chk.cover_0369

#print axioms T4Chk.cert_sound
#print axioms T4Chk.cover_0369
#print axioms T4Cell_0369
''' % {'tm': tm, 'data': data, 'inv': inv}


def main() -> None:
    red = (D / 'T4Red.lean').read_text()
    assert 'theorem T4Cell_of_cover' in red, 'build T4Red.lean first (build_t4red.py)'
    parts = ''.join((D / n).read_text() for n in ('t4chk_part1.txt', 't4chk_part2.txt', 't4chk_part3.txt'))
    head_imports = 'import Mathlib.Data.Rat.Floor\nimport Mathlib.Algebra.Order.Floor.Ring\n'
    red = red.replace('import Mathlib.Tactic.LinearCombination\n', 'import Mathlib.Tactic.LinearCombination\n' + head_imports, 1)
    if len(sys.argv) > 1 and sys.argv[1] == '--test':
        out = red + parts + '\n#print axioms T4Chk.cert_sound\n'
        (D / 'T4Chk_test.lean').write_text(out)
        print('wrote T4Chk_test.lean', len(out.splitlines()), 'lines')
        return
    cert = sys.argv[1]
    outp = D / (sys.argv[2] if len(sys.argv) > 2 else 'T4Cell_0369.lean')
    Tl, data, nleaf = convert(cert)
    sha = hashlib.sha256(open(cert, 'rb').read()).hexdigest()
    out = red + parts + tail(Tl, data)
    out = out.replace('open scoped InnerProductSpace\n', '-- certificate: %s (sha256 %s), %d leaves\n\nopen scoped InnerProductSpace\n' % (pathlib.Path(cert).name, sha, nleaf), 1)
    outp.write_text(out)
    print('wrote', outp.name, len(out), 'chars,', nleaf, 'leaves')


if __name__ == '__main__':
    main()

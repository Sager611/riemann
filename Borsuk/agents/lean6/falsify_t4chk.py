"""Falsification test of the T4 checker (agent lean6): evaluate treeOK on one face with the true certificate data
and with three corruptions; expected true, false, false, false.
Usage: uv run --no-project python Borsuk/agents/lean6/falsify_t4chk.py CERT  -> Borsuk/agents/lean6/T4Chk_falsify.lean"""
import pathlib
import sys

D = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(D))
from build_t4chk import convert, frac_lit  # noqa: E402


def face_tokens(data: str, idx: int) -> list[str]:
    toks = data.split()
    pos = 0

    def tree() -> list[str]:
        nonlocal pos
        out = []
        t = toks[pos]
        if t == 'L':
            out = toks[pos:pos + 31]
            pos += 31
            return out
        assert t == 'N'
        out = toks[pos:pos + 2]
        pos += 2
        return out + tree() + tree()
    trees = [tree() for _ in range(16)]
    assert pos == len(toks)
    return trees[idx]


def main() -> None:
    Tl, data, _ = convert(sys.argv[1])
    idx = 8 + 2 * 3 + 0          # CAP, axis 3, sign -1 (64 leaves)
    ok = face_tokens(data, idx)
    # corruption 1: first leaf, candidate a: theta0 x 16
    c1 = list(ok)
    li = c1.index('L')
    c1[li + 1] = str(int(c1[li + 1]) * 16 + 1)
    # corruption 2: first leaf, candidate b: kt + 2^28 (adds 1 to its z-multiplier μt)
    c2 = list(ok)
    c2[li + 16 + 12] = str(int(c2[li + 16 + 12]) + 2 ** 28)
    # corruption 3: the face as one leaf (the first leaf's candidates on the whole face)
    c3 = ok[li:li + 31]
    tm = ', '.join(frac_lit(q) for q in Tl)
    head = (D / 'T4Red.lean').read_text().split('-- BEGIN lean6 T4Red BODY')[0]
    head = head.replace('import Mathlib.Tactic.LinearCombination\n', 'import Mathlib.Tactic.LinearCombination\nimport Mathlib.Data.Rat.Floor\nimport Mathlib.Algebra.Order.Floor.Ring\n', 1)
    part1 = (D / 't4chk_part1.txt').read_text()
    tests = '\nnamespace T4Chk\n\ndef T3c : TMat := ⟨%s⟩\n\n' % tm
    for name, tk in (('ok', ok), ('bad1', c1), ('bad2', c2), ('bad3', c3)):
        tests += 'def face_%s : String := "%s"\n' % (name, ' '.join(tk))
    tests += '''
def evalFace (s : String) : Option Bool :=
  (parseTree 1000000 ((s.splitOn " ").filter (· ≠ ""))).map fun (t, _) =>
    treeOK T3c (1653 / 16384) false (ztQ false (-7 / 32)) (zbQ false (-7 / 32)) 3 (-1) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ t

#eval (evalFace face_ok, evalFace face_bad1, evalFace face_bad2, evalFace face_bad3)

end T4Chk
'''
    out = head + 'namespace L6\nend L6\n\nend T4Red\n' + part1 + tests
    (D / 'T4Chk_falsify.lean').write_text(out)
    print('wrote T4Chk_falsify.lean', len(out), 'chars; face tokens', len(ok))


if __name__ == '__main__':
    main()

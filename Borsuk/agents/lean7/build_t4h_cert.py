
"""Build the T4h' certificate modules L7T4hC_<TAG>.lean (agent lean7) from t4cert.c outputs.
Usage (repo root): uv run --no-project python Borsuk/agents/lean7/build_t4h_cert.py [TAG ...]
Reads Borsuk/agents/lean7/aws/t4h_<TAG>.cert.gz and t4h_pieces.txt; writes [local file]<TAG>.lean."""
import os as _paths_os
import gzip
import hashlib
import pathlib
import re
import sys
from fractions import Fraction

ROOT = pathlib.Path(__file__).resolve().parents[3]
D7 = ROOT / 'Borsuk/agents/lean7'
MODS = ROOT / (_paths_os.environ.get('RIEMANN_PATH_D3DD273AD5', 'input-d3dd273ad5'))
DVAL = Fraction(529, 8192)


def fx(h: str) -> Fraction:
    return Fraction(*float.fromhex(h).as_integer_ratio())


def lit(q: Fraction) -> str:
    s = '%d' % q.numerator if q.denominator == 1 else '%d / %d' % (q.numerator, q.denominator)
    return '(' + s + ')'


def t3c_lean6() -> list[Fraction]:
    t = (ROOT / 'Borsuk/agents/lean7/src/L7T4hChk.lean').read_text()
    m = re.search(r'def T3h : TMat := ⟨(.*?)⟩', t, re.S)
    vals = []
    for part in m.group(1).replace('\n', ' ').split(', '):
        part = part.strip().strip('()').replace(' : ℚ', '')
        if '/' in part:
            a, b = part.split('/')
            vals.append(Fraction(int(a), int(b)))
        else:
            vals.append(Fraction(int(part)))
    return vals


def convert(text: str, C: Fraction) -> tuple[str, int]:
    toks = text.split()
    pos = 0

    def nxt() -> str:
        nonlocal pos
        t = toks[pos]
        pos += 1
        return t
    assert nxt() == 'T4CERT' and nxt() == 'GK' and nxt() == '28'
    assert nxt() == 'R0'
    nxt()
    assert nxt() == 'DMAX'
    assert fx(nxt()) == DVAL
    assert nxt() == 'C'
    assert fx(nxt()) == C
    assert nxt() == 'ZT'
    assert fx(nxt()) == Fraction(1, 2)
    assert nxt() == 'T3'
    T3 = [[fx(nxt()) for _ in range(3)] for _ in range(3)]
    Tl = [T3[0][0], T3[0][1], T3[0][2], T3[1][1], T3[1][2], T3[2][2]]
    assert T3[1][0] == 0 and T3[2][0] == 0 and T3[2][1] == 0
    assert Tl == t3c_lean6(), 'T3 differs from T3h (L7T4hChk.lean)'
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
                out.append('N 1')
                sub(b0, 0, None)
                sub(b0, 1, None)
            elif b2 is None:
                out.append('N 2')
                sub(b0, b1, 0)
                sub(b0, b1, 1)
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
    return ' '.join(out), nleaf


def main() -> None:
    pieces = {}
    for ln in (D7 / 't4h_pieces.txt').read_text().split('\n'):
        if ln.strip():
            tag, lo, hi, c = ln.split()
            pieces[tag] = (Fraction(lo), Fraction(hi), Fraction(c))
    tags = sys.argv[1:] or sorted(pieces)
    MODS.mkdir(parents=True, exist_ok=True)
    for tag in tags:
        lo, hi, C = pieces[tag]
        raw = gzip.open(D7 / 'aws' / ('t4h_%s.cert.gz' % tag)).read()
        outtxt = (D7 / 'aws' / ('t4h_%s.out' % tag)).read_text()
        assert 'ALL OK' in outtxt
        inp = (D7 / 'aws' / ('t4h_%s.in' % tag)).read_text().split()
        assert Fraction(inp[7]) == lo and Fraction(inp[8]) == hi and Fraction(inp[2]) == C and Fraction(inp[1]) == DVAL
        data, nleaf = convert(raw.decode(), C)
        sha = hashlib.sha256(raw).hexdigest()
        args = '%s %s %s %s' % (lit(DVAL), lit(lo), lit(hi), lit(C))
        lean = '''import L7T4hChk

/-! T4h' certificate %(tag)s (agent lean7): D = 529/8192, h ∈ [%(lo)s, %(hi)s], C = %(C)s;
t4cert.c run (Borsuk/agents/lean7/t4h_run.sh), %(nleaf)d leaves, certificate sha256 %(sha)s. -/

namespace T4HC
open T4Red T4Red.L6 T4Chk

def certData_%(tag)s : String := "%(data)s"

theorem cert_ok_%(tag)s : certOKh T3h %(args)s (certTrees certData_%(tag)s) = true := by
  native_decide

theorem T4hCell_%(tag)s : T4H.T4hCell %(args)s := by
  have h := T4hCell_of_cert %(args)s (by norm_num) (by norm_num) _ cert_ok_%(tag)s
  push_cast at h
  exact h

end T4HC

#print axioms T4HC.T4hCell_%(tag)s
''' % {'tag': tag, 'lo': lo, 'hi': hi, 'C': C, 'nleaf': nleaf, 'sha': sha, 'data': data, 'args': args}
        (MODS / ('L7T4hC_%s.lean' % tag)).write_text(lean)
        print(tag, nleaf, 'leaves', len(lean), 'chars')


if __name__ == '__main__':
    main()


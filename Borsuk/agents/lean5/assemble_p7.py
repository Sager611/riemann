"""Assemble the P7Cell Lean proof (agent lean5): shared header once + lean5 body + lean4 body + final theorem.
Usage: uv run --no-project python Borsuk/agents/lean5/assemble_p7.py LEAN4_FILE OUT_FILE [R0_LEAN D_LEAN COVER_NAME]
Then: bash .scratch/lean4/leanrun.sh -- lake env lean OUT_FILE   (from the repo root)
  LEAN4_FILE: lean4's checker file = imports, 'open scoped InnerProductSpace', 'namespace P7Red' + shared header +
              'end P7Red', then lean4's body (namespace P7Chk, providing Tmat, Tmat_surj and the cover theorem).
  Defaults: R0_LEAN = 1957/5000, D_LEAN = 215/871, COVER_NAME = cover_1957 (INTERFACE.md section 2).
Checks: both files contain the frozen header (INTERFACE.md section 1) character-for-character."""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
IFACE = HERE.parent / 'lean4' / 'p7lean' / 'INTERFACE.md'


def frozen_header():
    t = IFACE.read_text()
    a = t.index('```lean\n') + len('```lean\n')
    return t[a:t.index('```', a)]


def imports(text):
    return [ln for ln in text.splitlines() if ln.startswith('import ')]


def main():
    lean4 = pathlib.Path(sys.argv[1]).read_text()
    out = pathlib.Path(sys.argv[2])
    r0 = sys.argv[3] if len(sys.argv) > 3 else '1957/5000'
    dd = sys.argv[4] if len(sys.argv) > 4 else '215/871'
    cover = sys.argv[5] if len(sys.argv) > 5 else 'cover_1957'
    hdr = frozen_header()
    mine = (HERE / 'P7Red.lean').read_text()
    assert hdr in mine, 'lean5 file lacks the frozen header'
    assert hdr in lean4, 'lean4 file lacks the frozen header'
    body5 = mine[mine.index('-- BEGIN lean5 BODY'):mine.index('-- END lean5 BODY') + len('-- END lean5 BODY')]
    # lean4 body: everything after the first 'end P7Red' that closes the header block
    k = lean4.index(hdr) + len(hdr)
    m = re.search(r'^end P7Red\s*$', lean4[k:], re.M)
    assert m, 'no end P7Red after the header in the lean4 file'
    body4 = lean4[k + m.end():]
    imps = []
    for ln in imports(mine) + imports(lean4):
        if ln not in imps:
            imps.append(ln)
    final = ('\n/-! ## Assembly: P7Cell ' + r0 + ' -/\n\n'
             'theorem P7Cell_final : P7Red.P7Cell (' + r0 + ') :=\n'
             '  P7Red.P7Cell_of_dirGood (' + r0 + ') (' + dd + ') (by norm_num) (by norm_num) (by norm_num) (by norm_num)\n'
             '    (P7Red.dirGood_of_cover _ P7Chk.Tmat P7Chk.Tmat_surj P7Chk.' + cover + ')\n\n'
             '#print axioms P7Cell_final\n')
    text = ('\n'.join(imps) + '\n\n/-! # P7Cell in Lean: assembled by Borsuk/agents/lean5/assemble_p7.py '
            '(shared header + lean5 reduction + lean4 checker) -/\n\nopen scoped InnerProductSpace\n\n'
            'namespace P7Red\n\n' + hdr + '\n' + body5 + '\n\nend P7Red\n' + body4.rstrip('\n') + '\n' + final)
    out.write_text(text)
    print('wrote', out, len(text.splitlines()), 'lines')


if __name__ == '__main__':
    main()



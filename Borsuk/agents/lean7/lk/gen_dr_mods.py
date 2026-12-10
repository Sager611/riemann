"""Generate the lean7 DR certificate modules (agent lean7).
Writes Borsuk/agents/lean7/lk/mods/: L7Box, L7DRChk (copies of src/), L7DRQ (DR5Q data), L7DRT_<j>_<i> (one DR5TREE file
each, native_decide), L7DRC_<j> (one DR5COVER file each).  Data files: lk/mods/data/ (hard links of dr5's files, gitignored).
Usage (repo root): uv run --no-project python Borsuk/agents/lean7/lk/gen_dr_mods.py"""
import os as _paths_os
import hashlib
import os
import pathlib
import shutil

ROOT = pathlib.Path(__file__).resolve().parents[4]
LK = ROOT / 'Borsuk/agents/lean7/lk'
MODS = LK / 'mods'
SRC = ROOT / 'Borsuk/agents/lean7/src'


def sha(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    for m in ('L7Box', 'L7DRChk', 'L7CovChk', 'L7DRSound', 'L7CovSound', 'L7DRMain', 'L7DRObl', 'L7Final', 'L7DRFinal'):
        if (SRC / (m + '.lean')).exists():
            shutil.copy(SRC / (m + '.lean'), MODS / (m + '.lean'))
    built = ROOT / (_paths_os.environ.get('RIEMANN_PATH_D3DD273AD5', 'input-d3dd273ad5'))
    for m in ('L7Pow', 'L7Route', 'L7M5', 'L7Delta', 'L7DRRed', 'L7T4', 'L7T4hRed', 'L7T4hChk', 'L7T4hC_P10'):
        for ext in ('.olean', '.ilean'):
            dst = MODS / (m + ext)
            if dst.exists():
                dst.unlink()
            os.link(built / (m + ext), dst)
    lines = []
    (MODS / 'L7DRQ.lean').write_text(
        'import L7DRChk\n\n/-! DR5Q data (dr5, LEAN_IFACE v3 §5). -/\n\nnamespace DRC\n\n'
        'def qtxt : String := include_str "data/DR5Q.txt"\n\n'
        '/-- The parsed DR5Q data used by every DR certificate module. -/\n'
        'def qd : QData := (parseQ qtxt).getD qdata0\n\nend DRC\n')
    lines.append('DR5Q.txt sha256 %s' % sha(MODS / 'data/DR5Q.txt'))
    for j in range(15):
        for i in range(5):
            f = 'DR5TREE_%d_c%d.txt' % (j, i)
            (MODS / ('L7DRT_%d_%d.lean' % (j, i))).write_text(
                'import L7DRQ\n\nnamespace DRC\n\n'
                'def ttxt_%d_%d : String := include_str "data/%s"\n\n' % (j, i, f) +
                '/-- dr5 tree certificate, slice %d, cell %d (DR5TREE 2). -/\n' % (j, i) +
                'theorem tree_ok_%d_%d : treeFileOK qd %d %d ((parseTreeFile ttxt_%d_%d).getD treeFile0) = true := by\n'
                '  native_decide\n\nend DRC\n' % (j, i, j, i, j, i))
            lines.append('%s sha256 %s' % (f, sha(MODS / 'data' / f)))
        f = 'DR5COVER_%d.txt' % j
        (MODS / ('L7DRC_%d.lean' % j)).write_text(
            'import L7DRQ\nimport L7CovChk\n\nnamespace DRC\n\n'
            'def ctxt_%d : String := include_str "data/%s"\n\n' % (j, f) +
            '/-- dr5 cover certificate, slice %d (DR5COVER 1). -/\n' % j +
            'theorem cover_ok_%d : coverOK qd %d ctxt_%d = true := by\n'
            '  native_decide\n\nend DRC\n' % (j, j, j))
        lines.append('%s sha256 %s' % (f, sha(MODS / 'data' / f)))
    (LK / 'DATA_SHA256.txt').write_text('\n'.join(lines) + '\n')
    print(len(lines), 'data files')


if __name__ == '__main__':
    main()


"""Trust-surface audit of lean6's assembled Lean files (agent lean6; adapted from lean5/audit_p7.py).
Usage: uv run --no-project python Borsuk/agents/lean6/audit6.py LEAN_FILE [COMPILE_LOG]
Reports (code only: comments and string literals stripped): sorry/admit, axiom declarations, native_decide,
implemented_by/extern/unsafe/opaque/partial, set_option, notation/macro/syntax/elab, instance/attribute, csimp;
text identity of the definitions shared between namespaces (Settle4 vs T4Red: capBody, cylBody, T4Cell; Settle4 vs
P7Red: contactCell, P7Cell, Dp, powerCell, P7Pow); from the compile log: errors and every axiom used."""
import pathlib
import re
import sys

STD = {'propext', 'Classical.choice', 'Quot.sound'}


def strip(src: str) -> str:
    out: list[str] = []
    i, n, depth, in_str = 0, len(src), 0, False
    while i < n:
        c = src[i]
        if in_str:
            if c == '\\':
                out.append(' ')
                i += 2
                continue
            if c == '"':
                in_str = False
            out.append('\n' if c == '\n' else ' ')
            i += 1
            continue
        if src.startswith('/-', i):
            depth += 1
            out.append('  ')
            i += 2
            continue
        if depth > 0 and src.startswith('-/', i):
            depth -= 1
            out.append('  ')
            i += 2
            continue
        if depth > 0:
            out.append('\n' if c == '\n' else ' ')
            i += 1
            continue
        if src.startswith('--', i):
            j = src.find('\n', i)
            j = n if j < 0 else j
            out.append(' ' * (j - i))
            i = j
            continue
        if c == '"':
            in_str = True
            out.append(' ')
            i += 1
            continue
        out.append(c)
        i += 1
    return ''.join(out)


PATTERNS = [
    ('sorry/admit', r'\b(sorry|admit)\b'),
    ('axiom decl', r'^\s*(private\s+|protected\s+)?axiom\b'),
    ('native_decide (tactic)', r'(?<![.\w\x60])native_decide(?![.\w])'),
    ('ofReduceBool/trustCompiler', r'\b(ofReduceBool|reduceBool|trustCompiler)\b'),
    ('implemented_by/extern', r'\b(implemented_by|extern)\b'),
    ('unsafe/opaque/partial', r'^\s*(@\[[^\]]*\]\s*)?(private\s+|protected\s+|noncomputable\s+)*(unsafe|opaque|partial)\b'),
    ('set_option', r'\bset_option\b'),
    ('notation/macro/syntax/elab', r'^\s*(local\s+|scoped\s+)?(notation|infix|infixl|infixr|prefix|postfix|macro|macro_rules|syntax|elab|elab_rules)\b'),
    ('instance decl', r'^\s*(@\[[^\]]*\]\s*)?(private\s+|protected\s+|noncomputable\s+|local\s+|scoped\s+)*instance\b'),
    ('attribute', r'^\s*attribute\s*\['),
    ('csimp', r'\bcsimp\b'),
]


def defs(src: str, ns: str, head: str) -> list[str]:
    """Texts of every definition starting with head inside namespace blocks named ns (header line + indented lines)."""
    out = []
    for m in re.finditer(r'^namespace ' + re.escape(ns) + r'\n', src, re.M):
        end = src.find('\nend ' + ns + '\n', m.end())
        blk = src[m.end(): end if end >= 0 else len(src)]
        for d in re.finditer(r'^' + re.escape(head) + r'.*$', blk, re.M):
            lines = [d.group(0)]
            for ln in blk[d.end() + 1:].splitlines():
                if not ln.startswith('  '):
                    break
                lines.append(ln)
            out.append('\n'.join(lines))
    return out


def main() -> None:
    path = pathlib.Path(sys.argv[1])
    src = path.read_text()
    code = strip(src)
    lines = code.splitlines()
    raw = src.splitlines()
    print('# audit of', path, '(', len(raw), 'lines )')
    for name, pat in PATTERNS:
        rx = re.compile(pat)
        hits = [k for k, ln in enumerate(lines) if rx.search(ln)]
        print('%-28s %d' % (name, len(hits)))
        for k in hits[:12]:
            print('    L%d: %s' % (k + 1, raw[k].strip()[:140]))
    pairs = [('Settle4', 'T4Red', h) for h in ('def capBody', 'def cylBody', 'def T4Cell', 'abbrev E')] + \
            [('Settle4', 'P7Red', h) for h in ('def contactCell', 'def P7Cell', 'noncomputable def Dp', 'def powerCell', 'def P7Pow')]
    for a, b, h in pairs:
        da, db = defs(src, a, h), defs(src, b, h)
        if not da and not db:
            continue
        same = bool(da) and bool(db) and len(set(da + db)) == 1
        print('text %-24s %s == %s: %s (%d, %d copies)' % (h, a, b, same, len(da), len(db)))
        if not same:
            for t in sorted(set(da + db)):
                print('   ---\n' + t)
    if len(sys.argv) > 2:
        log = pathlib.Path(sys.argv[2]).read_text()
        errs = [ln for ln in log.splitlines() if ': error' in ln]
        warns = [ln for ln in log.splitlines() if ': warning' in ln]
        print('compile errors:', len(errs), ' warnings:', len(warns))
        for ln in errs[:10]:
            print('   ', ln[:160])
        allax: set[str] = set()
        for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", log, re.S):
            ax = [a.strip() for a in m.group(2).replace('\n', ' ').split(',') if a.strip()]
            allax.update(ax)
            nonstd = [a for a in ax if a not in STD]
            print('  %-44s nonstandard: %s' % (m.group(1), nonstd if nonstd else '-'))
        print('all axioms used:', sorted(allax))
        print('sorryAx used:', 'sorryAx' in allax)


if __name__ == '__main__':
    main()

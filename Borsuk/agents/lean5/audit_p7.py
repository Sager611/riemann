"""Trust-surface audit of a combined Lean file (agent lean5).
Usage: uv run --no-project python Borsuk/agents/lean5/audit_p7.py LEAN_FILE [COMPILE_LOG]
Reports (code only: comments and string literals stripped): sorry/admit, axiom declarations, native_decide,
implemented_by/extern/unsafe/opaque/partial, set_option, notation/macro/syntax/elab, instance and attribute
declarations, csimp; Settle4.P7Cell vs P7Red.P7Cell text; and, from the compile log, every axiom used."""
import pathlib
import re
import sys

STD = {'propext', 'Classical.choice', 'Quot.sound'}


def strip(src: str) -> str:
    """Remove nested block comments, line comments and string literals, keeping line structure."""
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
    ('native_decide (tactic)', r'(?<![.\w`])native_decide(?![.\w])'),
    ('ofReduceBool/trustCompiler', r'\b(ofReduceBool|reduceBool|trustCompiler)\b'),
    ('implemented_by/extern', r'\b(implemented_by|extern)\b'),
    ('unsafe/opaque/partial', r'^\s*(@\[[^\]]*\]\s*)?(private\s+|protected\s+|noncomputable\s+)*(unsafe|opaque|partial)\b'),
    ('set_option', r'\bset_option\b'),
    ('notation/macro/syntax/elab', r'^\s*(local\s+|scoped\s+)?(notation|infix|infixl|infixr|prefix|postfix|macro|macro_rules|syntax|elab|elab_rules)\b'),
    ('instance decl', r'^\s*(@\[[^\]]*\]\s*)?(private\s+|protected\s+|noncomputable\s+|local\s+|scoped\s+)*instance\b'),
    ('attribute', r'^\s*attribute\s*\['),
    ('csimp', r'\bcsimp\b'),
]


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
    def block(ns: str) -> str | None:
        a = src.find('namespace ' + ns + '\n')
        b = src.find('def P7Cell (r₀ : ℝ) : Prop :=', a) if a >= 0 else -1
        if b < 0:
            return None
        out = []
        for k, ln in enumerate(src[b:].splitlines()):
            if k > 0 and not ln.startswith('  '):
                break
            out.append(ln)
        return '\n'.join(out)
    s4, p7 = block('Settle4'), block('P7Red')
    print('P7Cell text Settle4 == P7Red:', s4 is not None and s4 == p7)
    if s4 != p7:
        print('   Settle4:', s4)
        print('   P7Red  :', p7)
    cc = re.findall(r'def contactCell \(p : Fin 5 → E\) \(i : Fin 5\) : Set E :=\n(.*?)\n', src)
    print('contactCell bodies:', len(cc), 'identical:', len(set(cc)) == 1)
    if len(sys.argv) > 2:
        log = pathlib.Path(sys.argv[2]).read_text()
        errs = [ln for ln in log.splitlines() if ': error' in ln]
        warns = [ln for ln in log.splitlines() if ': warning' in ln]
        print('compile errors:', len(errs), ' warnings:', len(warns))
        for ln in (errs + warns)[:10]:
            print('   ', ln[:160])
        allax: set[str] = set()
        for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", log):
            ax = [a.strip() for a in m.group(2).split(',') if a.strip()]
            allax.update(ax)
            nonstd = [a for a in ax if a not in STD]
            print('  %-40s nonstandard: %s' % (m.group(1), nonstd if nonstd else '-'))
        for m in re.finditer(r"'([^']+)' does not depend on any axioms", log):
            print('  %-40s no axioms' % m.group(1))
        print('all axioms used:', sorted(allax))


if __name__ == '__main__':
    main()




"""Final assembly (agent lean6): Borsuk/agents/lean6/Borsuk4_Types.lean =
  Route6.lean (lean4 obligations + lean4 pow_route + lean6 route, verbatim)
  + lean4's p7lean/P7Cell_<tag>.lean or P7Pow_<tag>.lean (verbatim)
  + lean6's T4Cell_0369.lean (T4Red + T4Chk + certificate, verbatim)
  + glue: Settle4.T4Cell (369/1000) (-7/32), the five-contact rule, Borsuk4 ↔ Open3 ∧ Open4 ∧ Open5 (no hypotheses).
Usage: uv run --no-project python Borsuk/agents/lean6/assemble_final.py [cell|pow] [OUT]
  cell: lean4 p7lean/P7Cell_38305.lean (P7Cell 7661/20000; theorem P7Cell_final)
  pow:  lean4 p7lean/P7Pow_3795.lean   (P7Pow 759/2000 1/4; theorem P7Pow_final)"""
import hashlib
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
D = pathlib.Path(__file__).resolve().parent
MODE = sys.argv[1] if len(sys.argv) > 1 else 'cell'
OUT = D / (sys.argv[2] if len(sys.argv) > 2 else ('Borsuk4_Types.lean' if MODE == 'cell' else 'Borsuk4_Types_pow.lean'))


def split(text: str) -> tuple[list[str], str]:
    imps = [ln for ln in text.splitlines() if ln.startswith('import ')]
    body = '\n'.join(ln for ln in text.splitlines() if not ln.startswith('import '))
    return imps, body


def main() -> None:
    route = D / 'Route6.lean'
    t4 = D / 'T4Cell_0369.lean'
    if MODE == 'cell':
        p7 = ROOT / 'Borsuk/agents/lean4/p7lean/P7Cell_38305.lean'
        need = 'theorem P7Cell_final : P7Red.P7Cell (7661/20000)'
        glue5 = ('theorem Settle4.P7Cell_7661 : Settle4.P7Cell (7661/20000) := P7Cell_final\n\n'
                 '/-- Five-contact rule at r₅ = 0.38305 (contact cells), no hypotheses. -/\n'
                 'theorem Settle4.P7Rule_final : Settle4.P7Rule (7661/20000) := Settle4.P7Rule_of_P7Cell _ Settle4.P7Cell_7661\n')
        r5 = '7661/20000'
    else:
        p7 = ROOT / 'Borsuk/agents/lean4/p7lean/P7Pow_3795.lean'
        need = 'theorem P7Pow_final : P7Red.P7Pow (759 / 2000) (1 / 4)'
        glue5 = ('theorem Settle4.P7Pow_759 : Settle4.P7Pow (759/2000) (1/4) := P7Pow_final\n\n'
                 '/-- Five-contact rule at r₅ = 0.3795 (power cells, β = 1/4), no hypotheses. -/\n'
                 'theorem Settle4.P7Rule_final : Settle4.P7Rule (759/2000) := Settle4.P7Rule_of_P7Pow _ _ Settle4.P7Pow_759\n')
        r5 = '759/2000'
    parts = [(route, 'theorem borsuk4_iff_open_cert'), (p7, need), (t4, 'theorem T4Cell_0369 : T4Red.T4Cell (369 / 1000) (-7 / 32)')]
    imps: list[str] = []
    bodies: list[str] = []
    shas: list[str] = []
    for path, marker in parts:
        text = path.read_text()
        assert marker in text, (path, marker)
        i, b = split(text)
        for ln in i:
            if ln not in imps:
                imps.append(ln)
        bodies.append(b.rstrip('\n'))
        shas.append('%s sha256 %s' % (path.relative_to(ROOT), hashlib.sha256(text.encode()).hexdigest()))
    tail = '''

/-! ## Glue (agent lean6): Theorem T4 and the five-contact rule plugged into the route by contact type.
T4Red.T4Cell and Settle4.T4Cell (and P7Red/Settle4 P7Cell, P7Pow) are the same Prop: identical text over the same
EuclideanSpace ℝ (Fin 4); the identifications below are definitional. -/

/-- **Theorem T4 (four contacts, r ≥ 0.369)** in Settle4 form. -/
theorem Settle4.T4Cell_369 : Settle4.T4Cell (369/1000) (-7/32) := T4Cell_0369

/-- Four-contact rule at r₄ = 0.369, no hypotheses. -/
theorem Settle4.T4Rule_final : Settle4.T4Rule (369/1000) := Settle4.T4Rule_of_T4Cell _ _ Settle4.T4Cell_369

GLUE5
/-- **The n = 4 route by contact type, closed rules.** Borsuk's conjecture in ℝ⁴ is equivalent to the three open
obligations: three contacts with 3/10 ≤ r ≤ 1/3; four contacts (no three-contact representation) with
3/10 ≤ r < 0.369; five contacts (no three- or four-contact representation) with 3/10 ≤ r < R5. -/
theorem Settle4.borsuk4_iff_open_final :
    Settle4.Borsuk4 ↔ Settle4.Open3 ∧ Settle4.Open4 (369/1000) ∧ Settle4.Open5 (R5) :=
  Settle4.borsuk4_iff_open _ _ Settle4.T4Rule_final Settle4.P7Rule_final

#print axioms Settle4.T4Cell_369
#print axioms Settle4.T4Rule_final
#print axioms Settle4.P7Rule_final
#print axioms Settle4.borsuk4_iff_open_final
'''.replace('GLUE5', glue5).replace('R5', r5)
    head = ('\n'.join(imps) + '\n\n/-! # Borsuk(4) by contact type with Theorem T4 and the five-contact rule (agent lean6).\n'
            'Assembled by Borsuk/agents/lean6/assemble_final.py from:\n' + '\n'.join('* ' + s for s in shas) + ' -/\n')
    audit = (D / 'audit_block.txt').read_text()
    if MODE != 'cell':
        audit = audit.replace('P7Chk.cert_ok._native', 'P7Chk.certP_ok._native')
    OUT.write_text(head + '\n\n'.join(bodies) + tail + audit)
    print('wrote', OUT.relative_to(ROOT), len(OUT.read_text()), 'chars')


if __name__ == '__main__':
    main()

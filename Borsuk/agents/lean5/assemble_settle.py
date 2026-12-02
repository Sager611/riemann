"""Combine Settle4 (lean4's Borsuk4Obligations.lean) with the assembled P7Cell proof (lean4/p7lean/P7Cell_<tag>.lean)
and discharge O5: Settle4.P7Cell (r0) with no hypotheses, plugged into Settle4.borsuk4_route (agent lean5).
Usage: uv run --no-project python Borsuk/agents/lean5/assemble_settle.py [OBLIGATIONS P7CELL OUT R0]
Defaults: Borsuk/agents/lean4/Borsuk4Obligations.lean, Borsuk/agents/lean4/p7lean/P7Cell_1957.lean,
          Borsuk/agents/lean5/Borsuk4_P7.lean, 1957/5000.
Then: bash .scratch/lean4/leanrun.sh -- lake env lean OUT   (repo root)."""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
ARGS = sys.argv[1:]
OBL = ROOT / (ARGS[0] if len(ARGS) > 0 else 'Borsuk/agents/lean4/Borsuk4Obligations.lean')
P7 = ROOT / (ARGS[1] if len(ARGS) > 1 else 'Borsuk/agents/lean4/p7lean/P7Cell_1957.lean')
OUT = ROOT / (ARGS[2] if len(ARGS) > 2 else 'Borsuk/agents/lean5/Borsuk4_P7.lean')
R0 = ARGS[3] if len(ARGS) > 3 else '1957/5000'


def split(text: str) -> tuple[list[str], str]:
    imps = [ln for ln in text.splitlines() if ln.startswith('import ')]
    body = '\n'.join(ln for ln in text.splitlines() if not ln.startswith('import '))
    return imps, body


def main() -> None:
    oi, ob = split(OBL.read_text())
    pi, pb = split(P7.read_text())
    assert 'def P7Cell (r₀ : ℝ) : Prop' in ob and 'theorem borsuk4_route' in ob, 'not the Settle4 obligations file'
    assert 'theorem P7Cell_final : P7Red.P7Cell (' + R0 + ')' in pb, 'P7Cell_final missing'
    imps: list[str] = []
    for ln in oi + pi:
        if ln not in imps:
            imps.append(ln)
    tail = '''
/-! ## O5 discharged (agent lean5): Settle4.P7Cell (R0) with no hypotheses, plugged into Settle4.borsuk4_route.
P7Red.P7Cell and Settle4.P7Cell are the same Prop (identical text; the identification below is by definitional
unfolding). -/

/-- **O5** (r₀ = R0): every nearest-contact cell of an admissible 5-contact configuration has diameter < 1. -/
theorem Settle4.P7Cell_R0TAG : Settle4.P7Cell (R0) := P7Cell_final

/-- Borsuk(4) follows from the two open middle-band obligations alone. -/
theorem Settle4.borsuk4_of_mid : Settle4.Mid4 → Settle4.Mid5 (R0) → Settle4.Borsuk4 :=
  Settle4.borsuk4_route Settle4.P7Cell_R0TAG

/-- The remaining gap, exactly: Borsuk(4) ⟺ Mid4 ∧ Mid5 (R0). -/
theorem Settle4.borsuk4_iff_mid : Settle4.Borsuk4 ↔ Settle4.Mid4 ∧ Settle4.Mid5 (R0) :=
  ⟨fun h => ⟨(Settle4.mid_of_borsuk4 h).1, (Settle4.mid_of_borsuk4 h).2 _⟩,
    fun h => Settle4.borsuk4_of_mid h.1 h.2⟩

#print axioms Settle4.P7Cell_R0TAG
#print axioms Settle4.borsuk4_of_mid
#print axioms Settle4.borsuk4_iff_mid
'''.replace('R0TAG', R0.split('/')[0]).replace('R0', R0)
    head = ('\n'.join(imps) + '\n\n/-! # Borsuk(4) obligations + P7Cell (' + R0 + ') in one file.\n'
            'Assembled by Borsuk/agents/lean5/assemble_settle.py from ' + str(OBL.relative_to(ROOT)) + ' and '
            + str(P7.relative_to(ROOT)) + '. -/\n')
    audit = (pathlib.Path(__file__).resolve().parent / 'trust_audit.lean.txt').read_text()
    OUT.write_text(head + ob.rstrip('\n') + '\n\n' + pb.rstrip('\n') + '\n' + tail + audit)
    print('wrote', OUT.relative_to(ROOT), len(OUT.read_text().splitlines()), 'lines')


if __name__ == '__main__':
    main()




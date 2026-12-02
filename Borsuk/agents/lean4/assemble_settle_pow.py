"""End-to-end (agent lean4, Interface v2): Borsuk4Obligations.lean + obl/pow_route.txt + p7lean/P7Pow_<tag>.lean
+ glue: Settle4.P7Pow (r0) (beta) with no hypotheses, Settle4.borsuk4_iff_mid_pow : Borsuk4 <-> Mid4 and Mid5 (r0).
Usage: assemble_settle_pow.py POWFILE OUT R0 BETA   (paths relative to Borsuk/agents/lean4)"""
import pathlib
import sys
d = pathlib.Path(__file__).parent
POW, OUT, R0, BETA = d / sys.argv[1], d / sys.argv[2], sys.argv[3], sys.argv[4]


def split(text):
    imps = [ln for ln in text.splitlines() if ln.startswith('import ')]
    body = '\n'.join(ln for ln in text.splitlines() if not ln.startswith('import '))
    return imps, body


oi, ob = split((d / 'Borsuk4Obligations.lean').read_text())
pi, pb = split(POW.read_text())
r0n, r0d = R0.split('/')
bn, bd = BETA.split('/')
need = 'theorem P7Pow_final : P7Red.P7Pow (%s / %s) (%s / %s)' % (r0n, r0d, bn, bd)
assert need in pb, need
imps = []
for ln in oi + pi:
    if ln not in imps:
        imps.append(ln)
tail = '''
/-! ## O5' discharged: Settle4.P7Pow (R0) (BETA) with no hypotheses; Borsuk(4) from the middle band alone.
P7Red.P7Pow and Settle4.P7Pow are the same Prop (identical text; identified by definitional unfolding). -/

/-- **O5'** (r₀ = R0, β = BETA): every power cell of an admissible 5-contact configuration has diameter < 1. -/
theorem Settle4.P7Pow_R0TAG : Settle4.P7Pow (R0) (BETA) := _root_.P7Pow_final

/-- Borsuk(4) follows from the two open middle-band obligations alone. -/
theorem Settle4.borsuk4_of_mid_pow : Settle4.Mid4 → Settle4.Mid5 (R0) → Settle4.Borsuk4 :=
  fun h4 h5 => Settle4.borsuk4_of_P7Pow_mid (R0) (BETA) (by norm_num) Settle4.P7Pow_R0TAG h4 h5

/-- The remaining gap, exactly: Borsuk(4) ⟺ Mid4 ∧ Mid5 (R0). -/
theorem Settle4.borsuk4_iff_mid_pow : Settle4.Borsuk4 ↔ Settle4.Mid4 ∧ Settle4.Mid5 (R0) :=
  ⟨fun h => ⟨(Settle4.mid_of_borsuk4 h).1, (Settle4.mid_of_borsuk4 h).2 _⟩,
    fun h => Settle4.borsuk4_of_mid_pow h.1 h.2⟩

#print axioms Settle4.high_regime_pow
#print axioms Settle4.P7Pow_R0TAG
#print axioms Settle4.borsuk4_of_mid_pow
#print axioms Settle4.borsuk4_iff_mid_pow
'''.replace('R0TAG', R0.split('/')[0]).replace('R0', R0).replace('BETA', BETA)
head = '\n'.join(imps) + '\n\n/-! # Borsuk(4) obligations + power-cell route + P7Pow (%s, %s) in one file (assemble_settle_pow.py). -/\n' % (R0, BETA)
route = (d / 'obl' / 'pow_route.txt').read_text()
OUT.write_text(head + ob.rstrip('\n') + '\n' + route + '\n' + pb.rstrip('\n') + '\n' + tail)
print('wrote', OUT, len(OUT.read_text().splitlines()), 'lines')

"""Build Borsuk/agents/lean6/T4Red.lean = imports + namespace T4Red + t4_header.txt + t4red_body1.txt + t4red_body2.txt
(agent lean6). Usage: uv run --no-project python Borsuk/agents/lean6/build_t4red.py"""
import pathlib

D = pathlib.Path(__file__).resolve().parent
HEAD = '''import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination

/-! # T4Red: Theorem T4 (agent crux, T4_note.md) reduced to a direction certificate (agent lean6)

T4Cell r₀ C (deep cap + four contact cylinders of a 4-contact configuration have diameter < 1) follows from
DirGood4 for every direction (d, d_z) ≠ 0 and both cells, with the 7 vertex Gram matrices of the defect simplex
conv{0, D e_k} (Lemma S4: total defect ≤ D when 3 - 8r₀ ≤ D(4r₀ - 1)), the vertex circumradius bounds r_v
(no E⁻¹: crux's θ₀²F/(4Θ) equals θ₀² r/Θ), Lemma D4 (weak duality, coordinate free) and Cauchy–Schwarz.
Plan and certificate semantics: T4_LEAN_PLAN.md. -/

open scoped InnerProductSpace

namespace T4Red

'''
TAIL = '''
end T4Red

#print axioms T4Red.T4Cell_of_dirGood
#print axioms T4Red.dirGood4_of_cover
#print axioms T4Red.T4Cell_of_cover
'''


def main() -> None:
    parts = [(D / n).read_text() for n in ('t4_header.txt', 't4red_body1.txt', 't4red_body2.txt')]
    out = HEAD + '\n'.join(p.rstrip('\n') + '\n' for p in parts) + TAIL
    (D / 'T4Red.lean').write_text(out)
    print('wrote T4Red.lean', len(out.splitlines()), 'lines')


if __name__ == '__main__':
    main()

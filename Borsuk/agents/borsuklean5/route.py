"""Refresh only deprecated proof APIs in a private copy of Route6."""
from pathlib import Path
import sys

here = Path(__file__).parent
text = (here.parent / 'lean6/Route6.lean').read_text()
text = text.replace('push_neg', 'push Not').replace('Set.mem_setOf_eq','Set.mem_ofPred_eq')
text = text.replace('isCompact_stdSimplex ℝ (Fin k)', 'compactSimplex k')
text = text.replace('stdSimplex ℝ (Fin k)', 'simplexSet k')
pos = text.index('/-- The convex hull of a compact set in ℝ⁴')
out = Path(sys.argv[1]) if len(sys.argv)>1 else here / 'compat'
out.mkdir(exist_ok=True)
(out / 'Route6.lean').write_text(text[:pos] + """
private def simplexSet (k : ℕ) :=
  {f : Fin k → ℝ | (∀ i, 0 ≤ f i) ∧ ∑ i, f i = 1}

private theorem compactSimplex (k : ℕ) : IsCompact (simplexSet k) := by
  apply (isCompact_Icc (a := (0 : Fin k → ℝ)) (b := 1)).of_isClosed_subset
  · simp only [simplexSet,Set.ofPred_and,Set.ofPred_forall]
    exact (isClosed_iInter fun _ => isClosed_le continuous_const (continuous_apply _)).inter
      (isClosed_eq (by fun_prop) continuous_const)
  intro x hx
  exact ⟨hx.1,fun i => (Finset.single_le_sum (f := x) (fun i _ => hx.1 i)
    (Finset.mem_univ _)).trans hx.2.le⟩

""" + text[pos:])

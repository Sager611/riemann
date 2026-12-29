import Shape
import Mathlib.Data.Fin.Tuple.Sort

noncomputable section
namespace Small
open scoped RealInnerProductSpace
open Equiv

def perm (σ : Perm J) (p : J → ℝ) := p ∘ σ
def reorder (p : J → ℝ) := Tuple.sort (fun i => -p i)

lemma descending (p : J → ℝ) : Antitone (perm (reorder p) p) := by
  intro i j h
  have he := Tuple.monotone_sort (fun k => -p k) h
  simpa [perm,reorder,Function.comp_def] using he

variable {p q : J → ℝ} {v : Gen}

lemma Regular.perm (h : Regular v) (σ : Perm J) : Regular (v ∘ σ) := by
  intro i j; simp only [Function.comp_apply];rw [h];simp

lemma weights.perm (h : weights p) (σ : Perm J) : weights (Small.perm σ p) :=
  ⟨fun i => h.1 (σ i), (Equiv.sum_comp σ p).trans h.2⟩

lemma eq_perm (σ : Perm J) (p : J → ℝ) (v : Gen) :
    combine (v ∘ σ) (perm σ p) = combine v p :=
  Equiv.sum_comp σ (fun i => p i • v i)

lemma largeAngle.perm (h : largeAngle v p q) (σ : Perm J) :
    largeAngle (v ∘ σ) (Small.perm σ p) (Small.perm σ q) := by
  unfold largeAngle;rw [eq_perm,eq_perm];exact h

lemma largeAngle.flip (h : largeAngle v p q) : largeAngle v q p := by
  unfold largeAngle at *
  rw [real_inner_comm];linarith only [h]

def Framed (v : Gen) (x : E) (p : J → ℝ) :=
  weights p ∧ prominent p ∧ Legal (fromWeight p) ∧ ∃ t : ℝ, 0 < t ∧ x = t • combine v p

lemma sorted_shape (h : Regular v) (hp : weights p) (hq : weights q)
    (hl : largeAngle v p q) :
    prominent (perm (reorder p) p) ∧ Legal (fromWeight (perm (reorder p) p)) := by
  have hg := sorted_prominent (h.perm _) (hp.perm _) (hq.perm _)
    (hl.perm _) (descending p)
  exact ⟨hg,shape_ok (h.perm _) (hp.perm _) (hq.perm _) (hl.perm _) hg⟩

lemma disjoint (h : Regular v) (hp : weights p) (hq : weights q)
    (hl : largeAngle v p q) {i j : J} (hi : i.val < 2) (hj : j.val < 2) :
    reorder p i ≠ reorder q j := by
  obtain ⟨pp,lp⟩ := sorted_shape h hp hq hl
  obtain ⟨qp,lq⟩ := sorted_shape h hq hp hl.flip
  have hp' := big (h.perm (reorder p)) (hp.perm (reorder p)) lp
  have hq' := big (h.perm (reorder q)) (hq.perm (reorder q)) lq
  rw [eq_perm] at hp' hq'
  have hu : 1/2 ≤ ‖combine v p‖ := by nlinarith [norm_nonneg (combine v p)]
  have hv : 1/2 ≤ ‖combine v q‖ := by nlinarith [norm_nonneg (combine v q)]
  have aux {a : J → ℝ} (ha : weights a) (hh : Legal (fromWeight a))
      (hb : prominent a) (i : J) (h : i.val < 2) : 3/10 ≤ a i := by
    obtain ⟨e,g⟩ := leading ha hh hb
    fin_cases i <;> first | exact e | exact g | simp at h
  have he : 3/10 ≤ p (reorder p i) := aux (hp.perm _) lp pp _ hi
  have hf : 3/10 ≤ q (reorder q j) := aux (hq.perm _) lq qp _ hj
  intro eq
  rw [← eq] at hf
  have hg := Finset.single_le_sum (f := fun i => p i*q i)
    (fun i _ => mul_nonneg (hp.1 _) (hq.1 _)) (Finset.mem_univ (reorder p i))
  have hk := h.pair p q
  rw [hp.2,hq.2] at hk
  unfold largeAngle at hl
  linarith only [hk,hl,hg,mul_le_mul hu hv (by norm_num) (norm_nonneg _),
    mul_le_mul he hf (by norm_num) (hp.1 _)]

def back : Perm J := Equiv.swap 0 2 * Equiv.swap 1 3
def top (p : J → ℝ) := perm (reorder p) p

def Grouped (p : J → ℝ) (σ : Perm J) :=
  (σ 0 = reorder p 0 ∧ σ 1 = reorder p 1) ∨ (σ 0 = reorder p 1 ∧ σ 1 = reorder p 0)

lemma same {a b : J → ℝ} (ha : weights a) (hb : weights b)
    (p : prominent a) (h : sum4 b = 1) 
    (hg : b 0+b 1 = a 0+a 1) (hg' : b 0^2+b 1^2 = a 0^2+a 1^2)
    (hl : 10*(a 2+a 3) ≤ 1) : prominent b := by
  obtain ⟨a₀,a₁,a₂,a₃,u,v,w,z⟩ := p
  have e := ha.2
  simp [sum4,Fin.sum_univ_four] at e h
  have ht : (b 0-a 0)*(b 0-a 1)=0 := by
    linarith only [hg',congrArg (fun x : ℝ => x^2) hg,
      congrArg (fun x : ℝ => x*b 0) hg]
  have h₀ := hb.1 0
  have h₁ := hb.1 1
  have h₂ := hb.1 2
  have h₃ := hb.1 3
  rcases mul_eq_zero.mp ht with hh|hh <;> exact
    ⟨h₀,h₁,h₂,h₃,by linarith,by linarith,by linarith,by linarith⟩

end Small

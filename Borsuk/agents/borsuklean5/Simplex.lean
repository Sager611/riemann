import SmallLeaves
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Module

noncomputable section
namespace Small
open scoped RealInnerProductSpace
open Set
abbrev E := EuclideanSpace ℝ (Fin 4)
abbrev F := Fin 5
abbrev A := F → E
def simplex (a : A) := ∀ i j, ⟪a i,a j⟫ = if i=j then 1 else -1/4

def ray (i : J) : E := EuclideanSpace.single i (1:ℝ)
def all : E := WithLp.toLp 2 fun _ => 1
def frame : A := Fin.snoc (fun i => (Real.sqrt 5/2) • ray i + ((1-Real.sqrt 5)/8) • all)
  ((-1/2:ℝ) • all)

lemma all_all : ⟪all,all⟫ = 4 := by rw [PiLp.inner_apply]; norm_num [all,Fin.sum_univ_four]
lemma ray_all (i : J) : ⟪ray i,all⟫ = 1 := by simp [ray,all,EuclideanSpace.inner_single_left]

lemma simplex_frame : simplex frame := by
  intro i j
  have he := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5)
  induction i using Fin.lastCases <;> induction j using Fin.lastCases
  · simp only [frame,Fin.snoc_last,real_inner_smul_left,real_inner_smul_right,all_all]
    norm_num
  · simp only [frame,Fin.snoc_last,Fin.snoc_castSucc,real_inner_smul_left,real_inner_smul_right,
      inner_add_right,real_inner_comm (ray _) all,ray_all,all_all]
    rw [ite_eq_right (Fin.castSucc_ne_last _).symm];ring
  · simp only [frame,Fin.snoc_last,Fin.snoc_castSucc,real_inner_smul_left,real_inner_smul_right,
      inner_add_left,ray_all,all_all,Fin.castSucc_ne_last,↓reduceIte]
    ring
  rename_i i j
  have hh : ⟪ray i,ray j⟫ = if i=j then (1:ℝ) else 0 := by
    simp [ray,EuclideanSpace.inner_single_left,PiLp.single_apply]
  simp only [frame,Fin.snoc_castSucc,Fin.castSucc_inj,inner_add_left,inner_add_right,
    real_inner_smul_left,real_inner_smul_right,hh,real_inner_comm (ray j) all,ray_all,all_all]
  split <;> linarith

def cone (a : A) (j : F) := {x : E | ∀ i, ⟪a j,x⟫ ≤ ⟪a i,x⟫}

lemma cone_closed (a : A) (j : F) : IsClosed (cone a j) := by
  simp only [cone,ofPred_forall]
  exact isClosed_iInter fun _ => isClosed_le (by fun_prop) (by fun_prop)

lemma cone_union (a : A) : ⋃ j,cone a j = univ := by
  apply eq_univ_of_forall
  intro x
  obtain ⟨i,hi⟩ := Finite.exists_min (fun i => ⟪a i,x⟫)
  exact mem_iUnion.mpr ⟨i,hi⟩

abbrev Gen := J → E
def Regular (v : Gen) := ∀ i j, ⟪v i,v j⟫ = if i=j then 1 else -1/4
def sum4 (p : J → ℝ) := ∑ i,p i
def combine (v : Gen) (p : J → ℝ) := ∑ i,p i • v i
def weights (p : J → ℝ) := (∀ i,0 ≤ p i) ∧ sum4 p = 1

variable {v : Gen} {a : A} {p q : J → ℝ}

lemma Regular.dot (h : Regular v) (p : J → ℝ) (i : J) :
    ⟪v i,combine v p⟫ = (5*p i-sum4 p)/4 := by
  have he (j : J) : ⟪v i,p j • v j⟫ = (if i=j then 5*p j/4 else 0) - p j/4 := by
    rw [real_inner_smul_right,h]
    split <;> ring
  simp only [combine,inner_sum,he,Finset.sum_sub_distrib,Finset.sum_ite_eq,Finset.mem_univ,
    ↓reduceIte,← Finset.sum_div,sum4];ring

lemma Regular.pair (h : Regular v) (p q : J → ℝ) :
    4*⟪combine v p,combine v q⟫ = 5*(∑ i,p i*q i)-sum4 p*sum4 q := by
  conv_lhs => rhs;lhs;unfold combine
  rw [sum_inner]
  simp only [real_inner_smul_left,h.dot,sum4,Fin.sum_univ_four]
  ring

lemma Regular.inject (h : Regular v) {p : J → ℝ} (he : combine v p = 0) : p = 0 := by
  have hu (i : J) : 5*p i = sum4 p := by
    have hh := h.dot p i
    rw [he,inner_zero_right] at hh
    linarith
  have hh := Finset.sum_congr (s₁ := Finset.univ) rfl fun i _ => hu i
  rw [← Finset.mul_sum,Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul] at hh
  change 5*sum4 p = (4:ℕ)*sum4 p at hh
  push_cast at hh
  ext i;change p i = 0;linarith [hu i]

lemma Regular.span (h : Regular v) (x : E) : ∃ p, combine v p = x := by
  let L : (J → ℝ) →ₗ[ℝ] E :=
    ⟨⟨combine v,by intro x y; simp [combine,add_smul,Finset.sum_add_distrib]⟩,
      by intro a y;simp [combine,Finset.smul_sum,mul_smul]⟩
  have hinj : Function.Injective L := by
    rw [injective_iff_map_eq_zero]
    exact fun p hp => h.inject hp
  exact (LinearMap.injective_iff_surjective_of_finrank_eq_finrank
    (by simp [E,J]) |>.mp hinj) x

lemma generators (h : simplex a) (j : F) :
    Regular (a ∘ j.succAbove) := by
  intro i k
  simp only [Function.comp_apply]
  rw [h];simp

lemma decomposition {j : F} (h : simplex a) {x : E} (hx : x ∈ cone a j) (hn : x ≠ 0) :
    ∃ p, weights p ∧ ∃ t : ℝ, 0 < t ∧ x = t • combine (a ∘ j.succAbove) p := by
  have hg := generators h j
  obtain ⟨p,hp⟩ := hg.span x
  subst x
  have he : ⟪a j,combine (a ∘ j.succAbove) p⟫ = -sum4 p/4 := by
    have hl (i : J) : ⟪a j,(a ∘ j.succAbove) i⟫ = -1/4 := by
      exact (h _ _).trans (ite_eq_right (Fin.succAbove_ne j i).symm)
    simp only [combine,inner_sum,real_inner_smul_right,hl,← Finset.sum_mul,sum4]
    ring
  have hh (i : J) : 0 ≤ p i := by
    have hg' := hg.dot p i
    have hy := hx (j.succAbove i)
    change ⟪a j,_⟫ ≤ ⟪(a ∘ j.succAbove) i,_⟫ at hy
    linarith
  have hu : 0 < sum4 p := by
    obtain ⟨i,hi⟩ : ∃ i, 0 < p i := by
      by_contra! hh'
      have h₀ : p = 0 := funext fun i => le_antisymm (hh' i) (hh i)
      simp [h₀,combine] at hn
    exact Finset.sum_pos' (fun i _ => hh i) ⟨i,Finset.mem_univ _,hi⟩
  refine ⟨fun i => p i/sum4 p,⟨fun i => div_nonneg (hh i) hu.le,?_⟩,sum4 p,hu,?_⟩
  · unfold sum4;rw [← Finset.sum_div];exact div_self hu.ne'
  rw [combine,combine,Finset.smul_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [smul_smul,mul_div_cancel₀ _ hu.ne']

end Small

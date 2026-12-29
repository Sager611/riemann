import LocalMap
import Analytic
import Route6

noncomputable section
namespace Five
open Moment Set Metric
open scoped RealInnerProductSpace

def Weighted (p : J → W) (m : J → ℝ) :=
  (∀ i, 0 < m i) ∧ (∑ i, m i = 1) ∧ ∑ i, m i • p i = 0

def Unit (X : Set W) := ∀ x ∈ X, ∀ y ∈ X, dist x y ≤ 1

variable {p : J → W} {m : J → ℝ} {e : W} {X : Set W} {S : ℝ}

lemma Weighted.height (h : Weighted p m) (hs : ∀ i, ‖p i‖^2 = S)
    {x : W} (hx : rule p x) : ‖x‖^2 ≤ 1-S := by
  have he (i : J) : m i*(‖x‖^2+S) - 2*⟪x,m i • p i⟫ ≤ m i := by
    have hh := pow_le_pow_left₀ (norm_nonneg _) (hx i) 2
    rw [norm_sub_sq_real,hs] at hh
    rw [real_inner_smul_right]
    linarith only [mul_le_mul_of_nonneg_left hh (h.1 i).le]
  have hg := Finset.sum_le_sum (s := Finset.univ) fun i _ => he i
  rw [Finset.sum_sub_distrib,← Finset.sum_mul,← Finset.mul_sum,← inner_sum,h.2.2,
    inner_zero_right,h.2.1] at hg
  linarith

lemma Weighted.variance (h : Weighted p m) (hr : Ring4 p S e) :
    dev m (1/4) + cost m (deficit p) = 2*(3/8-S) := by
  let x : W := WithLp.toLp 2 m
  have hc : cols p x = 0 := h.2.2
  have hv := hr.bilinear x x
  have hu : sum x = 1 := h.2.1
  have he : ‖x‖^2 = sqsum m := EuclideanSpace.real_norm_sq_eq x
  rw [hc,inner_zero_left,real_inner_self_eq_norm_sq,he,pairing,hu] at hv
  change 2*0 = sqsum m + cost m (deficit p) - _ at hv
  rw [dev_eq,h.2.1];linarith

lemma Weighted.sign (h : Weighted p m) (hs : ∀ i, ‖p i‖^2 = S)
    (hx : Unit X) :
    ∃ e, Ring4 p S e ∧ ∀ x ∈ X, -(1/2) ≤ ⟪e,x⟫ := by
  obtain ⟨v,hv,he⟩ := Settle4.exists_unit_normal p m (h.1 0).ne' h.2.2
  by_cases hh : ∀ x ∈ X, -(1/2) ≤ ⟪v,x⟫
  · exact ⟨v,⟨hs,hv,fun i => (real_inner_comm _ _).trans (he i)⟩,hh⟩
  push Not at hh
  obtain ⟨y,hy,hy'⟩ := hh
  refine ⟨-v,⟨hs,by rw [norm_neg,hv],fun i => by rw [inner_neg_left,real_inner_comm,he,neg_zero]⟩,?_⟩
  intro x hx'
  have hu := real_inner_le_norm v (x-y)
  rw [inner_sub_right,hv,← dist_eq_norm] at hu
  rw [inner_neg_left];linarith [hx x hx' y hy]

lemma Weighted.total (h : Weighted p m) (hr : Ring4 p S e) (hp : Deficit (deficit p))
    (hk : 36384/100000 ≤ S) : totalD (deficit p) ≤ r (budget c0) := by
  have he := h.variance hr
  have hu := hp.coarse (a := 1/4) (fun i => (h.1 i).le) (by linarith [h.2.1]) (by linarith)
  have heq : r (budget c0) = 16*(3/8-36384/100000)/(1-8*(3/8-36384/100000)) := by
    norm_num [r,budget,gap,minS,show c0.lo = 0 from rfl]
  rw [heq]
  exact hp.budget h.2.1 hu.le (by linarith) (by norm_num)

theorem anchored (hx : Unit X) (hw : Weighted p m) (hp : ∀ i j, ‖p i-p j‖ ≤ 1)
    (hs : ∀ i, ‖p i‖^2 = S) (hk : 36384/100000 ≤ S) (hf : ∀ x ∈ X, rule p x) :
    Context.covered X := by
  obtain ⟨e,hr,ht⟩ := hw.sign hs hx
  have hD := deficit_ok hp
  have hu := hw.total hr hD hk
  obtain ⟨ha,hb⟩ := documented (c0,bill0) (List.mem_cons_self ..)
  have hc : Context p e S c0 bill0 :=
    ⟨hr,hD,fun i => (hD.row_le i).trans hu,hu,by
      simpa [r,minS,show c0.lo = 0 from rfl] using hk,(Bool.and_eq_true_iff.mp ha).1,hb⟩
  apply hc.cover (List.mem_cons_self ..) hf
  · exact fun x hx' => by linarith [hw.height hs (hf x hx')]
  · exact fun x hx' => by rw [show c0.floor = -5 from rfl];push_cast;linarith [ht x hx']
  intro s x hx' i hi f he
  have hf' : i < c0.forms.length := (List.getElem?_eq_some_iff.mp he).choose
  rw [show c0.forms.length = 3 from rfl] at hf'
  omega

end Five

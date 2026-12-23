import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Module
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace Borsuk.HighPolar

open Set Metric

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

def ClippedPolar (P : Set E) (h : ℝ) : Set E :=
  {x | ‖x‖ ≤ h ∧ ∀ p ∈ P, dist x p ≤ 1}

def CoverAt (H : Set E) (A : J → Set E) (T : ℝ) : Prop :=
  (∀ x ∈ H, ∃ j, x ∈ A j) ∧ ∀ j x, x ∈ A j → ∀ y ∈ A j, dist x y ≤ T

def Chart (P : Set E) (c : E → J) (h T ε : ℝ) : Prop :=
  (∀ p ∈ P, ∀ q ∈ P, c p = c q → dist p q ≤ T - 2 * ε) ∧
    ∀ x ∈ ClippedPolar P h, ∃ j, ∀ p ∈ P, c p = j → dist x p ≤ T - ε

theorem radialDistLE {x y : E} {a : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1) :
    dist x (a • y) ≤ a * dist x y + (1 - a) * ‖x‖ := by
  have he : x - a • y = a • (x - y) + (1 - a) • x := by module
  rw [dist_eq_norm x (a • y), he, dist_eq_norm x y]
  calc
    ‖a • (x - y) + (1 - a) • x‖ ≤ ‖a • (x - y)‖ + ‖(1 - a) • x‖ := norm_add_le _ _
    _ = _ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg ha,
        Real.norm_of_nonneg (sub_nonneg.mpr ha')]

theorem outerPolar_bound {H Γ P : Set E} {h ε : ℝ} {x : E}
    (hh : 2 * h ≤ 1) (hε : 0 ≤ ε)
    (hrad : ∀ y ∈ H, ∃ z ∈ Γ, ∃ a : ℝ, 0 ≤ a ∧ a ≤ 1 ∧ y = a • z)
    (hnet : ∀ z ∈ Γ, h ≤ ‖z‖ → ∃ p ∈ P, dist z p ≤ ε)
    (hx : x ∈ ClippedPolar P h) :
    ∀ y ∈ H, dist x y ≤ 1 + ε := by
  intro y hy
  obtain ⟨z,hz,a,ha,ha',rfl⟩ := hrad y hy
  have hx' : ‖x‖ ≤ h := hx.1
  have hb : dist x z ≤ 1 + ε := by
    by_cases hz' : h ≤ ‖z‖
    · obtain ⟨p,hp,hd⟩ := hnet z hz hz'
      have hp' := hx.2 p hp
      calc
        dist x z ≤ dist x p + dist z p := dist_triangle_right x z p
        _ ≤ 1 + ε := add_le_add hp' hd
    · calc
        dist x z ≤ ‖x‖ + ‖z‖ := by simpa [dist_eq_norm] using norm_sub_le x z
        _ ≤ 1 + ε := by linarith
  have hb' : ‖x‖ ≤ 1 + ε := by linarith
  calc
    dist x (a • z) ≤ a * dist x z + (1 - a) * ‖x‖ := radialDistLE ha ha'
    _ ≤ a * (1 + ε) + (1 - a) * (1 + ε) :=
      add_le_add (mul_le_mul_of_nonneg_left hb ha)
        (mul_le_mul_of_nonneg_left hb' (sub_nonneg.mpr ha'))
    _ = 1 + ε := by ring

theorem contract_outerPolar {H : Set E} {x : E} {h R ε : ℝ}
    (hR : R < 1) (hε : 0 ≤ ε) (hx : ‖x‖ ≤ h)
    (hnorm : ∀ y ∈ H, ‖y‖ ≤ R) (houter : ∀ y ∈ H, dist x y ≤ 1 + ε) :
    let a := (1-R)/(1-R+ε)
    a • x ∈ ClippedPolar H h ∧ dist x (a • x) ≤ h * ε / (1-R+ε) := by
  let a := (1-R)/(1-R+ε)
  change a • x ∈ ClippedPolar H h ∧ dist x (a • x) ≤ h * ε / (1-R+ε)
  have hden : 0 < 1-R+ε := by linarith
  have ha : 0 ≤ a := div_nonneg (by linarith) hden.le
  have ha' : a ≤ 1 := (div_le_iff₀ hden).2 (by linarith)
  have haeq : a * (1-R+ε) = 1-R := (div_mul_cancel₀ _ hden.ne')
  constructor
  · constructor
    · calc
        ‖a • x‖ = a * ‖x‖ := by rw [norm_smul, Real.norm_of_nonneg ha]
        _ ≤ 1 * ‖x‖ := mul_le_mul_of_nonneg_right ha' (norm_nonneg _)
        _ ≤ h := by simpa using hx
    · intro y hy
      have hy' : dist y x ≤ 1 + ε := by simpa [dist_comm] using houter y hy
      calc
        dist (a • x) y = dist y (a • x) := dist_comm _ _
        _ ≤ a * dist y x + (1 - a) * ‖y‖ := radialDistLE ha ha'
        _ ≤ a * (1 + ε) + (1 - a) * R :=
          add_le_add (mul_le_mul_of_nonneg_left hy' ha)
            (mul_le_mul_of_nonneg_left (hnorm y hy) (sub_nonneg.mpr ha'))
        _ = 1 := by linarith only [haeq]
  · have ex : x - a • x = (1-a) • x := by module
    have he : (1-a)*h = h*ε/(1-R+ε) := by
      apply (eq_div_iff hden.ne').2
      calc
        (1-a)*h*(1-R+ε) = h*((1-R+ε)-a*(1-R+ε)) := by ring
        _ = h * ε := by rw [haeq]; ring
    calc
      dist x (a • x) = (1-a)*‖x‖ := by
        rw [dist_eq_norm, ex, norm_smul, Real.norm_of_nonneg (sub_nonneg.mpr ha')]
      _ ≤ (1-a)*h := mul_le_mul_of_nonneg_left hx (sub_nonneg.mpr ha')
      _ = _ := he

theorem closedProduct {X : Type*} [MetricSpace X] {p q x y : X} {ε T : ℝ}
    (hx : dist x p ≤ ε) (hy : dist y q ≤ ε) (h : dist p q ≤ T - 2 * ε) :
    dist x y ≤ T := by
  have h₁ := dist_triangle x p y
  have h₂ := dist_triangle_right p y q
  linarith

theorem assemble {H Γ P : Set E} {c : E → J} {h R T ε : ℝ}
    (hR : R ≤ T) (hh : 2*h ≤ T)
    (hradius : ∀ z ∈ Γ, ‖z‖ ≤ R)
    (hrad : ∀ y ∈ H, ∃ z ∈ Γ, ∃ a : ℝ, 0 ≤ a ∧ a ≤ 1 ∧ y = a • z)
    (hnet : ∀ z ∈ Γ, h ≤ ‖z‖ → ∃ p ∈ P, dist z p ≤ ε)
    (hlow : ∀ z ∈ Γ, ‖z‖ ≤ h → z ∈ ClippedPolar P h)
    (hc : Chart P c h T ε) :
    ∃ B : J → Set E, CoverAt H B T := by
  let A (j : J) : Set E := {z | z ∈ Γ ∧
    ((∃ p ∈ P, c p = j ∧ dist z p ≤ ε) ∨
      (‖z‖ ≤ h ∧ ∀ p ∈ P, c p = j → dist z p ≤ T - ε))}
  have hcover : ∀ z ∈ Γ, ∃ j, z ∈ A j := by
    intro z hz
    by_cases hg : h ≤ ‖z‖
    · obtain ⟨p,hp,hd⟩ := hnet z hz hg
      exact ⟨c p,hz,Or.inl ⟨p,hp,rfl,hd⟩⟩
    · have hl : ‖z‖ ≤ h := le_of_lt (lt_of_not_ge hg)
      obtain ⟨j,hj⟩ := hc.2 z (hlow z hz hl)
      exact ⟨j,hz,Or.inr ⟨hl,hj⟩⟩
  have hpair : ∀ j x, x ∈ A j → ∀ y ∈ A j, dist x y ≤ T := by
    intro j x hx y hy
    rcases hx.2 with ⟨p,hp,hpj,hxp⟩ | ⟨hxl,hxp⟩
    · rcases hy.2 with ⟨q,hq,hqj,hyq⟩ | ⟨_,hyp⟩
      · exact closedProduct hxp hyq (hc.1 p hp q hq (hpj.trans hqj.symm))
      · have ht := dist_triangle_right x y p
        have hs := hyp p hp hpj
        linarith
    · rcases hy.2 with ⟨p,hp,hpj,hyp⟩ | ⟨hyl,_⟩
      · have ht := dist_triangle_right x y p
        have hs := hxp p hp hpj
        linarith
      · calc
          dist x y ≤ ‖x‖ + ‖y‖ := by simpa [dist_eq_norm] using norm_sub_le x y
          _ ≤ T := by linarith
  let B (j : J) : Set E := {x | ∃ z ∈ A j, ∃ a : ℝ, 0 ≤ a ∧ a ≤ 1 ∧ x = a • z}
  refine ⟨B, ?_, ?_⟩
  · intro x hx
    obtain ⟨z,hz,a,ha,ha',he⟩ := hrad x hx
    obtain ⟨j,hj⟩ := hcover z hz
    exact ⟨j,z,hj,a,ha,ha',he⟩
  · intro j x hx y hy
    obtain ⟨z,hz,a,ha,ha',rfl⟩ := hx
    obtain ⟨w,hw,b,hb,hb',rfl⟩ := hy
    have hs : ∀ {p q : E} {s : ℝ}, dist p q ≤ T → ‖p‖ ≤ T →
        0 ≤ s → s ≤ 1 → dist p (s • q) ≤ T := by
      intro p q s hd hp h₁ h₂
      calc
        dist p (s • q) ≤ s * dist p q + (1-s) * ‖p‖ := radialDistLE h₁ h₂
        _ ≤ s*T + (1-s)*T := add_le_add (mul_le_mul_of_nonneg_left hd h₁)
          (mul_le_mul_of_nonneg_left hp (sub_nonneg.mpr h₂))
        _ = T := by ring
    have hzw := hs (hpair j z hz w hw) ((hradius z hz.1).trans hR) hb hb'
    have hw' : ‖b • w‖ ≤ T := calc
      ‖b • w‖ = b*‖w‖ := by rw [norm_smul, Real.norm_of_nonneg hb]
      _ ≤ 1*‖w‖ := mul_le_mul_of_nonneg_right hb' (norm_nonneg _)
      _ ≤ T := by simpa using (hradius w hw.1).trans hR
    rw [dist_comm (a • z) (b • w)]
    exact hs (by simpa [dist_comm] using hzw) hw' ha ha'

theorem chart_from_cover {H Γ P : Set E} {A : J → Set E} {h R T U ε : ℝ}
    (hH : H = closedBall (0 : E) R ∩ {x | ∀ y ∈ H, dist x y ≤ 1})
    (hR : R < 1) (hhR : h ≤ R) (hh : 2*h ≤ 1) (hε : 0 ≤ ε)
    (hrad : ∀ y ∈ H, ∃ z ∈ Γ, ∃ a : ℝ, 0 ≤ a ∧ a ≤ 1 ∧ y = a • z)
    (hnet : ∀ z ∈ Γ, h ≤ ‖z‖ → ∃ p ∈ P, dist z p ≤ ε)
    (hp : P ⊆ H) (hA : CoverAt H A U)
    (hsep : U + 2*ε ≤ T) (hmix : U + h*ε/(1-R+ε) + ε ≤ T)
    [Nonempty J] :
    ∃ c : E → J, Chart P c h T ε := by
  classical
  have hj : ∀ p : E, ∃ j, p ∈ P → p ∈ A j := by
    intro p
    by_cases hp' : p ∈ P
    · obtain ⟨j,hj⟩ := hA.1 p (hp hp')
      exact ⟨j,fun _ => hj⟩
    · exact ⟨Classical.arbitrary J, fun hs => False.elim (hp' hs)⟩
  choose c hc using hj
  refine ⟨c, ?_, ?_⟩
  · intro p hp' q hq htag
    have hq' : q ∈ A (c p) := htag.symm ▸ hc q hq 
    have hd := hA.2 (c p) p (hc p hp') q hq'
    linarith
  · intro x hx
    have hnorm : ∀ y ∈ H, ‖y‖ ≤ R := by
      intro y hy
      have hy' := hH ▸ hy
      exact (mem_closedBall_zero_iff.mp hy'.1)
    have hout := outerPolar_bound hh hε hrad hnet hx
    obtain ⟨hz,he⟩ := contract_outerPolar hR hε hx.1 hnorm hout
    let z := ((1-R)/(1-R+ε)) • x
    have hzH : z ∈ H := by
      rw [hH]
      exact ⟨mem_closedBall_zero_iff.mpr (hz.1.trans hhR), hz.2⟩
    obtain ⟨j,hj⟩ := hA.1 z hzH
    refine ⟨j, fun p hp' hpj => ?_⟩
    have hd := hA.2 j z hj p (hpj ▸ hc p hp')
    have ht := dist_triangle x z p
    linarith

theorem cutoff_constants :
    (4/9 : ℝ) * 2 < 919/1000 ∧
    (4/9 : ℝ)^2 + 1/3 + 2*(4/9)*(7/20) < (919/1000)^2 ∧
    4*((1/3 : ℝ) - (7/20)^2) < (919/1000)^2 ∧
    (23/25 : ℝ)^2 < 31/36 ∧ (23/25 : ℝ)^2 < 95/108 := by norm_num

#print axioms radialDistLE
#print axioms outerPolar_bound
#print axioms contract_outerPolar
#print axioms closedProduct
#print axioms assemble
#print axioms chart_from_cover
#print axioms cutoff_constants

end Borsuk.HighPolar

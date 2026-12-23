import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace Borsuk.Overlap

theorem window_slack :
    (1 : ℝ) / 50 - 81 / 4096 = 23 / 102400 ∧ (23 : ℝ) / 102400 > 0 := by
  norm_num

theorem contact_dot_bound (ρ gap distSq dot : ℝ)
    (hρ : ρ ≤ 1 / 1000000) (hg : 1 / 6 - 62 * ρ ≤ gap)
    (hd : (1 - 7 * ρ)^2 ≤ distSq) (he : distSq = 1 - gap - 2 * dot) :
    dot < -(1 / 13) := by
  nlinarith only [hρ, hg, hd, he, sq_nonneg ρ]

theorem double_cone_dot (x₁ x₂ x₃ y₁ y₂ y₃ h : ℝ) (hh : 0 ≤ h)
    (hx₂ : |x₁| ≤ x₂ + h) (hx₃ : |x₁| ≤ x₃ + h)
    (hy₂ : |y₁| ≤ y₂ + h) (hy₃ : |y₁| ≤ y₃ + h)
    (kx₂ : x₂ ≤ 5 / 8) (kx₃ : x₃ ≤ 5 / 8)
    (ky₂ : y₂ ≤ 5 / 8) (ky₃ : y₃ ≤ 5 / 8) :
    -(5 / 2) * h - 2 * h^2 ≤ x₁ * y₁ + x₂ * y₂ + x₃ * y₃ := by
  have h₁ : -(|x₁| * |y₁|) ≤ x₁ * y₁ := by
    simpa [abs_mul] using neg_abs_le (x₁ * y₁)
  have h₂ := mul_le_mul hx₂ hy₂ (abs_nonneg y₁) ((abs_nonneg x₁).trans hx₂)
  have h₃ := mul_le_mul hx₃ hy₃ (abs_nonneg y₁) ((abs_nonneg x₁).trans hx₃)
  have hpos := mul_nonneg (abs_nonneg x₁) (abs_nonneg y₁)
  have hsum : h * (x₂ + x₃ + y₂ + y₃) ≤ h * (5 / 2) :=
    mul_le_mul_of_nonneg_left (by linarith only [kx₂, kx₃, ky₂, ky₃]) hh
  nlinarith only [h₁, h₂, h₃, hpos, hsum]

theorem opposite_gate (dot h : ℝ) (h₀ : 0 ≤ h) (h₁ : h ≤ 1 / 50)
    (hd : -(5 / 2) * h - 2 * h^2 ≤ dot) : -(1 / 13) < dot := by
  have hs := mul_le_mul_of_nonneg_left h₁ h₀
  nlinarith only [hs, h₁, hd]

theorem residual_overlap {b₀ b₁ r₀ r₁ g₀ g₁ : Prop}
    (cut₀ : b₀ → r₀ ∨ g₀) (cut₁ : b₁ → r₁ ∨ g₁)
    (sub₀ : r₀ → b₀) (sub₁ : r₁ → b₁) (exclusion : ¬(g₀ ∧ g₁)) :
    b₀ ∧ b₁ ↔ (r₀ ∧ b₁) ∨ (b₀ ∧ r₁) := by
  constructor
  · intro ⟨h₀, h₁⟩
    rcases cut₀ h₀ with hr | hg₀
    · exact Or.inl ⟨hr, h₁⟩
    rcases cut₁ h₁ with hr | hg₁
    · exact Or.inr ⟨h₀, hr⟩
    exact (exclusion ⟨hg₀, hg₁⟩).elim
  · rintro (⟨hr, h₁⟩ | ⟨h₀, hr⟩)
    · exact ⟨sub₀ hr, h₁⟩
    · exact ⟨h₀, sub₁ hr⟩

private theorem sqrt_bracket {v lo hi : ℝ} (hl : 0 ≤ lo) (hu : 0 ≤ hi)
    (hlv : lo^2 < v) (hvu : v < hi^2) :
    lo < Real.sqrt v ∧ Real.sqrt v < hi := by
  have hv := (sq_nonneg lo).trans hlv.le
  have hs := Real.sq_sqrt hv
  have hnon := Real.sqrt_nonneg v
  constructor
  · by_contra! h
    have hm := mul_nonneg (sub_nonneg.mpr h) (add_nonneg hl hnon)
    nlinarith only [hm, hs, hlv]
  · by_contra! h
    have hm := mul_nonneg (sub_nonneg.mpr h) (add_nonneg hu hnon)
    nlinarith only [hm, hs, hvu]

theorem folded_parameters :
    let c := Real.sqrt (161 / 450)
    let z := Real.sqrt (353 / 900)
    let s := ((8 / 15) * z - c / 2) / (289 / 450)
    let t := (4 / 15 + z * c) / (289 / 450)
    s^2 + t^2 = 1 ∧ s * c - (8 / 15) * t = -(1 / 2) ∧
    1 / 20 < s ∧ s < 3 / 50 ∧ 9 / 10 < t ∧ 1 / 20 < c - 8 / 15 ∧ c < 3 / 5 := by
  dsimp only
  set c := Real.sqrt (161 / 450)
  set z := Real.sqrt (353 / 900)
  set s := ((8 / 15) * z - c / 2) / (289 / 450)
  set t := (4 / 15 + z * c) / (289 / 450)
  have hc : c^2 = 161 / 450 := Real.sq_sqrt (by norm_num)
  have hz : z^2 = 353 / 900 := Real.sq_sqrt (by norm_num)
  have ⟨hcl, hcu⟩ : (598 : ℝ) / 1000 < c ∧ c < 599 / 1000 :=
    sqrt_bracket (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have ⟨hzl, hzu⟩ : (626 : ℝ) / 1000 < z ∧ z < 627 / 1000 :=
    sqrt_bracket (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have hzc := mul_le_mul hzl.le hcl.le (by norm_num) (by linarith only [hzl])
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · calc
      s^2 + t^2 = (c^2 + (8 / 15)^2) * (z^2 + 1 / 4) / (289 / 450)^2 := by
        dsimp [s, t]
        ring
      _ = 1 := by rw [hc, hz]; norm_num
  · calc
      s * c - (8 / 15) * t = -(c^2 + (8 / 15)^2) / (2 * (289 / 450)) := by
        dsimp [s, t]
        ring
      _ = -(1 / 2) := by rw [hc]; norm_num
  · dsimp [s]
    linarith only [hcu, hzl]
  · dsimp [s]
    linarith only [hcl, hzu]
  · dsimp [t]
    nlinarith only [hzc]
  · linarith only [hcl]
  · linarith only [hcu]

abbrev Triple := ℝ × ℝ × ℝ

private def sign (a : Bool) : ℝ := if a then 1 else -1

def foldedX (a : Bool) (s t : ℝ) : Triple := (0, sign a * s, t)
noncomputable def foldedY (a b : Bool) (c : ℝ) : Triple := (sign a * c, sign b * c, -(8 / 15))
def dot3 (a b : Triple) : ℝ := a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2
noncomputable def sqDist (m : ℝ) (a b : Triple) : ℝ := 1 - m - dot3 a b / 2

theorem folded_yy_unit (c : ℝ) (hc : c^2 = 161 / 450) (a b : Bool) :
    dot3 (foldedY a b c) (foldedY a b c) = 1 := by
  cases a <;> cases b <;> simp [dot3, foldedY, sign] <;> nlinarith only [hc]

theorem folded_xy (c s t : ℝ) (h : s * c - (8 / 15) * t = -(1 / 2))
    (a b e : Bool) :
    sqDist (if a = e then 1 / 4 else 1 / 2) (foldedX a s t) (foldedY b e c) =
      if a = e then 1 else 3 / 4 + s * c := by
  cases a <;> cases b <;> cases e <;> simp [sqDist, dot3, foldedX, foldedY, sign] <;>
    nlinarith only [h]

theorem folded_xy_cross (s c : ℝ) (hs : 0 ≤ s) (hcs : s ≤ 3 / 50)
    (hc : c ≤ 3 / 5) : 3 / 4 + s * c < 1 := by
  have h := mul_le_mul_of_nonneg_left hc hs
  nlinarith only [h, hcs]

theorem folded_xx (s t : ℝ) (hs : 0 ≤ s) (hk : s ≤ 3 / 50)
    (a b : Bool) :
    sqDist (if a = b then 1 / 2 else 1 / 4) (foldedX a s t) (foldedX b s t) ≤ 1 := by
  have hss := mul_le_mul_of_nonneg_left hk hs
  cases a <;> cases b <;> simp [sqDist, dot3, foldedX, sign] <;>
    nlinarith only [hss, hk, sq_nonneg s, sq_nonneg t]

theorem folded_yy (c : ℝ) (hc : c^2 = 161 / 450) (a b e f : Bool) :
    sqDist (if b = f then 1 / 2 else 1 / 4) (foldedY a b c) (foldedY e f c) ≤ 1 := by
  cases a <;> cases b <;> cases e <;> cases f <;> simp [sqDist, dot3, foldedY, sign] <;>
    nlinarith only [hc]

theorem triangle_parameters :
    let l := Real.sqrt (165 / 512)
    let h := Real.sqrt (1 / 24)
    let m := h - l / 3
    (8 / 9) * l^2 + h^2 = 21 / 64 ∧ h^2 - (4 / 9) * l^2 = -(13 / 128) ∧
    4 * m / 3 > 1 / 60 ∧ (l - m) / 2 > 1 / 4 ∧ 0 < m := by
  dsimp only
  set l := Real.sqrt (165 / 512)
  set h := Real.sqrt (1 / 24)
  have hl : l^2 = 165 / 512 := Real.sq_sqrt (by norm_num)
  have hh : h^2 = 1 / 24 := Real.sq_sqrt (by norm_num)
  have ⟨hl₀, hl₁⟩ : (9 : ℝ) / 16 < l ∧ l < 57 / 100 :=
    sqrt_bracket (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have ⟨hh₀, hh₁⟩ : (51 : ℝ) / 250 < h ∧ h < 41 / 200 :=
    sqrt_bracket (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith only [hl, hh, hl₀, hl₁, hh₀, hh₁]

theorem profile_and_triangle_distances :
    (((1 : ℝ) / 2)^2 * 2 - 1 / 4) / 2 = 1 / 8 ∧
    (((3 : ℝ) / 8)^2 * 2 + (1 / 4)^2 - 1 / 4) / 2 = 3 / 64 ∧
    ((3 : ℝ) / 8)^2 = 9 / 64 ∧
    2 * (21 / 64 : ℝ) + 2 * (13 / 128) = 55 / 64 ∧
    (9 : ℝ) / 64 + 55 / 64 = 1 := by
  norm_num

theorem transport_slack (ρ r w : ℝ)
    (hρ : ρ ≤ 1 / 1000000) (hr : r ≤ 1 / 10000) (hw : w ≤ 1 / 100) :
    0 < 1 / 40 - (r + w) - 2 * ρ ∧
    0 < 1 / 60 - (6 / 5) * (r + w) - 2 * ρ ∧
    (1 : ℝ) / 2^52 < 1 / 4 - (3 / 5) * r - ρ := by
  norm_num
  constructor
  · linarith only [hρ, hr, hw]
  constructor <;> linarith only [hρ, hr, hw]

def contact (x y : Bool) : Prop := ¬ (x = true ∧ y = true)
def dedicated (x y : Bool) : Prop := ¬ (x = false ∧ y = false)

theorem pinned_contact_fails (x y : Bool) (hx : x = true) (hy : y = true) :
    ¬ contact x y := by
  intro hc
  exact hc ⟨hx, hy⟩

theorem pinless_triangle_fails (x y z : Bool) :
    ¬ (contact x y ∧ contact y z ∧ contact x z ∧
      dedicated x y ∧ dedicated y z ∧ dedicated x z) := by
  cases x <;> cases y <;> cases z <;> simp [contact, dedicated]

theorem triangle_one_edge_deleted :
    contact false true ∧ contact true false ∧ contact false false ∧
      dedicated false true ∧ dedicated true false ∧ ¬ dedicated false false := by
  simp [contact, dedicated]

#print axioms window_slack
#print axioms contact_dot_bound
#print axioms double_cone_dot
#print axioms opposite_gate
#print axioms residual_overlap
#print axioms folded_parameters
#print axioms folded_yy_unit
#print axioms folded_xy
#print axioms folded_xy_cross
#print axioms folded_xx
#print axioms folded_yy
#print axioms triangle_parameters
#print axioms profile_and_triangle_distances
#print axioms transport_slack
#print axioms pinned_contact_fails
#print axioms pinless_triangle_fails
#print axioms triangle_one_edge_deleted

end Borsuk.Overlap

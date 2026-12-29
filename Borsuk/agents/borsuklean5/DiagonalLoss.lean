import Signed

/-! Lifted diagonal bound, avoiding inverse matrix inequalities. -/
noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

variable {q : J → W} {u : W} {m : J → ℝ} {μ R h H : ℝ} {e : W}

lemma negative_cost (p : J → W) (hp : Deficit (deficit p)) (w : W) :
    -(∑ i, row p i * (w i)^2) ≤ cost w.ofLp (deficit p) := by
  have he (i j : J) : 0 ≤
      deficit p i j * w i^2 + deficit p j i * w j^2 + 2*(w i*w j*deficit p i j) := by
    rw [hp.sym j i]
    linarith only [mul_nonneg (hp.pos i j) (sq_nonneg (w i+w j))]
  have hh := Finset.sum_nonneg (s := Finset.univ) fun i _ =>
    Finset.sum_nonneg (s := Finset.univ) fun j _ => he i j
  simp only [Finset.sum_add_distrib,← Finset.mul_sum] at hh
  rw [Finset.sum_comm (f := fun i j => deficit p j i * w j^2)] at hh
  simp only [← Finset.sum_mul] at hh
  unfold cost row
  linarith only [hh]

lemma lower_diag (l : Light q u m μ R) {ρ : ℝ} (he : ρ = (1-2*R)/μ-1)
    (hu : ρ ≤ 1) (w : W) :
    1-ρ^2 ≤ 1 + ‖w‖^2 + cost w.ofLp (deficit q) - 2*∑ i,w i*fifth q u i := by
  have hp := deficit_ok l.pair
  have hi {i : J} : 0 ≤ row q i :=
    Finset.sum_nonneg fun j _ => hp.pos i j
  have h₀ : 0 ≤ ρ := by rw [he];exact (add_nonneg hi (l.fifth_nonneg 0)).trans (l.rows 0)
  have aux (i : J) :
      2*(w i*fifth q u i) ≤ (w i^2 - row q i * w i^2) + ρ*fifth q u i := by
    have hu' := l.rows i
    rw [← he] at hu'
    have hm : fifth q u i ≤ ρ * (1-row q i) := by
      linarith only [hu',mul_le_of_le_one_left (hi (i := i)) hu]
    rcases h₀.eq_or_lt with hz|hz
    · have hq : fifth q u i = 0 := by linarith [hi (i:=i),l.fifth_nonneg i]
      rw [hq]
      linarith only [mul_nonneg (sq_nonneg (w i)) (sub_nonneg.mpr (show row q i ≤ 1 by linarith))]
    apply le_of_mul_le_mul_left _ hz
    linarith only [mul_le_mul_of_nonneg_right hm (sq_nonneg (w i)),
      mul_nonneg (l.fifth_nonneg i) (sq_nonneg (w i-ρ))]
  have hh := Finset.sum_le_sum (s := Finset.univ) fun i _ => aux i
  simp only [← Finset.mul_sum,Finset.sum_add_distrib,Finset.sum_sub_distrib] at hh
  rw [EuclideanSpace.real_norm_sq_eq]
  have hs := l.row_fifth
  rw [← he] at hs
  linarith only [hh,negative_cost _ hp w,mul_le_mul_of_nonneg_left hs h₀]

lemma Light.expansion (l : Light q u m μ R) (w : W) :
    2*‖u-cols q w‖^2+(1-2*R)*(1-sum w)^2 =
      1+‖w‖^2+cost w.ofLp (deficit q)-2*∑ i,w i*fifth q u i := by
  have he (i j : J) :
      w i * w j * deficit q i j =
      (1-2*R)*w i*w j + 2*⟪w i • q i,w j • q j⟫ -
      if i=j then (w i)^2 else 0 := by
    rw [l.gram_eq,real_inner_smul_left,real_inner_smul_right]
    split <;> first | subst j;ring | ring
  have hh (i : J) : w i*fifth q u i = (1-2*R)*w i + 2*⟪u,w i • q i⟫ := by
    rw [l.fifth_eq,real_inner_smul_right,real_inner_comm (q i) u];ring
  rw [norm_sub_sq_real,l.last]
  unfold cost sum
  simp only [he,hh,Finset.sum_add_distrib,Finset.sum_sub_distrib,Finset.sum_ite_eq,
    Finset.mem_univ,↓reduceIte,← Finset.mul_sum,← Finset.sum_mul,← inner_sum,← sum_inner]
  rw [← real_inner_self_eq_norm_sq (cols q w),EuclideanSpace.real_norm_sq_eq w]
  unfold cols
  simp only [LinearMap.coe_mk,AddHom.coe_mk]
  ring

lemma Foot.diagonal (f : Foot q u e h H) (l : Light q u m μ R)
    (hg : 0 < 1-2*R) : μ ≤ (1-2*R)/2 + h^2/(1-2*R+2*h^2) := by
  let g := 1-2*R
  let ρ := g/μ-1
  by_cases hu : ρ ≤ 1
  · let d := g+2*h^2
    have hd : 0 < d := add_pos_of_pos_of_nonneg hg (by positivity)
    let t := 2*h*(H+h)/d
    obtain ⟨w,hw,he⟩ := f.2.2.2.2 (u-H • e)
      (by rw [inner_sub_right,f.2.2.1,real_inner_smul_right,real_inner_self_eq_norm_sq,f.1];ring)
      (1-t)
    have hh := lower_diag l (ρ := ρ) rfl hu w
    rw [← l.expansion,hw,he,show u-(u-H • e-((1-t)*h) • e) = (H+h-t*h) • e by module,
      norm_smul,Real.norm_eq_abs,f.1,mul_one,sq_abs,sub_sub_cancel] at hh
    have eq : 2*(H+h-t*h)^2+g*t^2 = 2*g*(H+h)^2/d := by
      unfold t
      have hd' : d ≠ 0 := hd.ne'
      field_simp
      unfold d
      ring
    change 1-ρ^2 ≤ 2*(H+h-t*h)^2+g*t^2 at hh
    rw [eq] at hh
    have hm := l.pos
    have hw' : 1-ρ^2 = (2*g*μ-g^2)/μ^2 := by unfold ρ;field_simp;ring
    rw [hw',div_le_div_iff₀ (by positivity) hd] at hh
    have hi := congrArg (fun z : ℝ => 2*g*z^2) (f.relation l)
    change μ ≤ g/2 + h^2/d
    rw [← sub_le_iff_le_add',le_div_iff₀ hd]
    apply le_of_mul_le_mul_left _ hg
    unfold g at *
    linarith only [hh,hi]
  have hh : 2 < g/μ := by unfold ρ at hu;linarith
  rw [lt_div_iff₀ l.pos] at hh
  have hn := div_nonneg (sq_nonneg h) (show 0 ≤ 1-2*R+2*h^2 by positivity)
  unfold g at hh;linarith

end Five

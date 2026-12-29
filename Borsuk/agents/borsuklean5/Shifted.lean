import Vertical

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

variable {c : Cell} {b : J → J → Coeff} {R h : ℝ} {S : ℝ}
    {p : J → W} {u e : W} {m : J → ℝ} {μ H : ℝ} {x : W}

lemma shifted_forms (v : Band c b R h) (t : ℝ) (ht : |t+h| ≤ r (eps c)) (z : P)
    (hz : z 3 = t+h) (h₁ : 0 ≤ z 0) (h₂ : 0 ≤ z 1) (h₃ : 0 ≤ z 2)
    (h₄ : energy z - 2*h*t - h^2 ≤ R)
    (h₅ : R-h^2 ≤ 36384/100000)
    (hu : energy z - 2*h*t - h^2 - 2*r (rise c)*t -
      Real.sqrt 3*r (yr c)*z 0-2*r (yr c)*z 1-2*r (zr c)*z 2 ≤ 1-r (L c)) :
    Context.tail_ok c z := by
  obtain ⟨a,f,ha,hf,hx,hy,hz',hl,hh,hi,hj,hk⟩ := vertical_forms v
  have hp := perturb v ht
  have hg : |z 3| ≤ 1 := by
    rw [hz];apply ht.trans
    unfold eps;split <;> norm_num [r]
  have hc : 0 < (scale:ℝ) := by norm_num [scale]
  intro i hi' g hmem
  have hi'' := (List.getElem?_eq_some_iff.mp hmem).choose
  rw [v.params.1] at hi''
  rcases (by omega : i = 3 ∨ i = 4) with rfl|rfl
  · rw [ha] at hmem
    obtain rfl := Option.some.inj hmem
    have hu : R-h^2 ≤ min (r (limit c)-r (lower c)^2) (36384/100000) :=
      le_min (sub_le_sub v.u (pow_le_pow_left₀ v.lp.le v.a 2)) h₅
    have he := adjustment ((a.t:ℝ)/scale+r (lower c)+r (upperR c)) _ hg
    unfold pred
    rw [line_bound]
    have hn (i : ℤ) (hi : i ≤ 0) : (i:ℝ)/scale ≤ 0 :=
      div_nonpos_of_nonpos_of_nonneg (by exact_mod_cast hi) hc.le
    rw [hz] at he ⊢
    linarith only [hu,he,hp,h₄,hl,
      mul_nonpos_of_nonpos_of_nonneg (hn _ hx) h₁,
      mul_nonpos_of_nonpos_of_nonneg (hn _ hy) h₂,
      mul_nonpos_of_nonpos_of_nonneg (hn _ hz') h₃]
  rw [hf] at hmem
  obtain rfl := Option.some.inj hmem
  have he := adjustment ((f.t:ℝ)/scale+2*r (rise c)+r (lower c)+r (upperR c)) _ hg
  unfold pred
  rw [line_bound]
  rw [hz] at he ⊢
  linarith only [he,hp,hu,hk,mul_le_mul_of_nonneg_right hh h₁,
    mul_le_mul_of_nonneg_right hi h₂,mul_le_mul_of_nonneg_right hj h₃,
    pow_le_pow_left₀ v.lp.le v.a 2,mul_le_mul_of_nonneg_left v.a v.rise_pos.le]

lemma shift_energy (ctx : Context (projected p e h) e (R-h^2) c b)
    (d : Context.Spec (projected p e h) c) (x : W)
    (f : Foot p u e h H) :
    ctx.horizontal_coords d (x+h • e) = ctx.horizontal_coords d x ∧
    ⟪e,x+h • e⟫ = ⟪e,x⟫ + h ∧
    ‖x+h • e‖^2 = ‖x‖^2 + 2*h*⟪e,x⟫ + h^2 := by
  have he : (ctx.toRing4.rotation d).symm e = pole :=
    (ctx.toRing4.rotation d).symm_apply_eq.mpr (ctx.toRing4.rot_pole d).symm
  refine ⟨?_,?_,?_⟩
  · unfold Context.horizontal_coords
    rw [map_add,map_smul,he,map_add,map_smul,pole_proj,smul_zero,add_zero]
  · rw [inner_add_right,real_inner_smul_right,real_inner_self_eq_norm_sq,f.1];ring
  rw [norm_add_sq_real,real_inner_smul_right,real_inner_comm,norm_smul,f.1,
    Real.norm_eq_abs,mul_one,sq_abs];ring

lemma translate_rule (v : Band c b R h) (f : Foot p u e h H) (l : Light p u m μ R)
    (ctx : Context (projected p e h) e (R-h^2) c b)
    (d : Context.Spec (projected p e h) c)
    (hs : R-h^2 ≤ 36384/100000) (hx : ‖x‖^2 ≤ R) (hu : ‖x-u‖ ≤ 1) :
    Context.tail_ok c (gaps (sorted (ctx.horizontal_coords d (x+h • e)).ofLp) ⟪e,x+h • e⟫) := by
  let t := ⟪e,x⟫
  obtain ⟨a₁,a₂,a₃⟩ := shift_energy ctx d x f
  let z := gaps (sorted (ctx.horizontal_coords d (x+h • e)).ofLp) ⟪e,x+h • e⟫
  have h₀ : t^2 ≤ R := by
    have hh := ctx.energy d x
    linarith only [hx,hh,sq_nonneg ‖ctx.horizontal_coords d x‖]
  have he : 16*h^2 ≤ R := by
    obtain ⟨h₁,h₂⟩ := v.height l f
    linarith only [h₂,pow_le_pow_left₀ (mul_nonneg (by norm_num) v.hp.le) h₁ 2]
  have ht := (eps_bound v t h₀ he).1
  have heq : energy z = ‖x+h • e‖^2 :=
    (model_eq (x := ctx.horizontal_coords d (x+h • e)) (H0_sum _)).trans (ctx.energy d _).symm
  have hl (j : J) (hj : j.val < 3) : 0 ≤ z j := sorted_gaps _ _ j hj
  apply shifted_forms v t ht z a₂ (hl 0 (by decide)) (hl 1 (by decide)) (hl 2 (by decide))
    (by unfold t;linarith) hs
  let σ := order (ctx.horizontal_coords d x).ofLp
  let ctx' : Context (projected (p ∘ σ) e h) e (R-h^2) c b := ctx.reorderCtx σ
  let d' : Context.Spec (projected (p ∘ σ) e h) c := Ring4.reorder d σ
  have hp : Foot (p ∘ σ) u e h H := by
    refine ⟨f.1,fun i => f.2.1 (σ i),f.2.2.1,f.2.2.2.1,?_⟩
    intro w hw s
    obtain ⟨b,hb,hb'⟩ := f.2.2.2.2 w hw s
    exact ⟨turn σ b,by rw [turn_sum,hb],(turned_col p σ b).trans hb'⟩
  have ll : Light (p ∘ σ) u (m ∘ σ) μ R := by
    refine ⟨l.pos,fun i => l.low (σ i),?_,?_,fun i => l.sq _,l.last,
      fun i j => l.pair _ _,fun i => l.far _⟩
    · exact (congrArg (· + μ) (Equiv.sum_comp σ m)).trans l.sumw
    exact (congrArg (· + μ • u) (Equiv.sum_comp σ (fun i => m i • p i))).trans l.bal
  have hg : (ctx'.horizontal_coords d' x).ofLp =
      sorted (ctx.horizontal_coords d (x+h • e)).ofLp := by
    rw [a₁]
    have h' : (ctx'.toRing4.rotation d').symm x = turn σ ((ctx.toRing4.rotation d).symm x) := by
      apply (ctx'.toRing4.rotation d').injective
      rw [LinearIsometryEquiv.apply_symm_apply]
      exact ((ctx.toRing4.turn_rotation d σ _).trans
        ((ctx.toRing4.rotation d).apply_symm_apply x)).symm
    unfold Context.horizontal_coords
    rw [h',← turn_H0];rfl
  have hh := exact_fifth v hp ll ctx' d' hx hu (z := z) (by rw [hg];rfl)
    (hl 0 (by decide)) (hl 1 (by decide)) (hl 2 (by decide))
  unfold t
  linarith only [hh,a₃,heq]

end Five

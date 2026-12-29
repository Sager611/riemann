import Poly

/-! Any new extreme point is a crossing on the old face. -/
noncomputable section
namespace Five
open Set

variable {a : H} {L : List H} {x y z : P}

lemma side_exists (hc : IsCompact (poly L)) (hx : x ∈ face L z) (hu : a.eval x < 0) :
    ∃ p ∈ (poly L).extremePoints ℝ, p ∈ face L z ∧ a.eval p < 0 := by
  by_contra! h
  have hh : (face L z).extremePoints ℝ ⊆ {p | 0 ≤ a.eval p} := fun p hp =>
    h p (face_extreme hp) hp.1
  have hco : Convex ℝ {p | 0 ≤ a.eval p} := by
    intro u hu v hv r s hr hs he
    change 0 ≤ a.eval _
    rw [eval_mix _ _ _ _ _ he]
    exact add_nonneg (mul_nonneg hr hu) (mul_nonneg hs hv)
  have he := closure_minimal (convexHull_min hh hco) (isClosed_le continuous_const a.cont)
  rw [closure_convexHull_extremePoints (face_closed L _ hc) (face_convex _ _)] at he
  exact hu.not_ge (he hx)

lemma side_exists' (hc : IsCompact (poly L)) (hx : x ∈ face L z) (hu : 0 < a.eval x) :
    ∃ p ∈ (poly L).extremePoints ℝ, p ∈ face L z ∧ 0 < a.eval p := by
  by_contra! h
  have hh : (face L z).extremePoints ℝ ⊆ {p | a.eval p ≤ 0} := fun p hp =>
    h p (face_extreme hp) hp.1
  have hco : Convex ℝ {p | a.eval p ≤ 0} := by
    intro u hu v hv r s hr hs he
    change a.eval _ ≤ 0
    rw [eval_mix _ _ _ _ _ he]
    exact add_nonpos (mul_nonpos_of_nonneg_of_nonpos hr hu) (mul_nonpos_of_nonneg_of_nonpos hs hv)
  have he := closure_minimal (convexHull_min hh hco) (isClosed_le a.cont continuous_const)
  rw [closure_convexHull_extremePoints (face_closed L _ hc) (face_convex _ _)] at he
  exact hu.not_ge (he hx)

lemma unique (hx : x ∈ (poly L).extremePoints ℝ) (hy : y ∈ face L x) : y = x := by
  have he (a : H) (ha : a ∈ L) :
      ∃ δ : ℝ, 0 < δ ∧ ∀ t, 0 < t → t ≤ δ → a.eval (x+t • (x-y)) ≤ 0 := by
    have hg : a.eval x ≤ 0 := hx.1 _ ha
    rcases hg.eq_or_lt with h|h
    · have h' := hy.2 _ (mem_active.mpr ⟨ha,h⟩)
      refine ⟨1,one_pos,?_⟩
      intro t _ _
      unfold H.eval at *
      rw [map_add,map_smul,map_sub,smul_eq_mul,show a.lin x - a.lin y = 0 by linarith]
      linarith
    have hc : Continuous (fun t : ℝ => a.eval (x+t • (x-y))) := by fun_prop
    obtain ⟨δ,hδ,hd⟩ := Metric.eventually_nhds_iff.mp
      (hc.continuousAt.eventually (gt_mem_nhds (by simpa using h :
      a.eval (x+(0:ℝ) • (x-y)) < 0)))
    refine ⟨δ/2,half_pos hδ,?_⟩
    intro t ht hu
    exact le_of_lt (hd (y := t) (by rw [Real.dist_eq,sub_zero,abs_of_pos ht];linarith))
  have hg (A : List H) (h : A ⊆ L) :
      ∃ δ : ℝ, 0 < δ ∧ ∀ t, 0 < t → t ≤ δ → x+t • (x-y) ∈ poly A := by
    induction A with
    | nil => exact ⟨1,one_pos,by simp [poly]⟩
    | cons a A ih =>
      obtain ⟨δ,hδ,hd⟩ := ih (fun _ hb => h (List.mem_cons_of_mem _ hb))
      obtain ⟨r,hr,he'⟩ := he a (h (by simp))
      refine ⟨min δ r,lt_min hδ hr,?_⟩
      intro t ht hu
      rw [poly_cons]
      exact ⟨he' t ht (hu.trans (min_le_right _ _)),hd t ht (hu.trans (min_le_left _ _))⟩
  obtain ⟨t,ht,hh⟩ := hg L (List.Subset.refl _)
  apply hx.2 hy.1 (hh t ht le_rfl)
  have hne : t+1 ≠ 0 := by positivity
  refine ⟨t/(t+1),1/(t+1),by positivity,by positivity,by field_simp,?_⟩
  have h₀ : t/(t+1) + 1/(t+1) = 1 := by field_simp
  have he' : (1/(t+1))*t = t/(t+1) := by ring
  rw [smul_add,smul_smul,he',smul_sub]
  conv_rhs => rw [← one_smul ℝ x, ← h₀]
  rw [add_smul]
  abel

lemma parts (hx : x ∈ (poly (a::L)).extremePoints ℝ)
    (hn : x ∉ (poly L).extremePoints ℝ) :
    a.eval x = 0 ∧ (∃ y ∈ face L x, a.eval y < 0) ∧ (∃ z ∈ face L x, 0 < a.eval z) := by
  have hx' := hx.1
  rw [poly_cons] at hx'
  rw [mem_extremePoints_iff_left] at hn
  obtain ⟨u,hu,v,hv,h,hne⟩ := by
    have h' := (not_and.mp hn) hx'.2
    push Not at h'
    exact h'
  obtain ⟨hu',hv'⟩ := between hx'.2 hu hv h
  have sub {p : P} (hp : p ∈ face L x) (h₁ : a.eval p ≤ 0)
      (h₂ : a.eval x = 0 → a.eval p = 0) : p = x := by
    apply unique hx
    refine ⟨by rw [poly_cons]; exact ⟨h₁,hp.1⟩,?_⟩
    intro b hb
    obtain ⟨hb,he⟩ := mem_active.mp hb
    rcases List.mem_cons.mp hb with rfl|hb
    · exact h₂ he
    exact hp.2 b (mem_active.mpr ⟨hb,he⟩)
  obtain ⟨r,s,hr,hs,he,hx''⟩ := h
  have eq := eval_mix a u v r s he
  rw [hx''] at eq
  have ax : a.eval x ≤ 0 := hx'.1
  have nv : v ≠ x := by
    intro h'
    apply hne
    have hzero : r • (u-x) = 0 := by
      rw [smul_sub,sub_eq_zero]
      rw [h'] at hx''
      have g : r • x + s • x = x := by rw [← add_smul,he,one_smul]
      exact add_right_cancel (hx''.trans g.symm)
    exact sub_eq_zero.mp ((smul_eq_zero.mp hzero).resolve_left hr.ne')
  have hz : a.eval x = 0 := by
    by_contra hx0
    have hu0 : 0 < a.eval u := lt_of_not_ge (fun e => hne (sub hu' e (fun h => (hx0 h).elim)))
    have hv0 : 0 < a.eval v := lt_of_not_ge (fun e => nv (sub hv' e (fun h => (hx0 h).elim)))
    linarith only [ax,eq,mul_pos hr hu0,mul_pos hs hv0]
  have hnu : a.eval u ≠ 0 := fun h => hne (sub hu' h.le (fun _ => h))
  refine ⟨hz,?_⟩
  rcases hnu.lt_or_gt with h|h
  · have g : 0 < a.eval v :=
      pos_of_mul_pos_right (by linarith only [eq,hz,mul_neg_of_pos_of_neg hr h]) hs.le
    exact ⟨⟨u,hu',h⟩,⟨v,hv',g⟩⟩
  have g : a.eval v < 0 :=
    neg_of_mul_neg_right (by linarith only [eq,hz,mul_pos hr h]) hs.le
  exact ⟨⟨v,hv',g⟩,⟨u,hu',h⟩⟩

end Five

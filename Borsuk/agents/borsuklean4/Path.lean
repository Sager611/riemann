import Two

/-! Persistent witnesses and Theorem 9 (including the limiting mass endpoint). -/
noncomputable section
namespace Three.Scene

variable {I : Type} {n : ℕ} (X : Scene I) (r : Row n)

private def start (j : Fin (n+1)) : I := (X.cover (r.d j) (r.unit j)).choose

private def pick : Fin (n+1) → I :=
  Fin.induction (X.start r 0) fun j z =>
    if 0 ≤ (X.pt z).Y.det (r.d j.succ) then z else X.start r j.succ

lemma selected (i : Fin (n+1)) : (X.pt (X.pick r i)).Hit (r.d i) := by
  induction i using Fin.induction with
  | zero =>
    simp only [pick, Fin.induction_zero]
    exact (X.cover _ (r.unit 0)).choose_spec
  | succ i ih =>
    unfold pick at *
    rw [Fin.induction_succ]
    split
    next h => exact ih.persist (X.good _) (r.ordered _ _ i.castSucc_lt_succ) h
    exact (X.cover _ (r.unit i.succ)).choose_spec

lemma persists (i j : Fin (n+1)) (h : j < i)
    (hy : 0 ≤ (X.pt (X.pick r j)).Y.det (r.d i)) : X.pick r i = X.pick r j := by
  induction i using Fin.induction with
  | zero => exact False.elim (Fin.not_lt_zero _ h)
  | succ i ih =>
    have step : X.pick r i.succ =
        if 0 ≤ (X.pt (X.pick r i.castSucc)).Y.det (r.d i.succ) then X.pick r i.castSucc
        else X.start r i.succ := by simp only [pick, Fin.induction_succ]; rfl
    have same : X.pick r i.castSucc = X.pick r j := by
      rcases (show j ≤ i.castSucc from Nat.le_of_lt_succ h).eq_or_lt with he | hj
      · rw [he]
      apply ih hj
      let v := (X.pt (X.pick r j)).Y
      have eq : (r.d i.succ).det (r.d j) * v.det (r.d i.castSucc) =
          (r.d i.succ).det (r.d i.castSucc) * v.det (r.d j) +
          (r.d i.castSucc).det (r.d j) * v.det (r.d i.succ) := by unfold V.det; ring
      apply nonneg_of_mul_nonneg_right _ (r.ordered _ _ h)
      change 0 ≤ _ * v.det _
      rw [eq]
      exact add_nonneg
        (mul_nonneg (r.ordered _ _ i.castSucc_lt_succ).le (X.selected r j).y)
        (mul_nonneg (r.ordered _ _ hj).le hy)
    rw [step, same, ite_eq_left hy]

private def ray (i : Fin (n+1)) : Ray := X.pt (X.pick r i)

lemma comparison (i j : Fin (n+1)) (h : j < i) (ty : (X.ray r i).P.y ≤ 0)
    (cy : (X.ray r j).P.y ≤ 0) :
    let b := X.pt X.base
    let t := (X.ray r i).test b
    let c := (X.ray r j).test b
    A (r.d i) (r.d j) t c ∨ B (r.d i) t c := by
  by_cases hd : 0 ≤ (X.ray r i).P.det (X.ray r j).P
  · exact .inl (Ray.ahead (X.good _) (X.good _) (X.good _) X.pos X.axis
      (X.least _) (X.rel _ _) (X.rel _ _) (X.rel _ _) (X.selected r i) (X.selected r j) ty hd)
  have hy : (X.ray r j).Y.det (r.d i) ≤ 0 := by
    by_contra! hpos
    have eq := X.persists r i j h hpos.le
    unfold ray at hd
    rw [eq] at hd
    exact hd (by unfold V.det; linarith)
  exact .inr (Ray.behind (X.good _) (X.good _) (X.rel _ _) (X.selected r i)
    (X.selected r j) (r.lower i) (r.lower j) (r.ordered _ _ h) cy (le_of_not_ge hd) hy)

lemma member (i : Fin (n+1)) (hy : (X.ray r i).P.y ≤ 0) :
    S (r.d i) (X.pt X.base).mu ((X.ray r i).test (X.pt X.base)) :=
  Ray.one (X.good _) (X.good _) X.axis X.pos (X.rel _ _) (X.rel _ _) (X.least _)
    (X.selected r i) hy

lemma cut (ho : r.OSI (X.pt X.base).mu) (i : Fin (n+1)) (hy : (X.ray r i).P.y ≤ 0) :
    (r.d i).lam (X.ray r i).P < r.L i := by
  induction i using WellFoundedLT.induction with
  | ind i ih =>
    apply ho.2 i _ (X.member r i hy)
    intro j hj
    rcases le_or_gt (X.ray r j).P.y 0 with h | h
    · exact .inr ⟨_, X.member r j h, (ih j hj h).le, X.comparison r i j hj hy h⟩
    exact .inl (Ray.free (X.good _) (X.good _) (X.good _) X.axis
      (X.rel _ _) (X.rel _ _) (X.rel _ _) (X.selected r j) (r.lower j) h hy)

include X in
/-- If every phase has a hit, OSI fails. -/
theorem impossible (ho : OSI) : False := by
  obtain ⟨n, r, hr⟩ := ho _ (X.good X.base).mu1 (X.good X.base).mu3
  have hy : (X.ray r (Fin.last n)).P.y ≤ 0 :=
    le_of_not_gt fun h => not_lt_of_ge r.past.le
      (Ray.free_pos (X.selected r _) (r.lower _) h)
  have ht := X.cut r hr _ hy
  have hp : 0 < (r.d (Fin.last n)).dot (X.ray r (Fin.last n)).P :=
    (X.selected r _).dot
  unfold V.lam at ht
  linarith only [ht, hp, hr.1]

end Three.Scene

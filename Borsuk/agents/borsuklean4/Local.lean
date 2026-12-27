import Core

/-! Margins for unit conflicts involving the two blind contacts. -/
namespace Three.Dense

variable {X : Set Pt} {x y : Pt} {r : ℝ}

lemma apart (m : Model X) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ X, ∀ y ∈ X, Core x → Core y → slack x y < ε → Opp x y := by
  obtain ⟨ε,he,h⟩ := positive m
    (fun x y => (9/10 ≤ x.i ∧ 9/10 ≤ y.i) ∨ (9/10 ≤ x.j ∧ 9/10 ≤ y.j))
    (by
      simp only [Set.ofPred_or,Set.ofPred_and]
      repeat' first | apply IsClosed.union | apply IsClosed.inter | apply isClosed_le
      all_goals fun_prop)
    (by
      intro x hx y hy a e
      have gx := m.good _ hx
      have gy := m.good _ hy
      have aux {a b : ℝ} (ha : 9/10 ≤ a) (hb : 9/10 ≤ b)
          (hpp : a*b ≤ x.prod y) (ra : x.rad^2 ≤ 3*(1+x.d-a))
          (rb : y.rad^2 ≤ 3*(1+y.d-b)) : False := by
        have h1 := (Pt.bound gx gy e)
        have h2 := Pt.unit_depth gx gy e
        have h3 := Pt.angle gx gy e
        have h4 : 3*x.prod y = x.d*y.d - 2*x.b.dot y.b := by unfold Pt.prod;unfold slack at e;linarith
        nlinarith only [h1,h2,h3,h4,hpp,ha,hb,ra,rb,
          mul_le_mul ha hb (by norm_num) (by linarith), sq_nonneg (x.rad-y.rad),
          sq_nonneg (x.d-y.d), mul_nonneg (sub_nonneg.mpr h2)
            (add_nonneg gx.2.2.2.1 gy.2.2.2.1), x.cauchy y]
      have ht := gx.2.2.2.2.2.1
      have hu := gy.2.2.2.2.2.1
      obtain ⟨a₁,a₂,_⟩ := Pt.rad_t gx
      obtain ⟨b₁,b₂,_⟩ := Pt.rad_t gy
      unfold Pt.ti Pt.tj at *
      rcases a with ⟨p,q⟩|⟨p,q⟩
      · exact aux p q (Pt.prod_ge gx gy).1 (by linarith) (by linarith)
      exact aux p q (Pt.prod_ge gx gy).2.1 (by linarith) (by linarith))
  refine ⟨ε,he,?_⟩
  rintro x hx y hy (a|a) (b|b) hf
  · exact (hf.not_ge (h _ hx _ hy (.inl ⟨a,b⟩))).elim
  · exact .inl ⟨a,b⟩
  · exact .inr ⟨a,b⟩
  exact (hf.not_ge (h _ hx _ hy (.inr ⟨a,b⟩))).elim

lemma angular (m : Model X) (hr : 0 < r) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ X, ∀ y ∈ X, r ≤ x.rad → r ≤ y.rad → slack x y < ε →
      x.b.dot y.b < 0 ∧ (-x.b.dot y.b ≤ x.rad*y.rad/2000 → x.prod y ≤ x.rad*y.rad/1000) := by
  obtain ⟨ε,he,h⟩ := positive m
    (fun x y => r ≤ x.rad ∧ r ≤ y.rad ∧ (0 ≤ x.b.dot y.b ∨
      (-x.b.dot y.b ≤ x.rad*y.rad/2000 ∧ x.rad*y.rad/1000 ≤ x.prod y)))
    (by
      simp only [Set.ofPred_or,Set.ofPred_and]
      unfold V.dot Pt.prod
      repeat' first | apply IsClosed.union | apply IsClosed.inter | apply isClosed_le
      all_goals fun_prop)
    (by
      rintro x hx y hy ⟨a,b,g|⟨l,u⟩⟩ e
      · exact not_lt.mpr g (Pt_pair_pos (m.good _ hx) (m.good _ hy) e (hr.trans_le a) (hr.trans_le b))
      linarith only [Pt.angle (m.good _ hx) (m.good _ hy) e,l,u,
        mul_pos (hr.trans_le a) (hr.trans_le b)])
  refine ⟨ε,he,?_⟩
  intro x hx y hy a b hf
  exact ⟨lt_of_not_ge (fun g => hf.not_ge (h _ hx _ hy ⟨a,b,.inl g⟩)),
    fun l => le_of_not_gt (fun u => hf.not_ge (h _ hx _ hy ⟨a,b,.inr ⟨l,u.le⟩⟩))⟩

end Three.Dense

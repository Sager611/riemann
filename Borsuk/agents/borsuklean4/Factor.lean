import Polar

/-! A strict projection increase bounds M_c from above. This also bounds the
denominator in the α test. Only use the α test on the normal branch. -/
namespace Three.Cert
open Box

variable {a b lhs rhs : Box} {t c : Test} {x y : ℝ} {lo : ℤ}

lemma cap_spec (ht : 0 < t.M) (hc : 0 < c.M) (ha : a.Has t.M) (hb : b.Has c.M)
    (hx : lhs.Has x) (hy : rhs.Has y) (hy0 : 0 ≤ y) (h : x ≤ Kfac t c * y)
    (hs : rhs.h < lhs.l) : c.M ≤ val (cap a b lhs rhs) := by
  have he := val_lt.mpr hs
  have ht' := (hy0.trans hy.hi).trans_lt he
  have hk : 1 < t.M / c.M := by
    by_contra! hle
    rw [Kfac, max_eq_left hle, one_mul] at h
    linarith [hx.lo, hy.hi]
  rw [Kfac, max_eq_right hk.le, div_mul_eq_mul_div, le_div_iff₀ hc] at h
  have hl : 0 < lhs.l := val_lt.mp (vzero.le.trans_lt ht')
  rw [cap, val_min]
  apply le_min hb.hi
  apply le_trans _ (up_prod hl)
  rw [le_div_iff₀ ht', mul_comm]
  exact ((mul_le_mul_of_nonneg_right hx.lo hc.le).trans h).trans
    (mul_le_mul ha.hi hy.hi hy0 (ht.le.trans ha.hi))

lemma factor_spec (ht : 0 < t.M) (hc : 0 < c.M) (ha : a.Has t.M) (hb : b.Has c.M)
    (hx : lhs.Has x) (hy : rhs.Has y) (hy0 : 0 ≤ y) (h : x ≤ Kfac t c * y)
    (hl : val lo ≤ c.M) : factor a b lhs rhs lo = true := by
  unfold factor
  rcases le_or_gt lhs.l rhs.h with he | he
  · simp [he]
  have hi := val_le.mp (hl.trans (cap_spec ht hc ha hb hx hy hy0 h he))
  simp [hi]

lemma denom_eq (m : ℤ) : val (denom m) = 3 - 2 * val m := by
  unfold denom val
  push_cast
  have hp := qpos
  field_simp

lemma ratio (i : ℤ) {j : ℤ} (hj : 0 < j) : (i:ℝ) / j = val i / val j := by
  have hq := qpos
  have he : (0:ℝ) < j := by exact_mod_cast hj
  unfold val; field_simp

lemma square (v : V) : 0 ≤ v.sq := add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)

lemma nlo_spec {r m : ℤ} (hr : val r ≤ t.P.sq) (hm : val m ≤ t.M)
    (hd : 0 < 3 - 2 * t.M) : val (nlo r m) ≤ t.N := by
  have hp : 0 < denom m := val_lt.mp (by rw [vzero, denom_eq]; linarith)
  rw [nlo, val_sub, vone, Test.N]
  refine sub_le_sub ?_ le_rfl
  apply (down_div _ hp).trans
  rw [ratio _ hp, val_max, vzero, denom_eq]
  exact div_le_div₀ (square _) (max_le (square _) hr) hd (by linarith)

lemma dhi_spec {r m : ℤ} (hr : c.P.sq ≤ val r) (hm : c.M ≤ val m)
    (hd : 0 < denom m) : c.N ≤ val (dhi r m) := by
  have hp := val_lt.mpr hd
  rw [vzero, denom_eq] at hp
  rw [dhi, val_sub, vone, Test.N]
  refine sub_le_sub ?_ le_rfl
  apply le_trans _ (up_div _ hd)
  rw [ratio _ hd, denom_eq]
  exact div_le_div₀ ((square _).trans hr) hr hp (by linarith)

lemma alpha_spec {r s nu pj : Box} {m k : ℤ}
    (hr : r.Has t.P.sq) (hs : s.Has c.P.sq) (hm : val m ≤ t.M) (hk : c.M ≤ val k)
    (ht : t.M ≤ 3/2) (hx : nu.Has x) (hy : pj.Has y) (hx0 : 0 ≤ x)
    (h : alpha t c * y ≤ x) : alphaOK r s m k nu pj = true := by
  simp only [alphaOK, Bool.or_eq_true, decide_eq_true_eq]
  by_cases he : pj.l ≤ nu.h
  · exact .inl (.inl (.inl he))
  by_cases hd : denom k ≤ 0
  · exact .inl (.inl (.inr hd))
  by_cases hn : nlo r.l m ≤ 0
  · exact .inl (.inr hn)
  have he' : x < y := hx.hi.trans_lt ((val_lt.mpr (not_le.mp he)).trans_le hy.lo)
  have ht' : 0 < 3 - 2 * t.M := by
    by_contra! hg
    have hz : 3 - 2 * t.M = 0 := by linarith
    simp [alpha, hz] at h
    linarith
  have hu := val_lt.mpr (not_le.mp hd)
  rw [vzero, denom_eq] at hu
  have hc' : 0 < 3 - 2 * c.M := by linarith
  have hN := nlo_spec hr.lo hm ht'
  have hD := dhi_spec hs.hi hk (not_le.mp hd)
  have hn' := val_lt.mpr (not_le.mp hn)
  rw [vzero] at hn'
  have hp := hn'.trans_le hN
  simp only [alpha, ite_eq_right ht'.ne', not_le.mpr hp, hc'.ne', or_self,
    ↓reduceIte] at h
  split at h
  · linarith
  next hdc =>
    have hcp := hp.trans (lt_of_not_ge hdc)
    rw [div_mul_eq_mul_div, div_le_iff₀ hcp] at h
    right
    apply val_le.mp
    apply ((point_spec _).mul hy).lo.trans
    apply le_trans _ ((point_spec _).mul hx).hi
    rw [mul_comm _ x]
    exact ((mul_le_mul_of_nonneg_right hN (hx0.trans he'.le)).trans h).trans
      (mul_le_mul_of_nonneg_left hD hx0)

end Three.Cert

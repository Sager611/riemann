import Cut

/-! A validated table row supplies a witness for OSI. -/
namespace Three.Cert
open Box

namespace Entry

noncomputable def axis (a : Entry) : V := ⟨a.co / (a.den : ℝ),a.si / (a.den : ℝ)⟩
noncomputable def L (a : Entry) : ℝ := a.l / (1024:ℝ)

variable {a e : Entry}

lemma dp (h : a.ok = true) : 0 < a.den := by
  simp only [ok, Bool.and_eq_true, decide_eq_true_eq] at h
  exact h.1.1.1.1

lemma dp' (h : a.ok = true) : (0:ℝ) < a.den := by exact_mod_cast dp h

lemma sq (h : a.ok = true) : a.axis.sq = 1 := by
  have hp := dp' h
  unfold axis V.sq V.dot
  field_simp
  unfold co si den
  push_cast
  ring

lemma covers (h : a.ok = true) : a.dir.Covers a.axis a.L := by
  have hd := dp h
  have he := dp' h
  have hsq := sq h
  simp only [ok, Bool.and_eq_true, decide_eq_true_eq] at h
  exact ⟨span_spec _ hd, span_spec _ hd, by simpa [L,dir] using span_spec a.l (show (0:ℤ) < 1024 by decide), hsq, div_neg_of_neg_of_pos (by exact_mod_cast h.1.1.1.2) he⟩

lemma safe (h : a.ok = true) : Safe a.axis := by
  refine ⟨sq h, (covers h).down, ?_⟩
  have hp := dp' h
  simp only [ok, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at h
  simp only [axis]
  intro hx
  rcases h.2 with hc | hc
  · exact False.elim (not_lt_of_ge (div_nonneg (by exact_mod_cast hc) hp.le) hx)
  have he : (a.den:ℝ) - 6*a.co ≤ -10*a.si := by exact_mod_cast hc
  field_simp
  linarith only [he]

lemma levels (h : a.ok = true) : 0 ≤ a.L ∧ a.L ≤ 1 := by
  simp only [ok, Bool.and_eq_true, decide_eq_true_eq] at h
  have hl : (0:ℝ) ≤ a.l := by exact_mod_cast h.1.1.2
  have hu : (a.l:ℝ) ≤ 1024 := by exact_mod_cast h.1.2
  unfold L; constructor <;> linarith

lemma end_spec (h : a.ok = true) (hf : a.final = true) :
    a.axis.x < 0 ∧ a.L ≤ -a.axis.x := by
  have hp := dp' h
  simp only [final, Bool.and_eq_true, decide_eq_true_eq] at hf
  have he : (a.l:ℝ)*a.den ≤ -1024*a.co := by exact_mod_cast hf.2
  refine ⟨div_neg_of_neg_of_pos (by exact_mod_cast hf.1) hp, ?_⟩
  unfold L axis
  field_simp
  linarith only [he]

lemma ordered (h : a.ok = true) (g : e.ok = true) (ho : a.before e = true) :
    0 < a.axis.det e.axis := by
  have hp := dp' h
  have hq := dp' g
  simp only [before, decide_eq_true_eq] at ho
  have hi : (0:ℝ) < a.co * (e.si:ℝ) - a.si * (e.co:ℝ) := by exact_mod_cast ho
  unfold axis V.det
  field_simp
  linarith only [hi]

lemma near_spec (h : a.ok = true) (g : e.ok = true) (ho : a.before e = true)
    (hn : a.near e = true) : Near a.axis e.axis e.L := by
  have hp := dp' h
  have hq := dp' g
  simp only [near, Bool.and_eq_true, decide_eq_true_eq] at hn
  have hi : (0:ℝ) < a.co * (e.co:ℝ) + a.si * (e.si:ℝ) := by exact_mod_cast hn.1
  have hh : 3*(1024*(e.co:ℝ) + (e.l:ℝ)*e.den)*a.den*a.den ≤
      2048*((a.co:ℝ)*e.co + (a.si:ℝ)*e.si)*((a.co:ℝ)+3*a.den) := by exact_mod_cast hn.2
  refine ⟨?_, ordered h g ho, ?_⟩
  · unfold axis V.dot
    field_simp
    linarith only [hi]
  unfold L axis V.dot
  field_simp
  linarith only [hh]

lemma front (h : a.ok = true) (hf : a.den ≤ 2*a.co) : 1/2 ≤ a.axis.x := by
  have hp := dp' h
  have he : (a.den:ℝ) ≤ 2*a.co := by exact_mod_cast hf
  rw [axis, le_div_iff₀ hp]
  linarith

end Entry
end Three.Cert

import Atlas

/-! Case 3, second limit. The Y coefficient q has minimum zero at every phase. -/
noncomputable section
namespace Three
open Set Normal

abbrev Pack := V × Chart × Normal × Normal

def boxes (X : Set Pt) (c : ℝ) : Set Pack :=
  (circle ×ˢ (atlas X ×ˢ ({a | a.Supports X c} ×ˢ {a | a.Supports X c}))) ∩
  {z | 0 ≤ z.1.dot z.2.1.1 ∧ 0 ≤ z.1.det z.2.1.1 ∧
    0 ≤ z.1.dot z.2.2.1.v ∧ z.1.det z.2.2.1.v ≤ 0 ∧
    z.1.dot z.2.2.2.v ≤ 0 ∧ 0 ≤ z.1.det z.2.2.2.v ∧
    z.2.2.1.tight z.2.1 ∧ z.2.2.2.tight z.2.1}

def exacts (X : Set Pt) (c : ℝ) : Set Pack :=
  boxes X c ∩ {z | z.2.2.1.q = 0}

namespace Sparse
variable {X : Set Pt} {s : V} {c r : ℝ}

lemma boxes_compact (h : Sparse X c) : IsCompact (boxes X c) := by
  have hn := compact_supports X c
  apply (compact_circle.prod (h.atlas_compact.prod (hn.prod hn))).inter_right
  unfold tight V.dot V.det
  simp only [ofPred_and]
  repeat' first | apply IsClosed.inter | apply isClosed_le
  all_goals fun_prop

lemma exacts_compact (h : Sparse X c) : IsCompact (exacts X c) :=
  h.boxes_compact.inter_right (isClosed_eq (by fun_prop) continuous_const)

lemma approx_box (h : Sparse X c) (hn : ¬ Paint X) (hs : s.sq = 1)
    (hr : Small r) (hc : 4*r < c) :
    ∃ z ∈ boxes X c ∩ {z | z.1 = s}, z.2.2.1.q ≤ 2*r := by
  obtain ⟨⟨x,a,b⟩,hz,e⟩ := h.first hn hs hr hc
  change x.Edge at e
  have ha : a.Supports X c := hz.1.2.1
  have hb : b.Supports X c := hz.1.2.2
  have hx : x ∈ X := hz.1.1.1
  have ht : chart x ∈ atlas X := subset_closure ⟨x,⟨hx,e⟩,rfl⟩
  have hd : 0 ≤ s.dot x.b := hz.1.1.2.2.2.1
  have he : 0 ≤ s.det x.b := hz.1.1.2.2.2.2.1
  obtain ⟨hq,hax,hbx,da,ea,db,eb⟩ := hz.2
  have hd' : 0 ≤ s.dot x.P := by
    convert div_nonneg hd e.zp.le using 1
    unfold Pt.P V.dot;ring
  have he' : 0 ≤ s.det x.P := by
    convert div_nonneg he e.zp.le using 1
    unfold Pt.P V.det;ring
  exact ⟨(s,chart x,a,b),⟨⟨⟨hs,ht,ha,hb⟩,hd',he',da,ea,db,eb,
    tight_of_edge ha hx e hax,tight_of_edge hb hx e hbx⟩,rfl⟩,hq⟩

lemma second (h : Sparse X c) (hn : ¬ Paint X) (hs : s.sq = 1) :
    ∃ z ∈ exacts X c, z.1 = s := by
  have hp := h.lo
  have hi := h.hi
  obtain ⟨z,hz,_⟩ := h.approx_box hn hs (r := c/8) ⟨by linarith, by linarith⟩ (by linarith)
  have hc : IsCompact (boxes X c ∩ {z | z.1 = s}) :=
    h.boxes_compact.inter_right (isClosed_eq continuous_fst continuous_const)
  obtain ⟨t,ht,hm⟩ := hc.exists_isMinOn (f := fun z => z.2.2.1.q) ⟨z,hz⟩ (by fun_prop)
  refine ⟨t,⟨ht.1,?_⟩,ht.2⟩
  change t.2.2.1.q = 0
  have ha : t.2.2.1.Supports X c := ht.1.1.2.2.1
  by_contra he
  have hq := ha.q0.lt_of_ne (Ne.symm he)
  let r := min (c/8) (t.2.2.1.q/4)
  have hl : r ≤ c/8 := min_le_left _ _
  have hr : r ≤ t.2.2.1.q/4 := min_le_right _ _
  obtain ⟨v,hv,h'⟩ := h.approx_box hn hs (r := r)
    ⟨lt_min (by positivity) (by positivity),by linarith⟩ (by linarith)
  have hu : t.2.2.1.q ≤ v.2.2.1.q := hm hv
  linarith

end Sparse

namespace Full
variable {X : Set Pt} {c : ℝ} {z : Pack}

lemma ypos (h : z ∈ exacts X c) (hc : 0 < c) :
    0 < z.2.2.1.v.dot z.2.1.1 := by
  have ha : z.2.2.1.Supports X c := h.1.1.2.2.1
  have ht : z.2.2.1.tight z.2.1 := h.1.2.2.2.2.2.2.2.1
  have he := ht.1
  unfold delta basic at he
  have hp : z.2.2.1.q = 0 := h.2
  linarith only [hc,ha.lower,hp,he,mul_nonneg ha.u0 (mass_range h.1.1.2.1).1]

lemma npos (h : z ∈ exacts X c) (hc : 0 < c) : 0 < N z.2.1 := by
  obtain ⟨hl,hu⟩ := mass_range h.1.1.2.1
  unfold N
  nlinarith only [V.sq_pos (ypos h hc),hl,mul_nonneg hl (sub_nonneg.mpr hu)]

lemma wpos (h : z ∈ exacts X c) (hc : 0 < c) :
    0 < z.2.2.2.v.dot z.2.1.1 := by
  have ha : z.2.2.2.Supports X c := h.1.1.2.2.2
  have ht : z.2.2.2.tight z.2.1 := h.1.2.2.2.2.2.2.2.2
  have he := ht.1
  unfold delta basic at he
  have hm := mul_nonneg ha.u0 (mass_range h.1.1.2.1).1
  rcases ha.q0.eq_or_lt with hq|hq
  · linarith only [ha.lower,hq,hc,he,hm]
  have hd : 0 < D z.2.1 * (z.2.2.2.delta z.2.1) :=
    (mul_pos hq (npos h hc)).trans_le ht.2
  have hg := pos_of_mul_pos_right hd
    (show 0 ≤ D z.2.1 by unfold D;linarith [(mass_range h.1.1.2.1).2])
  unfold delta basic at hg
  linarith only [ha.p0,hg,hm]

end Full
end Three

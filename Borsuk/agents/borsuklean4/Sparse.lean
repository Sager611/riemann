import Pack
import OSI

/-! Case 3: when τᵢ and τₖ dominate the transverse radius,
failure to paint gives an impossible full phase cover. -/
noncomputable section
namespace Three.Full
open Set Normal

def ray (z : Pack) : Ray :=
  ⟨z.2.1.1,z.2.2.1.v,z.2.2.2.v,z.2.1.2,radQ z.2.1,z.2.2.2.p,z.2.2.2.q,z.2.2.2.u⟩

variable {X : Set Pt} {c : ℝ} {z z' : Pack}

lemma hit (h : z ∈ exacts X c) (hc : 0 < c) : (ray z).Hit z.1 ∧
    0 < (ray z).Y.det (ray z).P ∧ (ray z).Y.dot (ray z).W ≤ 0 := by
  obtain ⟨p,q,i,j,k,l,_⟩ := h.1.2
  exact quadrant _ h.1.1.1 (ypos h hc) (wpos h hc) i j k l p q

lemma good (h : z ∈ exacts X c) (hc : 0 < c) : (ray z).Good 3 := by
  have ha : z.2.2.2.Supports X c := h.1.1.2.2.2
  have ht : z.2.2.2.tight z.2.1 := h.1.2.2.2.2.2.2.2.2
  have hx : z.2.1 ∈ atlas X := h.1.1.2.1
  obtain ⟨hl,hu⟩ := mass_range hx
  refine ⟨hl,hu,?_,ypos h hc,(hit h hc).2.1,(hit h hc).2.2,wpos h hc,
    ha.touch hx ht (npos h hc),ha.p0,ha.q0,ha.u0,ha.umax,ht.top (npos h hc) ha.q0⟩
  intro hm
  change z.2.1.2 < 1/2 at hm
  exact mul_div_cancel₀ _ (show D z.2.1 ≠ 0 by unfold D;linarith)

lemma rel (h : z ∈ exacts X c) (h' : z' ∈ exacts X c) (hc : 0 < c) :
    (ray z).Rel (ray z') := by
  have hy : z.2.2.1.Supports X c := h.1.1.2.2.1
  have hw : z.2.2.2.Supports X c := h.1.1.2.2.2
  have ht : z.2.2.1.tight z.2.1 := h.1.2.2.2.2.2.2.2.1
  have hx : z'.2.1 ∈ atlas X := h'.1.1.2.1
  refine ⟨?_,fun e => hw.upper_limit hx e⟩
  have eq := hy.touch h.1.1.2.1 ht (npos h hc)
  have he := hy.upper_limit hx (.inr h.2)
  have hq : z.2.2.1.q = 0 := h.2
  have hu := hy.umax
  unfold Normal.price at eq he
  rw [hq] at eq he hu
  have hp := ypos h hc
  change z.2.2.1.v.dot z'.2.1.1 ≤
    max 1 ((1+z'.2.1.2)/(1+z.2.1.2)) * (z.2.2.1.v.dot z.2.1.1)
  rcases le_total z'.2.1.2 z.2.1.2 with hm|hm
  · apply le_trans _ (le_mul_of_one_le_left hp.le (le_max_left _ _))
    linarith only [eq,he,mul_le_mul_of_nonneg_left hm hy.u0]
  apply le_trans _ (mul_le_mul_of_nonneg_right (le_max_right _ _) hp.le)
  have hlo := (mass_range h.1.1.2.1).1
  have hpos : 0 < 1 + z.2.1.2 := by linarith
  rw [div_mul_eq_mul_div, le_div_iff₀ hpos,eq]
  linarith only [mul_le_mul_of_nonneg_right he hpos.le,
    mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hu)]

lemma least (h : Sparse X c) (hne : (exacts X c).Nonempty) :
    ∃ b ∈ exacts X c, ∀ z ∈ exacts X c, (ray b).before (ray z) := by
  have cont : ContinuousOn (fun z : Pack => invR z.2.1) (exacts X c) :=
    (cd.comp (continuous_fst.comp continuous_snd)).continuousOn.div
      (cn.comp (continuous_fst.comp continuous_snd)).continuousOn
      (fun z hz => (npos hz h.lo).ne')
  obtain ⟨b,hb,hmax⟩ := h.exacts_compact.exists_isMaxOn hne cont
  refine ⟨b,hb,?_⟩
  intro z hz hm
  change z.2.1.2 < 1/2 at hm
  have hn := npos hz h.lo
  have hnb := npos hb h.lo
  have hd : 0 < D z.2.1 := by unfold D; linarith
  have hi : invR z.2.1 ≤ invR b.2.1 := hmax hz
  have he : 0 < D b.2.1 := by
    by_contra! hle
    exact not_lt.mpr (div_nonpos_of_nonpos_of_nonneg hle hnb.le) ((div_pos hd hn).trans_le hi)
  refine ⟨show b.2.1.2 < 1/2 by unfold D at he; linarith,?_⟩
  unfold invR at hi
  rw [div_le_div_iff₀ hn hnb] at hi
  change radQ _ ≤ radQ _
  unfold radQ
  rw [div_le_div_iff₀ he hd]
  linarith only [hi]

end Three.Full

namespace Three

theorem Sparse.paint {X : Set Pt} {c : ℝ} (h : Sparse X c) : Paint X := by
  by_contra hn
  obtain ⟨z,hz,_⟩ := h.second hn sq_east
  obtain ⟨b,hb,hle⟩ := Full.least h ⟨z,hz⟩
  refine no_cover osi (I := ↥(exacts X c)) (fun v => Full.ray v.val) ⟨b,hb⟩
    3 (by norm_num) (fun v => Full.good v.property h.lo)
    (fun v => hle _ v.property) (fun u v => Full.rel u.property v.property h.lo) ?_
  intro s hs
  obtain ⟨w,hw,rfl⟩ := h.second hn hs
  exact ⟨⟨w,hw⟩,(Full.hit hw h.lo).1⟩

#print axioms Sparse.paint
end Three

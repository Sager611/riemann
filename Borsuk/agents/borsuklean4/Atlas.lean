import First

/-! Compactify the edge by keeping (P,m). The inverse radius D/N remains
continuous at D = 0 once a positive supporting price excludes N = 0. -/
noncomputable section
namespace Three
open Set

abbrev Chart := V × ℝ
def chart (x : Pt) : Chart := (x.P,x.m)
def atlas (X : Set Pt) := closure (chart '' {x | x ∈ X ∧ x.Edge})

def D (t : Chart) := 1 - 2*t.2
def N (t : Chart) := 3*t.1.sq + 2*t.2 - t.2^2
def radQ (t : Chart) := N t / D t
def invR (t : Chart) := D t / N t

@[fun_prop] lemma cd : Continuous D := by unfold D; fun_prop
@[fun_prop] lemma cn : Continuous N := by unfold N; fun_prop

variable {X : Set Pt} {t : Chart} {c : ℝ} {a : Normal}

lemma atlas_closed {S : Set Chart} (hc : IsClosed S)
    (h : ∀ x ∈ X, x.Edge → chart x ∈ S) (ht : t ∈ atlas X) : t ∈ S :=
  closure_minimal (image_subset_iff.mpr (fun _ hx => h _ hx.1 hx.2)) hc ht

lemma mass_range (ht : t ∈ atlas X) : 0 ≤ t.2 ∧ t.2 ≤ 1/2 :=
  atlas_closed (S := {z | 0 ≤ z.2 ∧ z.2 ≤ 1/2})
    ((isClosed_le continuous_const continuous_snd).inter
      (isClosed_le continuous_snd continuous_const))
    (fun _ _ hx => ⟨hx.lo,hx.hi.le⟩) ht

lemma coord_bound (h : Sparse X c) {x : Pt} (hx : x ∈ X) (e : x.Edge) :
    x.P.sq ≤ (1/c)^2 := by
  have hc := h.lo
  have he : x.P.sq = (x.rad/x.Z)^2 := by
    rw [div_pow,x.rad_sq]
    unfold Pt.P V.sq V.dot;ring
  rw [he]
  apply pow_le_pow_left₀ (div_nonneg x.rad0 e.zp.le)
  rw [div_le_div_iff₀ e.zp hc]
  have h' := h.k x hx
  unfold Pt.tk at h'
  unfold Pt.Z
  linarith only [e.i0,h',e.coords.1,e.good.2.1]

lemma vector_compact (r : ℝ) (hr : 0 ≤ r) : IsCompact {v : V | v.sq ≤ r^2} := by
  let f : ℝ × ℝ → V := fun x => ⟨x.1,x.2⟩
  have hf : Continuous f := by unfold f; fun_prop
  refine ((isCompact_Icc.prod isCompact_Icc).image hf).of_isClosed_subset
    (isClosed_le V.csq continuous_const) (s := f '' (Icc (-r) r ×ˢ Icc (-r) r)) ?_
  intro u hu
  change u.x*u.x + u.y*u.y ≤ r^2 at hu
  refine ⟨(u.x,u.y),⟨⟨?_,?_⟩,⟨?_,?_⟩⟩,rfl⟩ <;> dsimp <;>
    nlinarith [sq_nonneg u.x,sq_nonneg u.y]

lemma Sparse.atlas_compact (h : Sparse X c) : IsCompact (atlas X) := by
  have hv := vector_compact (1/c) (one_div_nonneg.mpr h.lo.le)
  refine (hv.prod (isCompact_Icc (a := (0:ℝ)) (b := 1/2))).of_isClosed_subset
    isClosed_closure ?_
  apply closure_minimal _ (hv.prod isCompact_Icc).isClosed
  rintro _ ⟨x,⟨hx,e⟩,rfl⟩
  exact ⟨coord_bound h hx e,e.lo,e.hi.le⟩

namespace Normal

def basic (a : Normal) (t : Chart) := a.p + a.u*t.2
def delta (a : Normal) (t : Chart) := a.v.dot t.1 - a.basic t
def tight (a : Normal) (t : Chart) := 0 ≤ a.delta t ∧ a.q * N t ≤ D t * a.delta t

@[fun_prop] lemma cdelta {α : Type} [TopologicalSpace α] {a : α → Normal} {x : α → Chart}
    (ha : Continuous a) (hx : Continuous x) : Continuous (fun z => (a z).delta (x z)) := by
  unfold delta basic V.dot; fun_prop

lemma tight_of_edge (h : a.Supports X c) {x : Pt} (hx : x ∈ X) (e : x.Edge)
    (he : a.value x ≤ 0) : a.tight (chart x) := by
  have hv : a.delta (chart x) = a.q*x.R := by
    change a.v.dot x.P - (a.p + a.u*x.m) = _
    rw [h.eq hx e he]
    unfold price; ring
  have hn : N (chart x) = D (chart x)*x.R := e.quad.symm
  unfold tight
  rw [hv,hn]
  exact ⟨mul_nonneg h.q0 e.rp.le, by linarith⟩

lemma Supports.linear (h : a.Supports X c) (ht : t ∈ atlas X) (hq : a.q = 0) :
    a.delta t ≤ 0 := by
  apply atlas_closed (S := {z | a.delta z ≤ 0}) (isClosed_le (by fun_prop) continuous_const) _ ht
  intro x hx e
  have hd := h.dom hx e
  unfold price at hd
  rw [hq] at hd
  change a.v.dot x.P - (a.p + a.u*x.m) ≤ 0
  linarith

lemma Supports.cross (h : a.Supports X c) (ht : t ∈ atlas X) :
    D t * a.delta t ≤ a.q * N t := by
  apply atlas_closed (S := {z | D z * a.delta z ≤ a.q * N z})
    (isClosed_le (by fun_prop) (by fun_prop)) _ ht
  intro x hx e
  have hd := h.dom hx e
  unfold price at hd
  change D (chart x) * (a.v.dot x.P - (a.p + a.u*x.m)) ≤ a.q * N (chart x)
  rw [show N (chart x) = D (chart x)*x.R from e.quad.symm]
  have hn : 0 ≤ D (chart x) := sub_nonneg.mpr (by change 2*x.m ≤ 1;linarith [e.hi])
  linarith only [mul_le_mul_of_nonneg_left hd hn]

lemma Supports.upper_limit (h : a.Supports X c) (ht : t ∈ atlas X)
    (he : t.2 < 1/2 ∨ a.q = 0) : a.v.dot t.1 ≤ a.price t.2 (radQ t) := by
  suffices a.delta t ≤ a.q * radQ t by unfold delta basic at this;unfold price;linarith
  rcases he with he|he
  · have hd : 0 < D t := by unfold D; linarith
    rw [radQ, ← mul_div_assoc,le_div_iff₀ hd,mul_comm]
    exact h.cross ht
  rw [he,zero_mul]
  exact h.linear ht he

lemma tight.top (he : a.tight t) (hn : 0 < N t) (h0 : 0 ≤ a.q) (hm : t.2 = 1/2) :
    a.q = 0 := by
  have hd : D t = 0 := by unfold D; linarith
  have hh := he.2
  rw [hd,zero_mul] at hh
  exact le_antisymm (nonpos_of_mul_nonpos_left hh hn) h0

lemma Supports.touch (h : a.Supports X c) (ht : t ∈ atlas X)
    (he : a.tight t) (hn : 0 < N t) : a.v.dot t.1 = a.price t.2 (radQ t) := by
  have aux : t.2 < 1/2 ∨ a.q = 0 := (mass_range ht).2.lt_or_eq.imp_right (he.top hn h.q0)
  apply le_antisymm (h.upper_limit ht aux)
  suffices a.q * radQ t ≤ a.delta t by unfold delta basic at this;unfold price;linarith
  rcases aux with hm|hq
  · have hd : 0 < D t := by unfold D;linarith
    rw [radQ,← mul_div_assoc,div_le_iff₀ hd,mul_comm (a.delta t)]
    exact he.2
  rw [hq,zero_mul]
  exact he.1

end Normal
end Three

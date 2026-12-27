import Uniform

/-! Compact forced sets can be coloured first, together with a neighbourhood. -/
noncomputable section
namespace Three
open Set

def Margin (A : Set Pt) : Prop :=
  ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ A, ∀ y ∈ A, ε ≤ slack x y

structure SafeSet (A : Set Pt) : Prop where
  compact : IsCompact A
  safe : ∀ x ∈ A, ∀ y ∈ A, 0 < slack x y

def Block (A N : Set Pt) : Set Pt := {x | x ∈ A ∧ ∃ q ∈ N, slack x q = 0}

variable {A B C D E' N X : Set Pt}

lemma compact_block (hA : IsCompact A) (hN : IsCompact N) : IsCompact (Block A N) := by
  have hc : IsClosed {p : Pt × Pt | slack p.1 p.2 = 0} := isClosed_eq (by fun_prop) continuous_const
  have he : Block A N =
      Prod.fst '' ((A ×ˢ N) ∩ {p : Pt × Pt | slack p.1 p.2 = 0}) := by
    ext x
    constructor
    · rintro ⟨hx,q,hq,h⟩
      exact ⟨(x,q),⟨⟨hx,hq⟩,h⟩,rfl⟩
    rintro ⟨⟨x,q⟩,⟨⟨hx,hq⟩,h⟩,rfl⟩
    exact ⟨hx,q,hq,h⟩
  rw [he]
  exact ((hA.prod hN).inter_right hc).image continuous_fst

lemma SafeSet.union (a : SafeSet A) (b : SafeSet B)
    (h : ∀ x ∈ A, ∀ y ∈ B, 0 < slack x y) : SafeSet (A ∪ B) := by
  refine ⟨a.compact.union b.compact, ?_⟩
  rintro x (hx|hx) y (hy|hy)
  · exact a.safe x hx y hy
  · exact h x hx y hy
  · rw [slack_comm]; exact h y hy x hx
  exact b.safe x hx y hy

lemma SafeSet.restrict (a : SafeSet A) (b : B ⊆ A) (hb : IsCompact B) : SafeSet B :=
  ⟨hb, fun x hx y hy => a.safe x (b hx) y (b hy)⟩

lemma SafeSet.erase (a : SafeSet A) (h : IsOpen B) : SafeSet (A \ B) :=
  a.restrict sdiff_subset (a.compact.diff h)

lemma SafeSet.block (a : SafeSet A) (h : IsCompact N) : SafeSet (Block A N) :=
  a.restrict (fun _ hx => hx.1) (compact_block a.compact h)

lemma SafeSet.margin (a : SafeSet A) : Margin A := by
  rcases A.eq_empty_or_nonempty with h|⟨x,hx⟩
  · exact ⟨1,one_pos,by simp [h]⟩
  obtain ⟨⟨u,v⟩,⟨hu,hv⟩,h⟩ := (a.compact.prod a.compact).exists_isMinOn
    (f := fun p : Pt × Pt => slack p.1 p.2) ⟨(x,x),hx,hx⟩ (by fun_prop)
  exact ⟨_,a.safe _ hu _ hv, fun y hy z hz => h (a := (y,z)) ⟨hy,hz⟩⟩

lemma SafeSet.expand (a : SafeSet A) : ∃ U, IsOpen U ∧ A ⊆ U ∧ Margin U := by
  obtain ⟨ε,hε,h⟩ := a.margin
  have ho : IsOpen {p : Pt × Pt | ε/2 < slack p.1 p.2} := isOpen_lt continuous_const (by fun_prop)
  obtain ⟨u,v,hu,hv,hsu,hsv,huv⟩ := generalized_tube_lemma a.compact a.compact ho
    (fun p hp => (half_lt_self hε).trans_le (h _ hp.1 _ hp.2))
  exact ⟨u ∩ v, hu.inter hv,subset_inter hsu hsv,ε/2,half_pos hε,
    fun x hx y hy => (huv (a := (x,y)) ⟨hx.1,hy.2⟩ : ε/2 < _).le⟩

lemma paint_five (a : Margin A) (b : Margin B) (c : Margin C) (d : Margin D) (e : Margin E')
    (h : ∀ x ∈ X, x ∈ A ∨ x ∈ B ∨ x ∈ C ∨ x ∈ D ∨ x ∈ E') : Paint X := by
  classical
  let sets : Fin 5 → Set Pt := ![A,B,C,D,E']
  have hs (i : Fin 5) : Margin (sets i) := by
    fin_cases i
    · exact a
    · exact b
    · exact c
    · exact d
    · exact e
  unfold Margin at hs
  choose ε he hg using hs
  obtain ⟨i,hi⟩ := Finite.exists_min ε
  have hv (x : Pt) : ∃ i, x ∈ X → x ∈ sets i := by
    by_cases hx : x ∈ X
    · rcases h x hx with ha|hb|hc|hd|hf
      · exact ⟨0,fun _ => ha⟩
      · exact ⟨1,fun _ => hb⟩
      · exact ⟨2,fun _ => hc⟩
      · exact ⟨3,fun _ => hd⟩
      exact ⟨4,fun _ => hf⟩
    exact ⟨0,fun h => (hx h).elim⟩
  choose f hf using hv
  refine ⟨ε i,he i,f,?_⟩
  intro x hx y hy hxy
  exact (hi (f y)).trans (hg _ x (hxy ▸ hf x hx) _ (hf y hy))

end Three

namespace Three
open Set

variable {X I J K A B C D : Set Pt}

/-- A compact reserve which does not meet the unit relation to the remaining
points of an arc can take the entire remainder. -/
lemma reserve (m : Model X) (a : SafeSet A) (n : SafeSet I) (ha : A ⊆ X) (hn : I ⊆ X)
    (h : ∀ x ∈ A, x ∉ Block A I) : SafeSet (A ∪ I) := by
  apply a.union n
  intro x hx y hy
  exact lt_of_le_of_ne (m.compat x (ha hx) y (hn hy))
    (fun e => h x hx ⟨hx,y,hy,e.symm⟩)

structure Arcs (X I J K A B C D : Set Pt) : Prop where
  si : SafeSet I
  sj : SafeSet J
  sk : SafeSet K
  sa : SafeSet A
  sb : SafeSet B
  sc : SafeSet C
  sd : SafeSet D
  xi : I ⊆ X
  xj : J ⊆ X
  xk : K ⊆ X
  xa : A ⊆ X
  xb : B ⊆ X
  xd : D ⊆ X
  cover : ∀ x ∈ X, x ∈ I ∨ x ∈ J ∨ x ∈ K ∨ x ∈ A ∨ x ∈ B ∨ x ∈ C ∨ x ∈ D

theorem Arcs.peel (s : Arcs X I J K A B C D) (m : Model X)
    (h : SafeSet ((Block B K ∪ J) ∪ Block (Block A I) D)) : Paint X := by
  obtain ⟨U,hu,hU,mU⟩ := h.expand
  have b : SafeSet ((B \ U) ∪ K) := by
    apply reserve m (s.sb.erase hu) s.sk (sdiff_subset.trans s.xb) s.xk
    rintro x hx ⟨_,q,hq,he⟩
    exact hx.2 (hU (.inl (.inl ⟨hx.1,q,hq,he⟩)))
  have d : SafeSet ((Block A I \ U) ∪ D) := by
    apply reserve m ((s.sa.block s.si.compact).erase hu) s.sd
      (fun _ hx => s.xa hx.1.1) s.xd
    rintro x hx ⟨_,q,hq,he⟩
    exact hx.2 (hU (.inr ⟨hx.1,q,hq,he⟩))
  obtain ⟨V,hv,hV,mV⟩ := d.expand
  have a : SafeSet (((A \ U) \ V) ∪ I) := by
    apply reserve m ((s.sa.erase hu).erase hv) s.si (fun _ hx => s.xa hx.1.1) s.xi
    rintro x hx ⟨_,q,hq,he⟩
    exact hx.2 (hV (.inl ⟨⟨hx.1.1,q,hq,he⟩,hx.1.2⟩))
  apply paint_five mU mV a.margin b.margin s.sc.margin
  intro x hx
  rcases em (x ∈ U) with u|u
  · exact .inl u
  right
  rcases em (x ∈ V) with v|v
  · exact .inl v
  right
  rcases s.cover x hx with hi|hj|hk|ha|hb|hc|hd
  · exact .inl (.inr hi)
  · exact (u (hU (.inl (.inr hj)))).elim
  · exact .inr (.inl (.inr hk))
  · exact .inl (.inl ⟨⟨ha,u⟩,v⟩)
  · exact .inr (.inl (.inl ⟨hb,u⟩))
  · exact .inr (.inr hc)
  exact (v (hV (.inr hd))).elim

/-- All obstructions are actual unit pairs. No limiting near-pair choices. -/
theorem Arcs.force (s : Arcs X I J K A B C D) (m : Model X) (h : ¬ Paint X)
    (hJ : ∀ y ∈ Block B K, ∀ q ∈ J, slack y q ≠ 0) :
    ∃ x ∈ Block (Block A I) D, ∃ y ∈ Block B K ∪ J, slack x y = 0 := by
  by_contra! hP
  apply h
  apply s.peel m
  have r : SafeSet (Block B K ∪ J) := by
    apply (s.sb.block s.sk.compact).union s.sj
    intro x hx y hy
    exact lt_of_le_of_ne (m.compat x (s.xb hx.1) y (s.xj hy)) (hJ x hx y hy).symm
  apply r.union ((s.sa.block s.si.compact).block s.sd.compact)
  intro x hx y hy
  have mx : x ∈ X := hx.elim (fun h => s.xb h.1) (fun h => s.xj h)
  rw [slack_comm]
  exact lt_of_le_of_ne (m.compat _ (s.xa hy.1.1) x mx) (hP y hy x hx).symm

end Three

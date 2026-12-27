import Finite
import Mathlib.Topology.Sets.VietorisTopology
import Mathlib.Topology.Order.Compact

/-! Compact slack models. Contacts are allowed, not required. -/
noncomputable section
namespace Three
open Set TopologicalSpace

def V.pair (v : V) := (v.x,v.y)
instance : TopologicalSpace V := induced V.pair inferInstance
lemma V.pair_cont : Continuous V.pair := continuous_induced_dom
instance : T2Space V := T2Space.of_injective_continuous
  (f := V.pair) (by rintro ⟨x,y⟩ ⟨x',y'⟩ h; simpa [V.pair] using h) V.pair_cont
@[fun_prop] lemma V.cx : Continuous V.x := V.pair_cont.fst
@[fun_prop] lemma V.cy : Continuous V.y := V.pair_cont.snd

variable {α : Type} [TopologicalSpace α]
@[fun_prop] lemma V.cmk {x y : α → ℝ} (hx : Continuous x) (hy : Continuous y) :
    Continuous (fun t => V.mk (x t) (y t)) :=
  continuous_induced_rng.mpr (hx.prodMk hy)

def Pt.tuple (x : Pt) := (x.i,x.j,x.k,x.d,x.b)
instance : TopologicalSpace Pt := induced Pt.tuple inferInstance
lemma Pt.tuple_cont : Continuous Pt.tuple := continuous_induced_dom
instance : T2Space Pt := T2Space.of_injective_continuous
  (f := Pt.tuple) (by rintro ⟨a,b,c,d,e⟩ ⟨f,g,h,i,j⟩ hh; simpa [Pt.tuple] using hh) Pt.tuple_cont
@[fun_prop] lemma Pt.ci : Continuous Pt.i := Pt.tuple_cont.fst
@[fun_prop] lemma Pt.cj : Continuous Pt.j := Pt.tuple_cont.snd.fst
@[fun_prop] lemma Pt.ck : Continuous Pt.k := Pt.tuple_cont.snd.snd.fst
@[fun_prop] lemma Pt.cd : Continuous Pt.d := Pt.tuple_cont.snd.snd.snd.fst
@[fun_prop] lemma Pt.cb : Continuous Pt.b := Pt.tuple_cont.snd.snd.snd.snd

@[fun_prop] lemma Pt.cmk {i j k d : α → ℝ} {b : α → V}
    (hi : Continuous i) (hj : Continuous j) (hk : Continuous k) (hd : Continuous d)
    (hb : Continuous b) : Continuous (fun t => Pt.mk (i t) (j t) (k t) (d t) (b t)) :=
  continuous_induced_rng.mpr (hi.prodMk (hj.prodMk (hk.prodMk (hd.prodMk hb))))

@[fun_prop] lemma cslack {x y : α → Pt} (hx : Continuous x) (hy : Continuous y) :
    Continuous (fun a => slack (x a) (y a)) := by unfold slack V.dot; fun_prop

lemma closed_good : IsClosed {x : Pt | x.good} := by
  unfold Pt.good
  simp only [ofPred_and]
  repeat' first | apply IsClosed.inter | apply isClosed_le | apply isClosed_eq
  all_goals fun_prop

lemma Pt.sq_bound {x : Pt} (g : x.good) :
    x.i ^ 2 + x.j ^ 2 + x.k ^ 2 ≤ 1 + x.d ^ 2 / 3 := by
  have h := g.2.2.2.2.2.2
  unfold slack at h
  have hb : 0 ≤ x.b.dot x.b := add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)
  linarith

lemma Pt.bounds {x : Pt} (g : x.good) : x.i ≤ 1 ∧ x.j ≤ 1 ∧ x.k ≤ 1 ∧ x.b.sq ≤ 1 := by
  obtain ⟨_,_,_,hd,hd',hs,hq⟩ := g
  have aux (a b c : ℝ) (s : a+b+c = 1+x.d)
      (q : 3*(a*a+b*b+c*c) + 2*x.b.sq - x.d*x.d = 3) : a ≤ 1 := by
    by_contra! h
    have hh : 0 ≤ x.b.sq := add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)
    have h' : c = 1 + x.d - a - b := by linarith
    rw [h'] at q
    linarith only [q, hh, sq_nonneg (2*b - (1+x.d-a)), sq_nonneg (a-1), sq_nonneg x.d,
      mul_pos (sub_pos.mpr h) (show 0 < 2-x.d by linarith)]
  unfold slack at hq
  refine ⟨aux _ _ _ hs hq, aux x.j x.k x.i (by linarith) ?_,
    aux x.k x.i x.j (by linarith) ?_, ?_⟩
  · unfold V.sq; linarith
  · unfold V.sq; linarith
  unfold V.sq
  linarith only [hq, hd, congrArg (fun z : ℝ => z^2) hs, sq_nonneg (x.i-x.j),
    sq_nonneg (x.j-x.k), sq_nonneg (x.k-x.i)]

lemma compact_good : IsCompact {x : Pt | x.good} := by
  let f : (Fin 6 → ℝ) → Pt := fun v => ⟨v 0, v 1, v 2, v 3, ⟨v 4, v 5⟩⟩
  have hf : Continuous f := by unfold f; fun_prop
  refine (isCompact_Icc.image hf).of_isClosed_subset closed_good
    (s := f '' Icc (fun _ => -1) (fun _ => 1)) ?_
  intro x hx
  obtain ⟨hi,hj,hk,hb⟩ := Pt.bounds hx
  change x.good at hx
  obtain ⟨ai,aj,ak,ad,bd,_⟩ := hx
  unfold V.sq V.dot at hb
  have h₁ := sq_nonneg x.b.x
  have h₂ := sq_nonneg x.b.y
  refine ⟨![x.i,x.j,x.k,x.d,x.b.x,x.b.y], ⟨?_,?_⟩, rfl⟩
  all_goals intro n; fin_cases n <;> simp <;> nlinarith

structure Model (X : Set Pt) : Prop where
  compact : IsCompact X
  good : ∀ x ∈ X, Pt.good x
  compat : ∀ x ∈ X, ∀ y ∈ X, 0 ≤ slack x y

def Cohort : Set (Compacts Pt) := {K | Model K}

lemma compact_cohort : IsCompact Cohort := by
  have hs : IsClosed {p : Pt × Pt | 0 ≤ slack p.1 p.2} := isClosed_le continuous_const (by fun_prop)
  have he : Cohort = {K : Compacts Pt | ↑K ⊆ {x : Pt | x.good}} ∩
      {K : Compacts Pt | ↑(K ×ˢ K) ⊆ {p : Pt × Pt | 0 ≤ slack p.1 p.2}} := by
    ext K
    exact ⟨fun h => ⟨fun x hx => h.good x hx, fun p hp => h.compat _ hp.1 _ hp.2⟩,
      fun h => ⟨K.isCompact, fun _ hx => h.1 hx, fun x hx y hy => (show ↑(K ×ˢ K) ⊆ {p : Pt × Pt | 0 ≤ slack p.1 p.2} from h.2) (a := (x,y)) ⟨hx,hy⟩⟩⟩
  rw [he]
  exact (Compacts.isCompact_subsets_of_isCompact compact_good).inter_right
    ((Compacts.isClosed_subsets_of_isClosed hs).preimage
      (Compacts.continuous_prod.comp (continuous_id.prodMk continuous_id)))

end Three

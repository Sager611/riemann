import Mathlib.Geometry.Euclidean.Volume.Measure
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.ContDiff.WithLp
import Mathlib.Analysis.Quaternion
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

set_option autoImplicit false

open Set Metric MeasureTheory
open scoped NNReal ENNReal BigOperators Quaternion

namespace Open5NullImage

abbrev E := EuclideanSpace ℝ (Fin 4)
abbrev S : Set E := sphere 0 1

theorem unitSphere_null : volume S = 0 :=
  Measure.addHaar_sphere (volume : Measure E) 0 1

/-- No measurability of the set, nor regularity off the set. -/
theorem volume_image_null {s : Set E} {f : E → E} {L : ℝ≥0}
    (hf : LipschitzOnWith L f s) (hs : volume s = 0) : volume (f '' s) = 0 := by
  let μ : Measure E := μH[Module.finrank ℝ E]
  have h₁ : μ ≪ (volume : Measure E) := Measure.absolutelyContinuous_isAddHaarMeasure μ volume
  have h₂ : (volume : Measure E) ≪ μ := Measure.absolutelyContinuous_isAddHaarMeasure volume μ
  have h : μ (f '' s) ≤ (L : ℝ≥0∞) ^ (Module.finrank ℝ E : ℝ) * μ s :=
    hf.hausdorffMeasure_image_le (by positivity)
  exact h₂ (nonpos_iff_eq_zero.mp (by simpa only [h₁ hs, mul_zero] using h))

theorem sphere_image_null {s : Set E} (hs : s ⊆ S) {f : E → E} {L : ℝ≥0}
    (hf : LipschitzOnWith L f s) : volume (f '' s) = 0 :=
  volume_image_null hf (measure_mono_null hs unitSphere_null)

/-- A total function with prescribed values on the subtype; no extension estimate. -/
noncomputable def fill {s : Set E} {F : Type*} [Zero F] (f : s → F) (x : E) : F := by
  classical
  exact if hx : x ∈ s then f ⟨x, hx⟩ else 0

@[simp] theorem fill_coe {s : Set E} {F : Type*} [Zero F] (f : s → F) (x : s) :
    fill f x = f x := by classical simp [fill, x.property]

theorem lipschitzOn_fill {s : Set E} {F : Type*} [Zero F] [PseudoMetricSpace F]
    {f : s → F} {t : Set s} {L : ℝ≥0} (hf : LipschitzOnWith L f t) :
    LipschitzOnWith L (fill f) (Subtype.val '' t) := by
  rintro _ ⟨x, hx, rfl⟩ _ ⟨y, hy, rfl⟩
  change edist (fill f (x : E)) (fill f (y : E)) ≤ (L : ℝ≥0∞) * edist x y
  simpa only [fill_coe] using hf hx hy

theorem subtype_image_null {s : Set E} {t : Set s} {f : s → E} {L : ℝ≥0}
    (hs : s ⊆ S) (hf : LipschitzOnWith L f t) : volume (f '' t) = 0 := by
  have he : fill f '' (Subtype.val '' t) = f '' t := by
    rw [Set.image_image]
    simp only [fill_coe]
  rw [← he]
  exact sphere_image_null (by rintro _ ⟨x, _, rfl⟩; exact hs x.property) (lipschitzOn_fill hf)

theorem exists_outside_countable_images {ι : Type*} [Countable ι] {U : Set E}
    (hU : IsOpen U) (hne : U.Nonempty) (s : ι → Set E) (f : ι → E → E)
    (hs : ∀ i, s i ⊆ S) (hf : ∀ i, ∃ L, LipschitzOnWith L (f i) (s i)) :
    ∃ a ∈ U, a ∉ ⋃ i, f i '' s i := by
  have h₀ : volume (⋃ i, f i '' s i) = 0 :=
    measure_iUnion_null fun i => let ⟨_, hi⟩ := hf i; sphere_image_null (hs i) hi
  by_contra! h
  exact (hU.measure_pos (μ := volume) hne).ne'
    (measure_mono_null (fun a ha => h a ha) h₀)

/-- Dropping the sphere constraint is invalid, even for the identity. -/
theorem closedBall_identity_not_null :
    volume (id '' closedBall (0 : E) 1) ≠ 0 := by
  rw [Set.image_id]
  exact (measure_closedBall_pos (volume : Measure E) 0 zero_lt_one).ne'

/-- The ordered endpoint estimate, with the same two crossed-chord inputs as the extension. -/
private theorem endpoint_dist_le {x y x' y' : E}
    (hu : dist x y = 1) (hv : dist x' y' = 1)
    (hcross₁ : dist x y' ≤ 1) (hcross₂ : dist x' y ≤ 1) :
    dist x x' ≤ dist (x - y) (x' - y') := by
  simp only [dist_eq_norm] at hu hv hcross₁ hcross₂ ⊢
  let w := x - x'
  let u := x - y
  let v := x' - y'
  change ‖w‖ ≤ ‖u - v‖
  change ‖u‖ = 1 at hu
  change ‖v‖ = 1 at hv
  have he₁ : w + v = x - y' := by dsimp [w, v]; abel
  have he₂ : u - w = x' - y := by dsimp [u, w]; abel
  have h₁ : ‖w + v‖ ^ 2 ≤ 1 := by
    rw [he₁]
    simpa using pow_le_pow_left₀ (norm_nonneg _) hcross₁ 2
  have h₂ : ‖u - w‖ ^ 2 ≤ 1 := by
    rw [he₂]
    simpa using pow_le_pow_left₀ (norm_nonneg _) hcross₂ 2
  rw [norm_add_sq_real, hv, real_inner_comm v w] at h₁
  rw [norm_sub_sq_real, hu] at h₂
  have h : ‖w‖ ^ 2 ≤ inner ℝ (u - v) w := by rw [inner_sub_left]; linarith
  by_contra! hbad
  have hp := mul_pos (lt_of_le_of_lt (norm_nonneg (u - v)) hbad) (sub_pos.mpr hbad)
  nlinarith [h.trans (real_inner_le_norm (u - v) w)]

def edges (K : Set E) : Set (E × E) := (K ×ˢ K) ∩ {e | dist e.1 e.2 = 1}

def directions (K : Set E) : Set E := (fun e : E × E => e.1 - e.2) '' edges K

theorem directions_compact {K : Set E} (hK : IsCompact K) : IsCompact (directions K) := by
  have hc : IsCompact (edges K) := (hK.prod hK).inter_right
    (isClosed_eq (continuous_fst.dist continuous_snd) continuous_const)
  exact hc.image (continuous_fst.sub continuous_snd)

theorem directions_subset_sphere (K : Set E) : directions K ⊆ S := by
  rintro _ ⟨⟨x, y⟩, ⟨_, hxy⟩, rfl⟩
  change dist x y = 1 at hxy
  simpa only [mem_sphere, dist_zero_right, ← dist_eq_norm] using hxy

noncomputable def edgeOf {K : Set E} (u : directions K) : E × E := Classical.choose u.property

theorem edgeOf_spec {K : Set E} (u : directions K) :
    edgeOf u ∈ edges K ∧ (edgeOf u).1 - (edgeOf u).2 = u :=
  Classical.choose_spec u.property

noncomputable def endpoint (K : Set E) : E → E :=
  fill (fun u : directions K => (edgeOf u).1)

theorem endpoint_lipschitz {K : Set E} (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) :
    LipschitzOnWith 1 (endpoint K) (directions K) := by
  apply LipschitzOnWith.of_dist_le_mul
  intro u hu v hv
  let a : directions K := ⟨u, hu⟩
  let b : directions K := ⟨v, hv⟩
  have ha := edgeOf_spec a
  have hb := edgeOf_spec b
  have h := endpoint_dist_le ha.1.2 hb.1.2
    (hle _ ha.1.1.1 _ hb.1.1.2) (hle _ hb.1.1.1 _ ha.1.1.2)
  rw [ha.2, hb.2] at h
  simpa only [endpoint, ← show (a : E) = u from rfl, ← show (b : E) = v from rfl,
    fill_coe, NNReal.coe_one, one_mul] using h

/-- The entire closed branch core is in the image of the ordered endpoint map. -/
theorem branchClosure_subset_endpoint_image {K B : Set E} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1)
    (hB : ∀ x ∈ B, x ∈ K ∧ ∃ y ∈ K, dist x y = 1) :
    closure B ⊆ endpoint K '' directions K := by
  refine closure_minimal ?_ ((directions_compact hK).image_of_continuousOn
    (endpoint_lipschitz hle).continuousOn).isClosed
  intro x hx
  obtain ⟨hxK, y, hyK, hxy⟩ := hB x hx
  let u : directions K := ⟨x - y, ⟨(x, y), ⟨⟨hxK, hyK⟩, hxy⟩, rfl⟩⟩
  have hu := edgeOf_spec u
  have h := endpoint_dist_le hu.1.2 hxy (hle _ hu.1.1.1 _ hyK) (hle _ hxK _ hu.1.1.2)
  rw [hu.2, show (u : E) = x - y from rfl, dist_self] at h
  exact ⟨(u : E), u.property, by
    change fill (fun u : directions K => (edgeOf u).1) (u : E) = x
    rw [fill_coe]
    exact dist_eq_zero.mp (le_antisymm h dist_nonneg)⟩

private theorem exists_outside_null {U bad : Set E} (hU : IsOpen U) (hne : U.Nonempty)
    (hbad : volume bad = 0) : ∃ a ∈ U, a ∉ bad := by
  by_contra! h
  exact (hU.measure_pos (μ := volume) hne).ne' (measure_mono_null h hbad)

private theorem compact_restrict_preimage {X Y : Type*} [TopologicalSpace X] [TopologicalSpace Y]
    {s : Set X} {t : Set Y} {f : X → Y} (hs : IsCompact s) (ht : IsClosed t)
    (hf : ContinuousOn f s) : IsCompact (s ∩ f ⁻¹' t) := by
  let : CompactSpace s := isCompact_iff_compactSpace.mp hs
  have hc : Continuous (s.domRestrict f) := continuousOn_iff_continuous_domRestrict.mp hf
  have he : Subtype.val '' ((s.domRestrict f) ⁻¹' t) = s ∩ f ⁻¹' t := by
    ext x
    constructor
    · rintro ⟨y, hy, rfl⟩
      exact ⟨y.property, hy⟩
    · rintro ⟨hx, hfx⟩
      exact ⟨⟨x, hx⟩, hfx, rfl⟩
  rw [← he]
  exact (ht.preimage hc).isCompact.image continuous_subtype_val

private theorem compact_lipschitz_comp {X Y Z : Type*} [PseudoMetricSpace X]
    [PseudoMetricSpace Y] [PseudoMetricSpace Z] {s : Set X} {t : Set Y}
    {f : X → Y} {g : Y → Z} {L : ℝ≥0} (hs : IsCompact s) (hf : LipschitzOnWith L f s)
    (hg : LocallyLipschitzOn t g) (ht : MapsTo f s t) :
    ∃ C, LipschitzOnWith C (g ∘ f) s := by
  obtain ⟨C, hC⟩ := (hg.mono (image_subset_iff.mpr ht)).exists_lipschitzOnWith_of_compact
    (hs.image_of_continuousOn hf.continuousOn)
  exact ⟨C * L, hC.comp hf (fun _ hx => mem_image_of_mem f hx)⟩

/-- Compose on the preimage. This uses no volume assumption on the intermediate sites. -/
theorem ordered_image_null {D B : Set E} (hD : D ⊆ S) {p r : E → E} {L C : ℝ≥0}
    (hp : LipschitzOnWith L p D) (hr : LipschitzOnWith C r B) (hB : B ⊆ p '' D) :
    volume (r '' B) = 0 := by
  let T := D ∩ p ⁻¹' B
  have he : (r ∘ p) '' T = r '' B := by
    ext y
    constructor
    · rintro ⟨u, hu, rfl⟩
      exact ⟨p u, hu.2, rfl⟩
    · rintro ⟨x, hx, rfl⟩
      obtain ⟨u, hu, rfl⟩ := hB hx
      exact ⟨u, ⟨hu, hx⟩, rfl⟩
  rw [← he]
  exact sphere_image_null (fun _ hx => hD hx.1) (hr.comp (hp.mono inter_subset_left)
    (fun _ hx => hx.2))

abbrev Scores := Fin 5 → ℝ

def branch (K : Set E) : Set E :=
  {x | x ∈ K ∧ ∃ y ∈ K, ∃ z ∈ K, dist x y = 1 ∧ dist x z = 1 ∧ y ≠ z}

def ratioSites (B : Set E) (h : E → Scores) : Set E :=
  B ∩ h ⁻¹' (univ.pi fun _ => Ici (1 / 2 : ℝ))

noncomputable def ratios (b : Scores) : E :=
  WithLp.toLp 2 fun i : Fin 4 => b (Fin.last 4) / b i.castSucc

theorem ratios_lipschitz {B : Set E} (hB : IsCompact B) {h : E → Scores} {L : ℝ≥0}
    (hh : LipschitzOnWith L h B) :
    ∃ C, LipschitzOnWith C (ratios ∘ h) (ratioSites B h) := by
  let P : Set Scores := univ.pi fun _ => Ioi (0 : ℝ)
  have hc : Convex ℝ P := convex_pi fun _ _ => convex_Ioi 0
  have hd : ContDiffOn ℝ 1 ratios P := by
    refine contDiffOn_piLp' 2 (fun i => ?_)
    exact (contDiff_apply ℝ ℝ (Fin.last 4)).contDiffOn.div (contDiff_apply ℝ ℝ i.castSucc).contDiffOn
      fun b hb => (show 0 < b i.castSucc from hb _ (mem_univ _)).ne'
  apply compact_lipschitz_comp (t := P)
    (compact_restrict_preimage hB (isClosed_set_pi fun _ _ => isClosed_Ici) hh.continuousOn)
    (hh.mono inter_subset_left) (hd.locallyLipschitzOn hc)
  exact fun _ hx i _ => (by norm_num : (0 : ℝ) < 1 / 2).trans_le (hx.2 i (mem_univ i))

def weightBox : Set E := ⋂ i : Fin 4, (fun w : E => w i) ⁻¹' Ioo 1 2

theorem weightBox_open : IsOpen weightBox :=
  isOpen_iInter_of_finite fun i => isOpen_Ioo.preimage (EuclideanSpace.proj i).continuous

theorem weightBox_nonempty : weightBox.Nonempty := by
  refine ⟨WithLp.toLp 2 (fun _ : Fin 4 => (3 / 2 : ℝ)), mem_iInter.mpr (fun i => ?_)⟩
  change (3 / 2 : ℝ) ∈ Ioo 1 2
  norm_num [mem_Ioo]

def weights (a : E) : Scores := Fin.snoc (fun i => a i) 1

/-- One joint choice, with the fifth weight fixed at 1. -/
theorem exists_branch_weights {K : Set E} (hK : IsCompact K)
    (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) {h : E → Scores} {L : ℝ≥0}
    (hh : LipschitzOnWith L h (closure (branch K)))
    (hcover : ∀ x ∈ closure (branch K), ∃ i, h x i = 1) :
    ∃ a ∈ weightBox, ∀ x ∈ closure (branch K), ¬ ∃ c : ℝ, ∀ i, weights a i * h x i = c := by
  have hB := branchClosure_subset_endpoint_image hK hle (B := branch K) (by
    rintro x ⟨hx, y, hy, z, _, hxy, _, _⟩
    exact ⟨hx, y, hy, hxy⟩)
  have hc := ((directions_compact hK).image_of_continuousOn
    (endpoint_lipschitz hle).continuousOn).of_isClosed_subset isClosed_closure hB
  obtain ⟨_, hr⟩ := ratios_lipschitz hc hh
  have hn := ordered_image_null (directions_subset_sphere K) (endpoint_lipschitz hle) hr
    (inter_subset_left.trans hB)
  obtain ⟨a, ha, habad⟩ := exists_outside_null weightBox_open weightBox_nonempty hn
  refine ⟨a, ha, fun x hx ⟨c, he⟩ => habad ?_⟩
  have hbounds (i : Fin 5) : 1 ≤ weights a i ∧ weights a i ≤ 2 := by
    refine Fin.lastCases ?_ (fun j => ?_) i
    · simp only [weights, Fin.snoc_last]; norm_num
    · have hj : a j ∈ Ioo (1 : ℝ) 2 := mem_iInter.mp ha j
      simpa only [weights, Fin.snoc_castSucc] using And.intro hj.1.le hj.2.le
  obtain ⟨j, hj⟩ := hcover x hx
  have hc₁ : 1 ≤ c := by rw [← he j, hj, mul_one]; exact (hbounds j).1
  have hp (i : Fin 5) : (1 / 2 : ℝ) ≤ h x i := by
    by_contra! hi
    have h₁ := mul_lt_mul_of_pos_left hi (zero_lt_one.trans_le (hbounds i).1)
    have h₂ := mul_le_mul_of_nonneg_right (hbounds i).2 (by norm_num : (0 : ℝ) ≤ 1 / 2)
    linarith [he i]
  refine ⟨x, ⟨hx, fun i _ => hp i⟩, ?_⟩
  ext i
  change h x (Fin.last 4) / h x i.castSucc = a i
  apply (div_eq_iff (by linarith [hp i.castSucc])).2
  simpa only [weights, Fin.snoc_castSucc, Fin.snoc_last, one_mul] using
    (he (Fin.last 4)).trans (he i.castSucc).symm

def meanZero : Submodule ℝ Scores where
  carrier := {a | ∑ i, a i = 0}
  zero_mem' := by simp
  add_mem' := by
    intro a b ha hb
    change (∑ i, (a i + b i)) = 0
    rw [Finset.sum_add_distrib, show ∑ i, a i = 0 from ha, show ∑ i, b i = 0 from hb, add_zero]
  smul_mem' := by
    intro c a ha
    change (∑ i, c * a i) = 0
    rw [← Finset.mul_sum, show ∑ i, a i = 0 from ha, mul_zero]

noncomputable def liftScores (a : E) : meanZero :=
  ⟨Fin.snoc (fun i => a i) (-∑ i, a i), by
    change (∑ i, Fin.snoc (fun j => a j) (-∑ j, a j) i) = 0
    rw [Fin.sum_univ_castSucc]
    simp only [Fin.snoc_castSucc, Fin.snoc_last, add_neg_cancel]⟩

/-- Explicit coordinates, with the last coordinate minus the sum of the first four. -/
noncomputable def meanZeroLinearCoordinates : E ≃ₗ[ℝ] meanZero where
  toFun := liftScores
  invFun a := WithLp.toLp 2 fun i => a.val i.castSucc
  left_inv a := by ext i; simp [liftScores]
  right_inv a := by
    apply Subtype.ext
    funext i
    refine Fin.lastCases ?_ (fun j => ?_) i
    · have ha : (∑ j, a.val j) = 0 := a.property
      rw [Fin.sum_univ_castSucc] at ha
      change (liftScores (WithLp.toLp 2 fun j => a.val j.castSucc)).val (Fin.last 4) =
        a.val (Fin.last 4)
      simp only [liftScores, Fin.snoc_last]
      linarith
    · simp [liftScores]
  map_add' a b := by
    apply Subtype.ext
    funext i
    refine Fin.lastCases ?_ (fun j => ?_) i
    · change (liftScores (a + b)).val (Fin.last 4) =
        (liftScores a).val (Fin.last 4) + (liftScores b).val (Fin.last 4)
      simp only [liftScores, Fin.snoc_last, PiLp.add_apply, Finset.sum_add_distrib]
      abel
    · simp [liftScores]
  map_smul' c a := by
    apply Subtype.ext
    funext i
    refine Fin.lastCases ?_ (fun j => ?_) i
    · change (liftScores (c • a)).val (Fin.last 4) = c * (liftScores a).val (Fin.last 4)
      simp only [liftScores, Fin.snoc_last, PiLp.smul_apply, smul_eq_mul, ← Finset.mul_sum, mul_neg]
    · simp [liftScores]

noncomputable def meanZeroCoordinates : E ≃L[ℝ] meanZero :=
  meanZeroLinearCoordinates.toContinuousLinearEquiv

private noncomputable abbrev τ : ℍ ≃ₗᵢ[ℝ] E := Quaternion.linearIsometryEquivTuple

private noncomputable def act (q : ℍ) : E →ₗ[ℝ] E :=
  τ.toLinearEquiv.toLinearMap.comp ((LinearMap.mul ℝ ℍ q).comp τ.symm.toLinearEquiv.toLinearMap)

noncomputable def rotate (u : E) : E →ₗ[ℝ] E := act (τ.symm u)

noncomputable def unrotate (u : E) : E →ₗ[ℝ] E := act (star (τ.symm u))

theorem rotate_norm {u : E} (hu : u ∈ S) (a : E) : ‖rotate u a‖ = ‖a‖ := by
  have hq : ‖τ.symm u‖ = 1 := by simpa only [τ.symm.norm_map, mem_sphere, dist_zero_right] using hu
  change ‖τ (τ.symm u * τ.symm a)‖ = ‖a‖
  rw [τ.norm_map, norm_mul, hq, one_mul, τ.symm.norm_map]

theorem unrotate_rotate {u : E} (hu : u ∈ S) (a : E) : unrotate u (rotate u a) = a := by
  have hu' : ‖u‖ = 1 := by simpa only [mem_sphere, dist_zero_right] using hu
  have hq : Quaternion.normSq (τ.symm u) = 1 := by
    rw [Quaternion.normSq_eq_norm_mul_self, τ.symm.norm_map, hu', mul_one]
  change τ (star (τ.symm u) * τ.symm (τ (τ.symm u * τ.symm a))) = a
  rw [τ.symm_apply_apply, ← mul_assoc, Quaternion.star_mul_self, hq, Quaternion.coe_one,
    one_mul, τ.apply_symm_apply]

private theorem unrotate_contDiff : ContDiff ℝ 1 (fun z : E × E => unrotate z.1 z.2) := by
  let e := τ.toContinuousLinearEquiv
  let starQ : ℍ →ₗ[ℝ] ℍ :=
    { toFun := star, map_add' := star_add, map_smul' := Quaternion.star_smul }
  have h₁ : ContDiff ℝ 1 (fun z : E × E => star (τ.symm z.1)) :=
    starQ.toContinuousLinearMap.contDiff.comp (e.symm.contDiff.comp contDiff_fst)
  have h₂ : ContDiff ℝ 1 (fun z : E × E => τ.symm z.2) :=
    e.symm.contDiff.comp contDiff_snd
  exact e.contDiff.comp (h₁.mul h₂)

def cutoffStratum (D : Set E) (χ : E → ℝ) (n : ℕ) : Set E :=
  D ∩ χ ⁻¹' Ici (1 / ((n : ℝ) + 1))

theorem cutoff_compact {D : Set E} (hD : IsCompact D) {χ : E → ℝ}
    (hχ : ContinuousOn χ D) (n : ℕ) : IsCompact (cutoffStratum D χ n) :=
  compact_restrict_preimage hD isClosed_Ici hχ

private theorem quotient_lipschitz {D : Set E} {F : E → E} {χ : E → ℝ} {M L : ℝ≥0}
    (hD : IsCompact D) (hF : LipschitzOnWith M F D) (hχ : LipschitzOnWith L χ D)
    (hpos : ∀ x ∈ D, 0 < χ x) :
    ∃ C, LipschitzOnWith C (fun u => (χ u)⁻¹ • F u) D := by
  let T : Set (E × ℝ) := univ ×ˢ Ioi 0
  let g : E × ℝ → E := fun z => z.2⁻¹ • z.1
  let f : E → E × ℝ := fun u => (F u, χ u)
  have hconv : Convex ℝ T := convex_univ.prod (convex_Ioi 0)
  have h₁ : ContDiffOn ℝ 1 (Prod.snd : E × ℝ → ℝ) T := contDiff_snd.contDiffOn
  have h₂ : ContDiffOn ℝ 1 (Prod.fst : E × ℝ → E) T := contDiff_fst.contDiffOn
  have hd : ContDiffOn ℝ 1 g T :=
    (h₁.inv (fun p hp => (show 0 < p.2 from hp.2).ne')).smul h₂
  have hl : LocallyLipschitzOn T g := hd.locallyLipschitzOn hconv
  have hm : MapsTo f D T := fun x hx => ⟨mem_univ _, hpos x hx⟩
  have hf : LipschitzOnWith (max M L) f D := hF.prodMk hχ
  change ∃ C, LipschitzOnWith C (g ∘ f) D
  exact compact_lipschitz_comp hD hf hl hm

noncomputable def forbidden (G : E → meanZero) (χ : E → ℝ) (u : E) : E :=
  (χ u)⁻¹ • (-unrotate u (meanZeroCoordinates.symm (G u)))

theorem forbidden_lipschitz {D : Set E} (hD : IsCompact D) {G : E → meanZero} {χ : E → ℝ}
    {M L : ℝ≥0} (hG : LipschitzOnWith M G D) (hχ : LipschitzOnWith L χ D) (n : ℕ) :
    ∃ C, LipschitzOnWith C (forbidden G χ) (cutoffStratum D χ n) := by
  let b : E → E := fun u => meanZeroCoordinates.symm (G u)
  have hb : LipschitzOnWith _ b D :=
    meanZeroCoordinates.symm.toContinuousLinearMap.lipschitzWith.comp_lipschitzOnWith hG
  have hf : LipschitzOnWith _ (fun u : E => (u, b u)) D :=
    (LipschitzWith.id : LipschitzWith 1 (id : E → E)).lipschitzOnWith.prodMk hb
  obtain ⟨_, hn⟩ := compact_lipschitz_comp (t := univ) hD hf
    unrotate_contDiff.neg.locallyLipschitz.locallyLipschitzOn (mapsTo_univ _ _)
  have hsub : cutoffStratum D χ n ⊆ D := inter_subset_left
  exact quotient_lipschitz (cutoff_compact hD hχ.continuousOn n) (hn.mono hsub) (hχ.mono hsub)
    (fun _ hx => (by positivity : 0 < 1 / ((n : ℝ) + 1)).trans_le hx.2)

noncomputable def perturb (G : E → meanZero) (χ : E → ℝ) (a u : E) : meanZero :=
  G u + χ u • meanZeroCoordinates (rotate u a)

/-- One parameter works on all positive-cutoff strata; the zero-cutoff field is fixed. -/
theorem exists_perturbation {D U : Set E} (hD : IsCompact D) (hS : D ⊆ S)
    (hU : IsOpen U) (hne : U.Nonempty) {G : E → meanZero} {χ : E → ℝ} {M L : ℝ≥0}
    (hG : LipschitzOnWith M G D) (hχ : LipschitzOnWith L χ D)
    (hp : ∀ u ∈ D, 0 ≤ χ u) (hzero : ∀ u ∈ D, χ u = 0 → G u ≠ 0) :
    ∃ a ∈ U, (∀ u ∈ D, perturb G χ a u ≠ 0) ∧ ∀ u, χ u = 0 → perturb G χ a u = G u := by
  obtain ⟨a, ha, havoid⟩ := exists_outside_countable_images hU hne (cutoffStratum D χ)
    (fun _ => forbidden G χ) (fun _ _ hu => hS hu.1) (forbidden_lipschitz hD hG hχ)
  have hfix (u : E) (h : χ u = 0) : perturb G χ a u = G u := by simp [perturb, h]
  refine ⟨a, ha, ?_, hfix⟩
  intro u hu hbad
  rcases (hp u hu).eq_or_lt with h₀ | hpos
  · exact hzero u hu h₀.symm ((hfix u h₀.symm).symm.trans hbad)
  · obtain ⟨n, hn⟩ := exists_nat_one_div_lt hpos
    have hs : u ∈ cutoffStratum D χ n := ⟨hu, hn.le⟩
    have he := congrArg (fun v : meanZero => unrotate u (meanZeroCoordinates.symm v)) hbad
    have he' : unrotate u (meanZeroCoordinates.symm (G u)) + χ u • a = 0 := by
      simpa only [perturb, map_add, map_smul, map_zero, ContinuousLinearEquiv.symm_apply_apply,
        unrotate_rotate (hS hu)] using he
    have hmul : χ u • a = -unrotate u (meanZeroCoordinates.symm (G u)) :=
      eq_neg_iff_add_eq_zero.mpr (by simpa only [add_comm] using he')
    apply havoid (mem_iUnion.mpr ⟨n, u, hs, ?_⟩)
    rw [forbidden, ← hmul, smul_smul, inv_mul_cancel₀ hpos.ne', one_smul]

theorem allMaxLabels_unchanged {G : E → meanZero} {χ : E → ℝ} {a u : E}
    (h : χ u = 0) (i : Fin 5) :
    (∀ j : Fin 5, (perturb G χ a u).val j ≤ (perturb G χ a u).val i) ↔
      ∀ j : Fin 5, (G u).val j ≤ (G u).val i := by
  simp [perturb, h]

theorem perturb_odd {G : E → meanZero} {χ : E → ℝ} {a u : E}
    (hG : G (-u) = -G u) (hχ : χ (-u) = χ u) :
    perturb G χ a (-u) = -perturb G χ a u := by
  have h : rotate (-u) a = -rotate u a := by
    change τ (τ.symm (-u) * τ.symm a) = -τ (τ.symm u * τ.symm a)
    simp only [map_neg, neg_mul]
  simp only [perturb, hG, hχ, h, map_neg, smul_neg, neg_add_rev]
  abel


/-- The weight and mean-subtraction maps used to form the odd field are linear. -/
noncomputable def weightScores (a : E) : Scores →ₗ[ℝ] Scores where
  toFun b i := weights a i * b i
  map_add' b c := by funext i; exact mul_add _ _ _
  map_smul' t b := by
    funext i
    change weights a i * (t * b i) = t * (weights a i * b i)
    ring

noncomputable def centerScores : Scores →ₗ[ℝ] meanZero where
  toFun b := ⟨fun i => b i - (∑ j, b j) / 5, by
    change (∑ i : Fin 5, (b i - (∑ j, b j) / 5)) = 0
    rw [Finset.sum_sub_distrib]
    simp [Finset.sum_const, nsmul_eq_mul]
    ring⟩
  map_add' b c := by
    apply Subtype.ext
    funext i
    change b i + c i - (∑ j, (b j + c j)) / 5 =
      (b i - (∑ j, b j) / 5) + (c i - (∑ j, c j) / 5)
    rw [Finset.sum_add_distrib]
    ring
  map_smul' t b := by
    apply Subtype.ext
    funext i
    change t * b i - (∑ j, t * b j) / 5 = t * (b i - (∑ j, b j) / 5)
    rw [← Finset.mul_sum]
    ring

theorem center_maxLabels (b : Scores) (i : Fin 5) :
    (∀ j, (centerScores b).val j ≤ (centerScores b).val i) ↔ ∀ j, b j ≤ b i := by
  change (∀ j, b j - (∑ k, b k) / 5 ≤ b i - (∑ k, b k) / 5) ↔ _
  simp only [sub_le_sub_iff_right]

theorem directions_neg {K : Set E} : MapsTo (fun u : E => -u) (directions K) (directions K) := by
  rintro _ ⟨⟨x, y⟩, ⟨⟨hx, hy⟩, hd⟩, rfl⟩
  exact ⟨(y, x), ⟨⟨hy, hx⟩, (dist_comm y x).trans hd⟩, (neg_sub x y).symm⟩

noncomputable def field (K : Set E) (a : E) (h : E → Scores) (u : E) : meanZero :=
  centerScores (weightScores a (h (endpoint K u)) - weightScores a (h (endpoint K (-u))))

theorem field_lipschitz {K : Set E} (hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) (a : E)
    {h : E → Scores} {L : ℝ≥0} (hh : LipschitzWith L h) :
    ∃ C, LipschitzOnWith C (field K a h) (directions K) := by
  let D := directions K
  have hn : LipschitzOnWith 1 (fun u : E => -u) D := by
    apply LipschitzOnWith.of_dist_le_mul
    intro x _ y _
    simp
  have he := (weightScores a).toContinuousLinearMap.lipschitzWith.comp_lipschitzOnWith
    (hh.comp_lipschitzOnWith (endpoint_lipschitz hle))
  have hs := he.comp hn directions_neg
  exact ⟨_, centerScores.toContinuousLinearMap.lipschitzWith.comp_lipschitzOnWith (he.sub hs)⟩

theorem field_odd (K : Set E) (a : E) (h : E → Scores) (u : E) :
    field K a h (-u) = -field K a h u := by
  simp only [field, neg_neg, ← map_neg, neg_sub]

noncomputable def relativeCutoff (G : E → meanZero) (m : ℝ) (u : E) : ℝ :=
  max (m / 2 - ‖G u‖) 0

theorem relativeCutoff_lipschitz {D : Set E} {G : E → meanZero} {L : ℝ≥0}
    (hG : LipschitzOnWith L G D) (m : ℝ) :
    ∃ C, LipschitzOnWith C (relativeCutoff G m) D := by
  have f : LipschitzWith 1 (fun x : ℝ => max (m / 2 - x) 0) := by
    simpa only [zero_add, id_eq] using
      ((LipschitzWith.const (α := ℝ) (m / 2)).sub LipschitzWith.id).max_const 0
  exact ⟨_, f.comp_lipschitzOnWith (lipschitzWith_one_norm.comp_lipschitzOnWith hG)⟩

theorem relativeCutoff_eq_zero {G : E → meanZero} {m : ℝ} {u : E}
    (h : m / 2 ≤ ‖G u‖) : relativeCutoff G m u = 0 :=
  max_eq_right (sub_nonpos.mpr h)

theorem exists_relative_cutoff_perturbation {D U : Set E} (hD : IsCompact D) (hS : D ⊆ S)
    (hU : IsOpen U) (hne : U.Nonempty) {G : E → meanZero} {M : ℝ≥0}
    (hG : LipschitzOnWith M G D) {m : ℝ} (hm : 0 < m) :
    ∃ a ∈ U, (∀ u ∈ D, perturb G (relativeCutoff G m) a u ≠ 0) ∧
      ∀ u, m / 2 ≤ ‖G u‖ → perturb G (relativeCutoff G m) a u = G u := by
  obtain ⟨_, hχ⟩ := relativeCutoff_lipschitz hG m
  have hp (u : E) : 0 ≤ relativeCutoff G m u := le_max_right _ _
  have hz (u : E) (hc : relativeCutoff G m u = 0) : G u ≠ 0 := by
    intro h₀
    have hh := le_max_left (m / 2 - ‖G u‖) 0
    change m / 2 - ‖G u‖ ≤ relativeCutoff G m u at hh
    rw [h₀, norm_zero, hc] at hh
    linarith
  obtain ⟨a, ha, hab, hfix⟩ := exists_perturbation hD hS hU hne hG hχ
    (fun u _ => hp u) (fun u _ => hz u)
  exact ⟨a, ha, hab, fun u hu => hfix u (relativeCutoff_eq_zero hu)⟩

theorem exists_outside_countable_images_ball {ι : Type*} [Countable ι] (z : E) {r : ℝ}
    (hr : 0 < r) (s : ι → Set E) (f : ι → E → E) (hs : ∀ i, s i ⊆ S)
    (hf : ∀ i, ∃ L, LipschitzOnWith L (f i) (s i)) :
    ∃ a ∈ ball z r, a ∉ ⋃ i, f i '' s i :=
  exists_outside_countable_images isOpen_ball ⟨z, mem_ball_self hr⟩ s f hs hf

theorem sphere_identity_null : volume (id '' S) = 0 :=
  sphere_image_null Subset.rfl (LipschitzWith.id.lipschitzOnWith)

#print axioms Measure.addHaar_sphere
#print axioms Measure.absolutelyContinuous_isAddHaarMeasure
#print axioms LipschitzOnWith.hausdorffMeasure_image_le
#print axioms MeasureTheory.isAddHaarMeasure_hausdorffMeasure
#print axioms unitSphere_null
#print axioms volume_image_null
#print axioms subtype_image_null
#print axioms exists_outside_countable_images
#print axioms exists_outside_countable_images_ball
#print axioms branchClosure_subset_endpoint_image
#print axioms ratios_lipschitz
#print axioms exists_branch_weights
#print axioms meanZeroCoordinates
#print axioms rotate_norm
#print axioms unrotate_rotate
#print axioms cutoff_compact
#print axioms forbidden_lipschitz
#print axioms exists_perturbation
#print axioms field_lipschitz
#print axioms field_odd
#print axioms relativeCutoff_lipschitz
#print axioms exists_relative_cutoff_perturbation
#print axioms center_maxLabels
#print axioms perturb_odd
#print axioms allMaxLabels_unchanged
#print axioms sphere_identity_null
#print axioms closedBall_identity_not_null

end Open5NullImage

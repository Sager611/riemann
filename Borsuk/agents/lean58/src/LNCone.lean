import LNRows

/-! # Low regime in ℝⁿ: central simplex cones (agent lean58)

A regular-simplex frame u₀, …, u_n ∈ ℝⁿ (unit vectors, ⟪u_i, u_j⟫ = -1/n for i ≠ j) and the n + 1 cones
C_i = {x : ⟪x - c, u_i⟫ = max_j ⟪x - c, u_j⟫}. For x, y ∈ C_i:
  n (|x - c|² + |y - c|²) + 2(n + 2) ⟪x - c, y - c⟫ ≥ 0,
so |x - y|² ≤ (2n+2)/(n+2) · (|x - c|² + |y - c|²). Hence every set in a ball of radius² < (n+2)/(4(n+1)) splits
(low_regime). Only sufficiency is formalised. Remark (not formalised): for even n this equals the central-cone threshold
(cone angle cos θ = -n/(n+2)); for odd n the central-cone threshold is larger (cos θ = -√((n-1)/(n+3)), rows58's
candidate, gated on its LOW.md review), so (n+2)/(4(n+1)) is valid but not the cone optimum there.
Proof of the inequality: with ξ_j = ⟪x - c, u_j⟫, η_j = ⟪y - c, u_j⟫ (Σ ξ = Σ η = 0, tight frame
Σ ξ_j η_j = (n+1)/n ⟪x - c, y - c⟫) and t = ξ_i + η_i:
  n(Σξ² + Ση²) + 2(n+2)Σξη = [n Σ(ξ+η)² - (n+1)t²] + (n+1)(ξ_i - η_i)² + 4 Σ_j (ξ_i - ξ_j)(η_i - η_j),
and n Σ s² ≥ (n+1) s_i² whenever Σ s = 0 (one term of Σ_j (n s_j + s_i)² ≥ 0). -/

open scoped InnerProductSpace

namespace Borsuk58
namespace Cone

variable {n : ℕ}

/-- A regular-simplex frame: n + 1 unit vectors with pairwise inner product -1/n. -/
def IsFrame (u : Fin (n + 1) → E n) : Prop := ∀ i j, ⟪u i, u j⟫_ℝ = if i = j then 1 else -1 / (n : ℝ)

theorem sum_ite_const (j : Fin (n + 1)) (c₁ c₂ : ℝ) :
    ∑ i : Fin (n + 1), (if i = j then c₁ else c₂) = c₁ + n * c₂ := by
  have h : ∀ i : Fin (n + 1), (if i = j then c₁ else c₂) = c₂ + (if i = j then c₁ - c₂ else 0) := by
    intro i; split_ifs <;> ring
  rw [Finset.sum_congr rfl (fun i _ => h i), Finset.sum_add_distrib, Finset.sum_ite_eq']
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Finset.mem_univ, ite_true]
  push_cast; ring

section Frame

variable {u : Fin (n + 1) → E n} (hn : 0 < n) (hu : IsFrame u)
include hn hu

theorem frame_sum : ∑ i, u i = 0 := by
  have hn' : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hn.ne'
  have h1 : ∀ j, ⟪∑ i, u i, u j⟫_ℝ = 0 := fun j => by
    rw [sum_inner, Finset.sum_congr rfl (fun i _ => hu i j), sum_ite_const]
    field_simp
    ring
  have h2 : ⟪∑ i, u i, ∑ i, u i⟫_ℝ = 0 := by
    rw [inner_sum]
    exact Finset.sum_eq_zero fun j _ => h1 j
  exact inner_self_eq_zero.mp h2

/-- Σ_k g_k ⟪u_{k+1}, u_{j+1}⟫ = g_j (1 + 1/n) - (Σ g)/n. -/
theorem comb_inner (g : Fin n → ℝ) (j : Fin n) :
    ⟪∑ k, g k • u k.succ, u j.succ⟫_ℝ = g j * (1 + 1 / n) - (∑ k, g k) / n := by
  rw [sum_inner]
  have h : ∀ k : Fin n, ⟪g k • u k.succ, u j.succ⟫_ℝ = g k * (-1 / n) + if k = j then g k * (1 + 1 / n) else 0 := by
    intro k
    rw [real_inner_smul_left, hu k.succ j.succ]
    by_cases hkj : k = j
    · subst hkj; simp only [ite_true]; ring
    · rw [if_neg (fun h => hkj (Fin.succ_injective _ h)), if_neg hkj]; ring
  rw [Finset.sum_congr rfl (fun k _ => h k), Finset.sum_add_distrib, Finset.sum_ite_eq', ← Finset.sum_mul]
  simp only [Finset.mem_univ, ite_true]
  ring

theorem linIndep : LinearIndependent ℝ (fun k : Fin n => u k.succ) := by
  have hn' : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hn.ne'
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  rw [Fintype.linearIndependent_iff]
  intro g hg k
  have h : ∀ j : Fin n, g j * (n + 1) = ∑ k, g k := fun j => by
    have := comb_inner hn hu g j
    rw [hg, inner_zero_left] at this
    field_simp at this
    linarith
  have hsum : (∑ j, g j) * (n + 1) = n * ∑ j, g j := by
    rw [Finset.sum_mul, Finset.sum_congr rfl (fun j _ => h j)]
    simp
  have hG : ∑ j, g j = 0 := by linarith
  have := h k
  rw [hG] at this
  have hpos : (n : ℝ) + 1 ≠ 0 := by positivity
  exact (mul_eq_zero.mp this).resolve_right hpos

theorem coords (x : E n) : ∃ a : Fin n → ℝ, ∑ k, a k • u k.succ = x := by
  haveI : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  have hspan := (linIndep hn hu).span_eq_top_of_card_eq_finrank (by simp)
  have hx : x ∈ Submodule.span ℝ (Set.range (fun k : Fin n => u k.succ)) := by
    rw [hspan]; exact Submodule.mem_top
  exact (Submodule.mem_span_range_iff_exists_fun ℝ).mp hx

/-- Frame operator: Σ_i ⟪u_m, u_i⟫ u_i = ((n+1)/n) u_m. -/
theorem frame_op (m : Fin (n + 1)) : ∑ i, ⟪u m, u i⟫_ℝ • u i = ((n + 1) / n : ℝ) • u m := by
  have hn' : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hn.ne'
  have h : ∀ i, ⟪u m, u i⟫_ℝ • u i
      = (-1 / n : ℝ) • u i + if m = i then ((n + 1) / n : ℝ) • u i else 0 := by
    intro i
    rw [hu m i]
    split_ifs with hmi
    · rw [← add_smul]; congr 1; field_simp; ring
    · rw [add_zero]
  rw [Finset.sum_congr rfl (fun i _ => h i), Finset.sum_add_distrib, ← Finset.smul_sum, frame_sum hn hu,
    smul_zero, zero_add, Finset.sum_ite_eq]
  simp

/-- **Tight frame identity**: Σ_i ⟪u_i, x⟫ ⟪u_i, y⟫ = ((n+1)/n) ⟪x, y⟫. -/
theorem frame_inner (x y : E n) : ∑ i, ⟪u i, x⟫_ℝ * ⟪u i, y⟫_ℝ = ((n + 1) / n : ℝ) * ⟪x, y⟫_ℝ := by
  obtain ⟨a, rfl⟩ := coords hn hu x
  have hk : ∀ k : Fin n, ∑ i, ⟪u i, u k.succ⟫_ℝ * ⟪u i, y⟫_ℝ = ((n + 1) / n : ℝ) * ⟪u k.succ, y⟫_ℝ := by
    intro k
    have h := congrArg (fun v => ⟪v, y⟫_ℝ) (frame_op hn hu k.succ)
    simp only [sum_inner, real_inner_smul_left] at h
    rw [← h]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [real_inner_comm (u i) (u k.succ)]
  simp only [inner_sum, real_inner_smul_right, sum_inner, real_inner_smul_left, Finset.sum_mul]
  rw [Finset.sum_comm]
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [show ((n : ℝ) + 1) / n * (a k * ⟪u k.succ, y⟫_ℝ) = a k * (((n : ℝ) + 1) / n * ⟪u k.succ, y⟫_ℝ) by ring,
    ← hk k, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

end Frame

/-- **Algebraic core.** If Σ ξ = Σ η = 0 over n + 1 indices and ξ, η are maximal at i, then
n (Σ ξ² + Σ η²) + 2(n+2) Σ ξ η ≥ 0. -/
theorem alg_ineq (hn : 0 < n) (ξ η : Fin (n + 1) → ℝ) (i : Fin (n + 1)) (hξ : ∑ j, ξ j = 0)
    (hη : ∑ j, η j = 0) (hξi : ∀ j, ξ j ≤ ξ i) (hηi : ∀ j, η j ≤ η i) :
    0 ≤ n * (∑ j, ξ j ^ 2 + ∑ j, η j ^ 2) + 2 * (n + 2) * ∑ j, ξ j * η j := by
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  have hP : 0 ≤ ∑ j, (ξ i - ξ j) * (η i - η j) :=
    Finset.sum_nonneg fun j _ => mul_nonneg (sub_nonneg.2 (hξi j)) (sub_nonneg.2 (hηi j))
  have hPe : ∑ j, (ξ i - ξ j) * (η i - η j) = (n + 1) * (ξ i * η i) + ∑ j, ξ j * η j := by
    have e : ∀ j, (ξ i - ξ j) * (η i - η j) = ξ i * η i - ξ i * η j - η i * ξ j + ξ j * η j := fun j => by ring
    simp only [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hξ, hη,
      Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    push_cast; ring
  set t := ξ i + η i with ht
  have hQ : ((n : ℝ) * t + t) ^ 2 ≤ ∑ j, ((n : ℝ) * (ξ j + η j) + t) ^ 2 :=
    Finset.single_le_sum (f := fun j => ((n : ℝ) * (ξ j + η j) + t) ^ 2) (fun j _ => sq_nonneg _)
      (Finset.mem_univ i)
  have hQe : ∑ j, ((n : ℝ) * (ξ j + η j) + t) ^ 2
      = (n : ℝ) ^ 2 * (∑ j, ξ j ^ 2 + 2 * ∑ j, ξ j * η j + ∑ j, η j ^ 2) + (n + 1) * t ^ 2 := by
    have e : ∀ j, ((n : ℝ) * (ξ j + η j) + t) ^ 2 = (n : ℝ) ^ 2 * ξ j ^ 2 + (2 * (n : ℝ) ^ 2) * (ξ j * η j)
        + (n : ℝ) ^ 2 * η j ^ 2 + (2 * n * t) * ξ j + (2 * n * t) * η j + t ^ 2 := fun j => by ring
    simp only [e, Finset.sum_add_distrib, ← Finset.mul_sum, hξ, hη, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, nsmul_eq_mul]
    push_cast; ring
  rw [hQe] at hQ
  have h1 : (n : ℝ) * ((n + 1) * t ^ 2) ≤ n * (n * (∑ j, ξ j ^ 2 + 2 * ∑ j, ξ j * η j + ∑ j, η j ^ 2)) := by
    nlinarith
  have h2 : (n + 1) * t ^ 2 ≤ n * (∑ j, ξ j ^ 2 + 2 * ∑ j, ξ j * η j + ∑ j, η j ^ 2) :=
    le_of_mul_le_mul_left h1 hnr
  have h3 : 0 ≤ ((n : ℝ) + 1) * (ξ i - η i) ^ 2 := by positivity
  nlinarith

/-- Cone with apex c around u_i. -/
def cone (u : Fin (n + 1) → E n) (c : E n) (i : Fin (n + 1)) : Set (E n) :=
  {x | ∀ j, ⟪x - c, u j⟫_ℝ ≤ ⟪x - c, u i⟫_ℝ}

theorem cone_cover (u : Fin (n + 1) → E n) (c x : E n) : ∃ i, x ∈ cone u c i := by
  obtain ⟨i, hi⟩ := Finite.exists_max (fun j => ⟪x - c, u j⟫_ℝ)
  exact ⟨i, hi⟩

/-- **Cone inequality.** For x, y in the cone C_i with apex c: n(|x-c|² + |y-c|²) + 2(n+2)⟪x-c, y-c⟫ ≥ 0. -/
theorem cone_ineq {u : Fin (n + 1) → E n} (hn : 0 < n) (hu : IsFrame u) (c : E n) (i : Fin (n + 1)) (x y : E n)
    (hx : x ∈ cone u c i) (hy : y ∈ cone u c i) :
    0 ≤ n * (dist x c ^ 2 + dist y c ^ 2) + 2 * (n + 2) * ⟪x - c, y - c⟫_ℝ := by
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  set ξ : Fin (n + 1) → ℝ := fun j => ⟪x - c, u j⟫_ℝ with hξ
  set η : Fin (n + 1) → ℝ := fun j => ⟪y - c, u j⟫_ℝ with hη
  have hs : ∀ z : E n, ∑ j, ⟪z, u j⟫_ℝ = 0 := fun z => by rw [← inner_sum, frame_sum hn hu, inner_zero_right]
  have hfi := frame_inner hn hu
  have hxx : ∑ j, ξ j ^ 2 = ((n + 1) / n : ℝ) * dist x c ^ 2 := by
    rw [dist_eq_norm, ← real_inner_self_eq_norm_sq, ← hfi]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [hξ, real_inner_comm (u j)]; ring
  have hyy : ∑ j, η j ^ 2 = ((n + 1) / n : ℝ) * dist y c ^ 2 := by
    rw [dist_eq_norm, ← real_inner_self_eq_norm_sq, ← hfi]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [hη, real_inner_comm (u j)]; ring
  have hxy : ∑ j, ξ j * η j = ((n + 1) / n : ℝ) * ⟪x - c, y - c⟫_ℝ := by
    rw [← hfi]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [hξ, hη, real_inner_comm (u j)]
  have h := alg_ineq hn ξ η i (hs (x - c)) (hs (y - c)) hx hy
  rw [hxx, hyy, hxy] at h
  have hk : (0 : ℝ) < (n + 1) / n := by positivity
  have e : (n : ℝ) * ((n + 1) / n * dist x c ^ 2 + (n + 1) / n * dist y c ^ 2)
      + 2 * (n + 2) * ((n + 1) / n * ⟪x - c, y - c⟫_ℝ)
      = (n + 1) / n * (n * (dist x c ^ 2 + dist y c ^ 2) + 2 * (n + 2) * ⟪x - c, y - c⟫_ℝ) := by ring
  rw [e] at h
  exact nonneg_of_mul_nonneg_right (by linarith) hk

/-! ## An explicit frame -/

/-- The vector of ℝⁿ with coordinates g. -/
noncomputable def vec (g : Fin n → ℝ) : E n := (WithLp.equiv 2 (Fin n → ℝ)).symm g

theorem inner_vec (g h : Fin n → ℝ) : ⟪vec g, vec h⟫_ℝ = ∑ l, g l * h l := by
  simp only [vec, EuclideanSpace.inner_eq_star_dotProduct, dotProduct]
  refine Finset.sum_congr rfl fun l _ => ?_
  simp [mul_comm]

/-- Frame coordinates: u₀ = c₀(1,…,1), u_{k+1} = α e_k + β(1,…,1). -/
noncomputable def frameFun (c₀ α β : ℝ) : Fin (n + 1) → Fin n → ℝ :=
  Fin.cons (fun _ => c₀) (fun k l => (if l = k then α else 0) + β)

theorem sum_ite_eq_val (k : Fin n) (a : ℝ) : ∑ l : Fin n, (if l = k then a else 0) = a := by
  rw [Finset.sum_ite_eq']; simp

theorem gram_00 (c₀ α β : ℝ) : ∑ l : Fin n, frameFun c₀ α β 0 l * frameFun c₀ α β 0 l = n * c₀ ^ 2 := by
  simp [frameFun, Finset.sum_const, sq]

theorem gram_0s (c₀ α β : ℝ) (k : Fin n) :
    ∑ l : Fin n, frameFun c₀ α β 0 l * frameFun c₀ α β k.succ l = c₀ * (α + n * β) := by
  simp only [frameFun, Fin.cons_zero, Fin.cons_succ]
  rw [← Finset.mul_sum, Finset.sum_add_distrib, sum_ite_eq_val]
  simp

theorem gram_ss (c₀ α β : ℝ) (k j : Fin n) :
    ∑ l : Fin n, frameFun c₀ α β k.succ l * frameFun c₀ α β j.succ l
      = (if k = j then α ^ 2 else 0) + 2 * α * β + n * β ^ 2 := by
  simp only [frameFun, Fin.cons_succ]
  have e : ∀ l : Fin n, ((if l = k then α else 0) + β) * ((if l = j then α else 0) + β)
      = (if l = k then (if k = j then α ^ 2 else 0) else 0) + (if l = k then α * β else 0)
        + (if l = j then α * β else 0) + β ^ 2 := by
    intro l
    by_cases hk : l = k <;> by_cases hj : l = j
    · subst hk; subst hj; simp; ring
    · subst hk; simp [hj]; ring
    · subst hj; simp [hk, Ne.symm hk]; ring
    · simp [hk, hj]; ring
  rw [Finset.sum_congr rfl (fun l _ => e l)]
  simp only [Finset.sum_add_distrib, sum_ite_eq_val, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
    nsmul_eq_mul]
  ring

theorem exists_frame (hn : 0 < n) : ∃ u : Fin (n + 1) → E n, IsFrame u := by
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  set s : ℝ := √(n : ℝ) with hsdef
  set t : ℝ := √((n : ℝ) + 1) with htdef
  have hs0 : 0 < s := Real.sqrt_pos.mpr hnr
  have hs : s ^ 2 = n := Real.sq_sqrt hnr.le
  have ht : t ^ 2 = n + 1 := Real.sq_sqrt (by positivity)
  set c₀ : ℝ := -1 / s
  set α : ℝ := t / s
  set β : ℝ := (1 - t) / (n * s)
  have h00 : (n : ℝ) * c₀ ^ 2 = 1 := by
    simp only [c₀]; field_simp; linarith
  have h0s : c₀ * (α + n * β) = -1 / n := by
    simp only [c₀, α, β]; field_simp; nlinarith
  have hss : 2 * α * β + n * β ^ 2 = -1 / n := by
    simp only [α, β]; field_simp; nlinarith
  have hαα : α ^ 2 = 1 + 1 / n := by
    simp only [α]; field_simp; nlinarith
  refine ⟨fun i => vec (frameFun c₀ α β i), fun i j => ?_⟩
  rw [inner_vec]
  refine Fin.cases ?_ (fun k => ?_) i <;> refine Fin.cases ?_ (fun j' => ?_) j
  · rw [gram_00]; simpa using h00
  · rw [gram_0s, if_neg (Fin.succ_ne_zero j').symm]; exact h0s
  · rw [Finset.sum_congr rfl (fun l _ => mul_comm _ _), gram_0s, if_neg (Fin.succ_ne_zero k)]; exact h0s
  · rw [gram_ss]
    by_cases hkj : k = j'
    · subst hkj; rw [if_pos rfl, if_pos rfl]; linear_combination hαα + hss
    · rw [if_neg hkj, if_neg (fun h => hkj (Fin.succ_injective _ h))]; linarith

/-! ## The low regime -/

/-- **Low regime in ℝⁿ.** Every K in a ball of radius² < (n+2)/(4(n+1)) splits into the n + 1 central simplex
cones; each part has squared diameter ≤ 4(n+1)/(n+2) · ρ² < 1. -/
theorem low_regime (hn : 0 < n) : LowRegime n ((n + 2) / (4 * (n + 1))) := by
  intro K c ρ hK hρ
  obtain ⟨u, hu⟩ := exists_frame hn
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  set D2 : ℝ := 4 * (n + 1) / (n + 2) * ρ ^ 2 with hD2
  have hρ' : ρ ^ 2 * (4 * (n + 1)) < n + 2 := by rwa [lt_div_iff₀ (by positivity)] at hρ
  have hD2lt : D2 < 1 := by
    rw [hD2, div_mul_eq_mul_div, div_lt_one (by positivity)]
    linarith
  refine ⟨cone u c, fun x _ => Set.mem_iUnion.mpr (cone_cover u c x), fun i => ?_⟩
  refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le (Real.sqrt_nonneg D2) ?_)
    ((Real.sqrt_lt' one_pos).mpr (by rw [one_pow]; exact hD2lt))
  rintro x ⟨hx, hxK⟩ y ⟨hy, hyK⟩
  apply Real.le_sqrt_of_sq_le
  have hxc : dist x c ≤ ρ := Metric.mem_closedBall.mp (hK hxK)
  have hyc : dist y c ≤ ρ := Metric.mem_closedBall.mp (hK hyK)
  have hx2 : dist x c ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ dist_nonneg hxc 2
  have hy2 : dist y c ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ dist_nonneg hyc 2
  have hc := cone_ineq hn hu c i x y hx hy
  have hxy : dist x y ^ 2 = dist x c ^ 2 + dist y c ^ 2 - 2 * ⟪x - c, y - c⟫_ℝ := by
    rw [dist_eq_norm, dist_eq_norm, dist_eq_norm, show x - y = (x - c) - (y - c) by abel, norm_sub_sq_real]
    ring
  have e1 : ((n : ℝ) + 2) * dist x y ^ 2 = (n + 2) * (dist x c ^ 2 + dist y c ^ 2)
      - 2 * (n + 2) * ⟪x - c, y - c⟫_ℝ := by rw [hxy]; ring
  have e2 : (2 * (n : ℝ) + 2) * (dist x c ^ 2 + dist y c ^ 2) ≤ (2 * n + 2) * (2 * ρ ^ 2) :=
    mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  have e3 : ((n : ℝ) + 2) * dist x y ^ 2 ≤ 4 * (n + 1) * ρ ^ 2 := by nlinarith
  rw [hD2, div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
  linarith

end Cone

end Borsuk58

#print axioms Borsuk58.Cone.exists_frame
#print axioms Borsuk58.Cone.cone_ineq
#print axioms Borsuk58.Cone.low_regime

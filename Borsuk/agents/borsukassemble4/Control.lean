set_option autoImplicit false

open Set Metric

namespace Open5Assembly

open Open5NullImage

private noncomputable def tri0 : E := WithLp.toLp 2 ![0, 0, 0, 0]
private noncomputable def tri1 : E := WithLp.toLp 2 ![1, 0, 0, 0]
private noncomputable def tri2 : E := WithLp.toLp 2 ![1 / 2, Real.sqrt 3 / 2, 0, 0]

private theorem tri_dist {x y : E} (h : ∑ i, (x i - y i) ^ 2 = 1) : dist x y = 1 := by
  rw [dist_eq_norm, ← sq_eq_sq₀ (norm_nonneg _) zero_le_one]
  simpa only [EuclideanSpace.real_norm_sq_eq, PiLp.sub_apply, one_pow] using h

private theorem tri_edges : dist tri0 tri1 = 1 ∧ dist tri0 tri2 = 1 ∧ dist tri1 tri2 = 1 := by
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 3 by norm_num)
  refine ⟨tri_dist ?_, tri_dist ?_, tri_dist ?_⟩ <;>
    norm_num [Fin.sum_univ_succ, tri0, tri1, tri2] <;> nlinarith only [hs]

/-- Every vertex is a branch and has a positive bump; the weighted vectors can be nonconstant.
The differences nonetheless vanish because the bumps are constant. -/
theorem coverage_only_triangle :
    ∃ K : Set E, IsCompact K ∧ (∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) ∧
      core K = K ∧ Open5Guard.Colour (core K) 0 ∧ (incident K).Nonempty ∧
      LipschitzWith 0 (fun (_ : E) (_ : Fin 5) => (1 : ℝ)) ∧
      (∀ x ∈ core K, ∃ i : Fin 5, (fun (_ : E) (_ : Fin 5) => (1 : ℝ)) x i = 1) ∧
      (∃ a ∈ weightBox, ∀ x ∈ core K,
        ¬ ∃ c : ℝ, ∀ i, weights a i * (fun (_ : E) (_ : Fin 5) => (1 : ℝ)) x i = c) ∧
      (∀ a u : E, field K a (fun _ _ => 1) u = 0) := by
  classical
  let K : Set E := {tri0, tri1, tri2}
  have hK : IsCompact K := (finite_singleton tri2).insert tri1 |>.insert tri0 |>.isCompact
  obtain ⟨d01, d02, d12⟩ := tri_edges
  have d10 : dist tri1 tri0 = 1 := (dist_comm _ _).trans d01
  have d20 : dist tri2 tri0 = 1 := (dist_comm _ _).trans d02
  have d21 : dist tri2 tri1 = 1 := (dist_comm _ _).trans d12
  have h01 : tri0 ≠ tri1 := by intro h; rw [h, dist_self] at d01; norm_num at d01
  have h02 : tri0 ≠ tri2 := by intro h; rw [h, dist_self] at d02; norm_num at d02
  have h12 : tri1 ≠ tri2 := by intro h; rw [h, dist_self] at d12; norm_num at d12
  have h0 : tri0 ∈ K := by simp [K]
  have h1 : tri1 ∈ K := by simp [K]
  have h2 : tri2 ∈ K := by simp [K]
  have hle : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1 := by
    intro x hx y hy
    simp only [K, mem_insert_iff, mem_singleton_iff] at hx hy
    rcases hx with rfl | rfl | rfl <;> rcases hy with rfl | rfl | rfl <;> simp_all
  have hcore : core K = K := by
    refine subset_antisymm (core_subset hK) ?_
    intro x hx
    apply subset_closure
    simp only [K, mem_insert_iff, mem_singleton_iff] at hx
    rcases hx with rfl | rfl | rfl
    · exact ⟨h0, tri1, h1, tri2, h2, d01, d02, h12⟩
    · exact ⟨h1, tri0, h0, tri2, h2, d10, d12, h02⟩
    · exact ⟨h2, tri0, h0, tri1, h1, d20, d21, h01⟩
  let c (x : E) : Fin 5 := if x = tri0 then 0 else if x = tri1 then 1 else 2
  have hc : Open5Guard.Colour (core K) 0 := by
    rw [hcore]
    refine ⟨c, ?_⟩
    intro x hx y hy he
    simp only [K, mem_insert_iff, mem_singleton_iff] at hx hy
    have h10 := h01.symm
    have h20 := h02.symm
    have h21 := h12.symm
    rcases hx with rfl | rfl | rfl <;> rcases hy with rfl | rfl | rfl <;>
      simp_all [c]
  have hb (x : E) (_ : x ∈ core K) : ∃ i : Fin 5, (fun (_ : E) (_ : Fin 5) => (1 : ℝ)) x i = 1 :=
    ⟨0, rfl⟩
  have hL : LipschitzWith 0 (fun (_ : E) (_ : Fin 5) => (1 : ℝ)) := LipschitzWith.const _
  have hu := endpoint_at hle h0 h1 d01
  have hu' : (incident K).Nonempty := ⟨tri0 - tri1, hu.1, Or.inl (by rw [hu.2, hcore]; exact h0)⟩
  exact ⟨K, hK, hle, hcore, hc, hu', hL, hb, exists_branch_weights hK hle hL.lipschitzOnWith hb,
    fun a u => by simp only [field, sub_self, map_zero]⟩

#print axioms coverage_only_triangle

end Open5Assembly

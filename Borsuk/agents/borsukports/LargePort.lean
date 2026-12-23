import PrescribedJoin
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp

/-! One spare label in a nonnegative triangle-free unit Gram configuration. -/
open scoped BigOperators

namespace BorsukLargePort

variable {Y K : Type*} [Fintype Y] [Fintype K]

def dot (x y : K → ℝ) := ∑ a, x a * y a

theorem dot_comm (x y : K → ℝ) : dot x y = dot y x := by
  simp only [dot, mul_comm]

theorem dot_one_imp_eq {x y : K → ℝ} (hx : dot x x = 1)
    (hy : dot y y = 1) (hxy : dot x y = 1) : x = y := by
  classical
  have hsum : ∑ i, (x i - y i)^2 = 0 := by
    calc
      _ = ∑ a, (x a*x a - 2*(x a*y a) + y a*y a) :=
        Finset.sum_congr rfl fun a _ => by ring
      _ = dot x x - 2 * dot x y + dot y y := by
        simp only [dot, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.mul_sum]
      _ = 0 := by rw [hx, hy, hxy]; norm_num
  funext i
  have hi := Finset.single_le_sum
    (s := (Finset.univ : Finset K)) (f := fun j => (x j - y j)^2)
    (fun j _ => sq_nonneg (x j - y j)) (Finset.mem_univ i)
  rw [hsum] at hi
  nlinarith [sq_nonneg (x i - y i)]

def extend (v : Y → K → ℝ) (u : K → ℝ) : Option Y → K → ℝ
  | none => u
  | some i => v i

omit [Fintype Y] in

theorem extend_hypotheses (v : Y → K → ℝ) (u : K → ℝ)
    (hu : dot u u = 1) (hv : ∀ i, dot (v i) (v i) = 1)
    (hn : ∀ i j, 0 ≤ dot (v i) (v j))
    (hnu : ∀ i, 0 ≤ dot u (v i))
    (htri : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
      0 < dot (v i) (v j) → 0 < dot (v i) (v k) → dot (v j) (v k) = 0)
    (hport : ∀ i j, i ≠ j → 0 < dot u (v i) → 0 < dot u (v j) → dot (v i) (v j) = 0) :
    (∀ i, dot (extend v u i) (extend v u i) = 1) ∧
    (∀ i j, 0 ≤ dot (extend v u i) (extend v u j)) ∧
    (∀ i j k, j ≠ i → k ≠ i → j ≠ k →
      0 < dot (extend v u i) (extend v u j) →
      0 < dot (extend v u i) (extend v u k) →
      dot (extend v u j) (extend v u k) = 0) := by
  let w := extend v u
  have hdiag (i : Option Y) : dot (w i) (w i) = 1 := by
    cases i with
    | none => exact hu
    | some i => exact hv i
  have hnon (i j : Option Y) : 0 ≤ dot (w i) (w j) := by
    cases i <;> cases j
    · exact hu.ge.trans' zero_le_one
    · exact hnu _
    · rw [dot_comm]
      exact hnu _
    · exact hn _ _
  have hnontri (i j k : Option Y) (hji : j ≠ i) (hki : k ≠ i) (hjk : j ≠ k)
      (hij : 0 < dot (w i) (w j)) (hik : 0 < dot (w i) (w k)) : dot (w j) (w k) = 0 := by
    rcases i with _ | i
    · rcases j with _ | j
      · exact (hji rfl).elim
      rcases k with _ | k
      · exact (hki rfl).elim
      exact hport j k (fun h => hjk (congrArg some h)) hij hik
    · rcases j with _ | j
      · rcases k with _ | k
        · exact (hjk rfl).elim
        change dot u (v k) = 0
        by_contra h
        have hj := lt_of_le_of_ne (hnu k) (Ne.symm h)
        have hi : 0 < dot u (v i) := by rw [dot_comm]; exact hij
        exact (ne_of_gt hik) (hport i k (fun e => hki (congrArg some e.symm)) hi hj)
      · rcases k with _ | k
        · change dot (v j) u = 0
          rw [dot_comm]
          by_contra h
          have hj := lt_of_le_of_ne (hnu j) (Ne.symm h)
          have hi : 0 < dot u (v i) := by rw [dot_comm]; exact hik
          exact (ne_of_gt hij) (hport i j (fun e => hji (congrArg some e.symm)) hi hj)
        exact htri i j k (fun e => hji (congrArg some e)) (fun e => hki (congrArg some e))
          (fun e => hjk (congrArg some e)) hij hik
  exact ⟨hdiag, hnon, hnontri⟩

theorem augmented_pairs (v : Y → K → ℝ) (u : K → ℝ)
    (hc : Fintype.card Y + 1 = 2 * Fintype.card K)
    (hu : dot u u = 1) (hv : ∀ i, dot (v i) (v i) = 1)
    (hn : ∀ i j, 0 ≤ dot (v i) (v j))
    (hnu : ∀ i, 0 ≤ dot u (v i))
    (htri : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
      0 < dot (v i) (v j) → 0 < dot (v i) (v k) → dot (v j) (v k) = 0)
    (hport : ∀ i j, i ≠ j → 0 < dot u (v i) → 0 < dot u (v j) → dot (v i) (v j) = 0) :
    ∃ a, v a = u ∧ ∀ i, i ≠ a →
      dot u (v i) = 0 ∧ ∃ j, j ≠ i ∧ v j = v i := by
  classical
  let w := extend v u
  have he : Fintype.card (Option Y) = 2 * Fintype.card K := by
    simpa only [Fintype.card_option] using hc
  obtain ⟨hdiag, hnon, hnontri⟩ := extend_hypotheses v u hu hv hn hnu htri hport
  have pairs := small_sphere_pairs w he hdiag hnon hnontri
  obtain ⟨a, ha, _⟩ := pairs none
  rcases a with _ | a
  · exact (ha.1 rfl).elim
  have hae : v a = u :=
    dot_one_imp_eq (hv a) hu (by
      rw [dot_comm]
      exact ha.2)
  refine ⟨a, hae, ?_⟩
  intro i hi
  have hzero : dot u (v i) = 0 := by
    by_contra h
    have hip := lt_of_le_of_ne (hnu i) (Ne.symm h)
    have hz := hport a i hi.symm (show 0 < dot u (v a) by rw [hae, hu]; norm_num) hip
    rw [hae] at hz
    exact h hz
  refine ⟨hzero, ?_⟩
  obtain ⟨j, hj, _⟩ := pairs (some i)
  rcases j with _ | j
  · have h : dot (v i) u = 1 := hj.2
    rw [dot_comm, hzero] at h
    norm_num at h
  exact ⟨j, fun h => hj.1 (congrArg some h), dot_one_imp_eq (hv j) (hv i) (by
    rw [dot_comm]
    exact hj.2)⟩

/-- Two positively aligned lifts with disjoint clique supports cannot fill two spare slots. -/
theorem no_positive_dual_pair (v : Y → K → ℝ) (u z : K → ℝ)
    (hc : Fintype.card Y + 2 = 2 * Fintype.card K)
    (hu : dot u u = 1) (hz : dot z z = 1) (hv : ∀ i, dot (v i) (v i) = 1)
    (hn : ∀ i j, 0 ≤ dot (v i) (v j))
    (hnu : ∀ i, 0 ≤ dot u (v i)) (hnz : ∀ i, 0 ≤ dot z (v i))
    (htri : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
      0 < dot (v i) (v j) → 0 < dot (v i) (v k) → dot (v j) (v k) = 0)
    (hpu : ∀ i j, i ≠ j → 0 < dot u (v i) → 0 < dot u (v j) → dot (v i) (v j) = 0)
    (hpz : ∀ i j, i ≠ j → 0 < dot z (v i) → 0 < dot z (v j) → dot (v i) (v j) = 0)
    (hdis : ∀ i, 0 < dot u (v i) → ¬ 0 < dot z (v i))
    (huz : 0 < dot u z) (hne : ∃ i, 0 < dot u (v i)) : False := by
  let w := extend v z
  obtain ⟨hdiag, hnon, hbase⟩ := extend_hypotheses v z hz hv hn hnz htri hpz
  have hcard : Fintype.card (Option Y) + 1 = 2 * Fintype.card K := by
    simpa only [Fintype.card_option, Nat.add_assoc] using hc
  have hnuw (i : Option Y) : 0 ≤ dot u (w i) := by
    cases i with
    | none => exact huz.le
    | some i => exact hnu i
  have hp (i j : Option Y) (hij : i ≠ j)
      (hi : 0 < dot u (w i)) (hj : 0 < dot u (w j)) : dot (w i) (w j) = 0 := by
    cases i with
    | none =>
      cases j with
      | none => exact (hij rfl).elim
      | some j => exact le_antisymm (le_of_not_gt (hdis j hj)) (hnz j)
    | some i =>
      cases j with
      | none =>
        change dot (v i) z = 0
        rw [dot_comm]
        exact le_antisymm (le_of_not_gt (hdis i hi)) (hnz i)
      | some j => exact hpu i j (fun h => hij (congrArg some h)) hi hj
  obtain ⟨a, _, hrest⟩ := augmented_pairs w u hcard hu hdiag hnon hnuw hbase hp
  have ha : a = none := by
    by_contra h
    exact (ne_of_gt huz) (hrest none (fun e => h e.symm)).1
  obtain ⟨i, hi⟩ := hne
  rw [ha] at hrest
  exact (ne_of_gt hi) (hrest (some i) (by simp)).1

def distSq (x y : K → ℝ) := ∑ a, (x a - y a)^2

noncomputable def lift (r : ℝ) (x : K → ℝ) : Option K → ℝ
  | none => Real.sqrt (1 - 2*r)
  | some a => Real.sqrt 2 * x a

noncomputable def affineLift (r b : ℝ) (l : K → ℝ) : Option K → ℝ
  | none => b / Real.sqrt (1 - 2*r)
  | some a => l a / Real.sqrt 2

theorem lift_defect {r : ℝ} (hr : r < 1/2) {x y : K → ℝ}
    (hx : dot x x = r) (hy : dot y y = r) :
    dot (lift r x) (lift r y) = 1 - distSq x y := by
  have h₂ : (Real.sqrt 2)^2 = 2 := Real.sq_sqrt (by norm_num)
  have hδ : (Real.sqrt (1 - 2*r))^2 = 1 - 2*r := Real.sq_sqrt (by linarith)
  have hl (a : K) : (Real.sqrt 2 * x a) * (Real.sqrt 2 * y a) = 2*(x a*y a) := by
    calc
      _ = (Real.sqrt 2)^2 * (x a*y a) := by ring
      _ = _ := by rw [h₂]
  have hd : distSq x y = dot x x - 2 * dot x y + dot y y := by
    calc
      _ = ∑ a, (x a*x a - 2*(x a*y a) + y a*y a) :=
        Finset.sum_congr rfl fun a _ => by ring
      _ = _ := by simp only [dot, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.mul_sum]
  change (∑ a, lift r x a * lift r y a) = _
  rw [Fintype.sum_option]
  simp only [lift, hl, ← Finset.mul_sum]
  rw [← pow_two, hδ, hd, hx, hy]
  unfold dot; ring

theorem affineLift_dot {r : ℝ} (hr : r < 1/2) (b : ℝ) (l x : K → ℝ) :
    dot (affineLift r b l) (lift r x) = b + dot l x := by
  have hδ : Real.sqrt (1-2*r) ≠ 0 := ne_of_gt (Real.sqrt_pos.2 (by linarith))
  have h₂ : Real.sqrt 2 ≠ 0 := ne_of_gt (Real.sqrt_pos.2 (by norm_num))
  change (∑ a, affineLift r b l a * lift r x a) = _
  rw [Fintype.sum_option]
  simp only [affineLift, lift]
  rw [div_mul_cancel₀ _ hδ]
  congr 1
  exact Finset.sum_congr rfl fun a _ => by
    rw [← mul_assoc, div_mul_cancel₀ _ h₂]

theorem dot_smul (a : ℝ) (x y : K → ℝ) :
    dot (fun i => a*x i) y = a * dot x y := by
  unfold dot
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => mul_assoc _ _ _


/-- A nonempty affine port with clique support consumes the only spare Gram slot. -/
theorem affine_port_pairs (y : Y → K → ℝ) (r : ℝ) (hr : r < 1/2)
    (hc : Fintype.card Y + 1 = 2 * (Fintype.card K + 1))
    (hSphere : ∀ i, dot (y i) (y i) = r)
    (hDiam : ∀ i j, distSq (y i) (y j) ≤ 1)
    (hα : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
      distSq (y i) (y j) < 1 → distSq (y i) (y k) < 1 → distSq (y j) (y k) = 1)
    (b : ℝ) (l : K → ℝ)
    (hn : ∀ i, 0 ≤ b + dot l (y i))
    (hne : ∃ i, 0 < b + dot l (y i))
    (hclique : ∀ i j, i ≠ j → 0 < b + dot l (y i) → 0 < b + dot l (y j) →
      distSq (y i) (y j) = 1) :
    ∃ a, 0 < b + dot l (y a) ∧ ∀ i, i ≠ a →
      b + dot l (y i) = 0 ∧ ∃ j, j ≠ i ∧ y j = y i := by
  classical
  let v := fun i => lift r (y i)
  let z := affineLift r b l
  have hd (i j : Y) : dot (v i) (v j) = 1 - distSq (y i) (y j) :=
    lift_defect hr (hSphere i) (hSphere j)
  have hz (i : Y) : dot z (v i) = b + dot l (y i) := affineLift_dot hr b l (y i)
  have hzz : 0 < dot z z := by
    obtain ⟨i, hi⟩ := hne
    have hnot : ∃ j, z j ≠ 0 := by
      by_contra h
      push Not at h
      rw [← hz, dot] at hi
      simp [h] at hi
    obtain ⟨j, hj⟩ := hnot
    have hpos : 0 < z j * z j := mul_self_pos.mpr hj
    exact hpos.trans_le (Finset.single_le_sum
      (s := (Finset.univ : Finset (Option K))) (f := fun j => z j*z j)
      (fun j _ => mul_self_nonneg _) (Finset.mem_univ j))
  let a := Real.sqrt (dot z z)
  have ha : 0 < a := Real.sqrt_pos.2 hzz
  have ha2 : a^2 = dot z z := Real.sq_sqrt hzz.le
  let u := fun i => a⁻¹ * z i
  have hu (w : Option K → ℝ) : dot u w = a⁻¹ * dot z w := dot_smul _ _ _
  have huNorm : dot u u = 1 := by
    calc
      _ = a⁻¹ * (a⁻¹ * dot z z) := by rw [hu u, dot_comm z u, hu z]
      _ = 1 := by rw [← ha2]; field_simp
  have hp (i : Y) : dot u (v i) = a⁻¹ * (b + dot l (y i)) := by rw [hu, hz]
  obtain ⟨i, hi, hpairs⟩ := augmented_pairs v u
    (by simpa only [Fintype.card_option] using hc)
    huNorm
    (fun i => by simp [hd, distSq])
    (fun i j => by rw [hd]; exact sub_nonneg.mpr (hDiam i j))
    (fun i => by rw [hp]; exact mul_nonneg (inv_nonneg.mpr ha.le) (hn i))
    (fun i j k hji hki hjk hij hik => by
      rw [hd] at hij hik ⊢
      rw [hα i j k hji hki hjk (sub_pos.mp hij) (sub_pos.mp hik), sub_self])
    (fun i j hij hpi hpj => by
      rw [hp] at hpi hpj
      rw [hd, hclique i j hij (pos_of_mul_pos_right hpi (inv_nonneg.mpr ha.le))
        (pos_of_mul_pos_right hpj (inv_nonneg.mpr ha.le)), sub_self])
  refine ⟨i, ?_, ?_⟩
  · have h : dot u (v i) = 1 := by rw [hi, huNorm]
    rw [hp] at h
    exact pos_of_mul_pos_right (h ▸ zero_lt_one) (inv_nonneg.mpr ha.le)
  · intro j hj
    obtain ⟨hj₀, k, hk, hke⟩ := hpairs j hj
    rw [hp, mul_eq_zero] at hj₀
    refine ⟨hj₀.resolve_left (inv_ne_zero (ne_of_gt ha)), k, hk, ?_⟩
    funext e
    have he := congrFun hke (some e)
    change Real.sqrt 2 * y k e = Real.sqrt 2 * y j e at he
    exact mul_left_cancel₀ (ne_of_gt (Real.sqrt_pos.2 (by norm_num))) he

theorem disjoint_affine_ports (y : Y → K → ℝ) (r : ℝ) (hr : r < 1/2)
    (hc : Fintype.card Y + 1 = 2 * (Fintype.card K + 1))
    (hSphere : ∀ i, dot (y i) (y i) = r)
    (hDiam : ∀ i j, distSq (y i) (y j) ≤ 1)
    (hα : ∀ i j k, j ≠ i → k ≠ i → j ≠ k →
      distSq (y i) (y j) < 1 → distSq (y i) (y k) < 1 → distSq (y j) (y k) = 1)
    (b c : ℝ) (l m : K → ℝ)
    (hn : ∀ i, 0 ≤ b + dot l (y i))
    (hne : ∃ i, 0 < b + dot l (y i))
    (hclique : ∀ i j, i ≠ j → 0 < b + dot l (y i) → 0 < b + dot l (y j) →
      distSq (y i) (y j) = 1)
    (hdis : ∀ i, 0 < b + dot l (y i) → ¬ 0 < c + dot m (y i))
    (hclique₂ : ∀ i j, i ≠ j → 0 < c + dot m (y i) → 0 < c + dot m (y j) →
      distSq (y i) (y j) = 1) :
    ¬ ∃ i, 0 < c + dot m (y i) := by
  obtain ⟨a, ha, hpair⟩ := affine_port_pairs y r hr hc hSphere hDiam hα b l hn hne hclique
  rintro ⟨i, hi⟩
  have hia : i ≠ a := by
    rintro rfl
    exact hdis _ ha hi
  obtain ⟨_, j, hji, hj⟩ := hpair i hia
  have h := hclique₂ i j hji.symm hi (by simpa only [hj] using hi)
  simp [distSq, hj] at h

end BorsukLargePort

#print axioms BorsukLargePort.affine_port_pairs
#print axioms BorsukLargePort.disjoint_affine_ports
#print axioms BorsukLargePort.no_positive_dual_pair

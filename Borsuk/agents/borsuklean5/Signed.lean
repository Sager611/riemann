import Face

/-! Signed weights are adequate for variance. Above the four-anchor
threshold they must in fact be strictly positive. -/
noncomputable section
namespace Five
open Moment Set Metric
open scoped RealInnerProductSpace

variable {q : J → W} {u : W} {m : J → ℝ} {μ R h H : ℝ} {e : W}
    {p : J → W} {w : W} {S : ℝ}

lemma signed_variance (hr : Ring4 p S e) (hw : sum w = 1) (hm : cols p w = 0) :
    dev w.ofLp (1/4) + cost w.ofLp (deficit p) = 2*(3/8-S) := by
  have he := hr.bilinear w w
  rw [hm,inner_zero_left,real_inner_self_eq_norm_sq,EuclideanSpace.real_norm_sq_eq,
    pairing,hw] at he
  rw [dev_eq]
  unfold sum at hw
  rw [hw]
  unfold cost sqsum
  linarith

lemma signed_eq (hr : Ring4 p S e) (hw : sum w = 1) (hm : cols p w = 0) (i : J) :
    w i + ∑ j, deficit p i j*w j = 1-2*S := by
  have he := hr.bilinear (delta i) w
  rw [hm,inner_zero_right,delta_dot,delta_dot,sum_delta,op_apply,hw] at he
  linarith

lemma signed_pos (hr : Ring4 p S e) (hw : sum w = 1) (hm : cols p w = 0)
    (hd : Deficit (deficit p)) (hu : totalD (deficit p) ≤ 1) (hk : 36384/100000 ≤ S) :
    ∀ i, 0 < w i := by
  have he := signed_variance hr hw hm
  have hb : totalD (deficit p) < 1/2 :=
    (hd.budget (m := w.ofLp) hw hu (d := 3/8-36384/100000) (by linarith) (by norm_num)).trans_lt
      (by norm_num)
  obtain ⟨j,_,hj⟩ := Finset.exists_max_image Finset.univ (fun j => |w j|) Finset.univ_nonempty
  have hp : 0 < |w j| := by
    by_contra! h'
    have hz (i : J) : w i = 0 := abs_nonpos_iff.mp ((hj i (Finset.mem_univ _)).trans h')
    simp [sum,hz] at hw
  have aux (i : J) : |∑ k,deficit p i k*w k| < |w j|/2 := by
    apply (Finset.abs_sum_le_sum_abs _ _).trans_lt
    apply (Finset.sum_le_sum (g := fun k => deficit p i k * |w j|) ?_).trans_lt
    · rw [← Finset.sum_mul]
      linarith only [mul_lt_mul_of_pos_right ((hd.row_le i).trans_lt hb) hp]
    intro k hk'
    rw [abs_mul,abs_of_nonneg (hd.pos i k)]
    exact mul_le_mul_of_nonneg_left (hj k hk') (hd.pos i k)
  have he' : 0 ≤ 1-2*S := by
    obtain ⟨a,ha⟩ : ∃ a : J, 0 < w a := by
      by_contra! h'
      have hn := Finset.sum_nonpos (s := Finset.univ) fun i _ => h' i
      unfold sum at hw; linarith
    have hu : 0 < w j ∨ w j < 0 := (ne_of_lt hp |>.symm |> fun h => abs_ne_zero.mp h).gt_or_lt
    by_contra! hg
    have hw' (i : J) : w i < |w j|/2 := by
      have hh := (abs_lt.mp (aux i)).1
      linarith only [hh,hg,signed_eq hr hw hm i]
    rcases hu with hl|hl
    · have h' := hw' j
      rw [abs_of_pos hl] at h';linarith
    have lo := (abs_lt.mp (aux j)).2
    have l := (abs_lt.mp (aux a)).1
    rw [abs_of_neg hl] at lo l
    linarith only [lo,l,ha,signed_eq hr hw hm j,signed_eq hr hw hm a]
  have hg : |w j|/2 < 1-2*S := by
    have h₁ := abs_sub (1-2*S) (∑ k, deficit p j k*w k)
    rw [abs_of_nonneg he',show 1-2*S-(∑ k, deficit p j k*w k) = w j from
      (sub_eq_of_eq_add (signed_eq hr hw hm j).symm)] at h₁
    linarith [aux j]
  intro i
  linarith only [(abs_lt.mp (aux i)).2,signed_eq hr hw hm i,hg]

lemma total_projected (l : Light q u m μ R) (f : Foot q u e h H) (hl : 3659/10000 ≤ R)
    {c : Cell} (hb : r (minS c) ≤ R-h^2) (hd : r (minS c) > 1/4) :
    totalD (deficit (projected q e h)) ≤ r (budget c) := by
  obtain ⟨w,hw,hm⟩ := f.center
  have he := signed_variance (f.ring4 l) hw hm
  have hg : Deficit (deficit (projected q e h)) := by rw [shift_deficit]; exact deficit_ok l.pair
  have hu : totalD (deficit (projected q e h)) ≤ 1 := by rw [shift_deficit]; exact (l.coarse hl).le
  have ht : r (budget c) = 16*(3/8-r (minS c))/(1-8*(3/8-r (minS c))) := by
    unfold r budget gap;push_cast;rfl
  rw [ht]
  exact hg.budget (m := w.ofLp) hw hu (by linarith) (by linarith)

theorem high_S {X : Set W} (hx : Unit X) (hq : ∀ i, q i ∈ X) (l : Light q u m μ R)
    (f : Foot q u e h H) (hl : 3659/10000 ≤ R) (hs : 36384/100000 ≤ R-h^2) :
    Context.covered X := by
  obtain ⟨w,hw,hm⟩ := f.center
  have hr := f.ring4 l
  have hd : Deficit (deficit (projected q e h)) := by rw [shift_deficit];exact deficit_ok l.pair
  have hu : totalD (deficit (projected q e h)) ≤ 1 := by rw [shift_deficit];exact (l.coarse hl).le
  have hp := signed_pos hr hw hm hd hu hs
  have hy : Weighted (projected q e h) w.ofLp := ⟨hp,hw,hm⟩
  apply back (o := -(h • e)) hx
  apply anchored (hx.sub _) hy _ hr.sq hs
  · rintro _ ⟨x,hx',rfl⟩ i
    dsimp only [projected]
    rw [sub_neg_eq_add, add_sub_add_right_eq_sub, ← dist_eq_norm];exact hx x hx' _ (hq i)
  intro i j
  unfold projected;rw [add_sub_add_right_eq_sub];exact l.pair _ _

end Five

import Direction

noncomputable section
namespace Small

def minimum (s d f : ℝ) :=
  let v := 15461*b s f*(U:ℝ)^2/(50000*w s d f)
  69078000000000/(Real.sqrt (69078000000000+v)+Real.sqrt v)

def feasibleLength (s d f t : ℝ) := minimum s d f ≤ t ∧ t ≤ rt

lemma sqrt_floor {n : ℤ} {x : ℝ} (h : x ≤ n) : Real.sqrt x ≤ (up n:ℝ) :=
  (Real.sqrt_le_iff).mpr ⟨up_pos,h.trans (up_sq _)⟩

lemma min_positive {s d f : ℝ} (h : feasible s d f) :
    0 < minimum s d f := by
  have he := wpos (d:=d) (f:=f) h.2.1
  have hg := bpos (f:=f) h.2.1
  unfold minimum;dsimp only;positivity

lemma len_ge (a : Box) : 0 ≤ (len a:ℝ) := by
  unfold len;dsimp only
  exact_mod_cast Int.ediv_nonneg (by decide : (0:ℤ) ≤ 69078000000000)
    (add_nonneg (by exact_mod_cast (up_pos (n:=_))) (by exact_mod_cast (up_pos (n:=_))))

lemma len_spec {a : Box} {s d f : ℝ} (h : feasible s d f) (z : Inside a s d f)
    (hu : GoodBox a) : (len a:ℝ) ≤ minimum s d f := by
  have he := wpos (d:=d) (f:=f) h.2.1
  have hg := bpos (f:=f) h.2.1
  have h₀ : (0:ℝ) ≤ a.s.l := by exact_mod_cast hu.1
  have hl : 10*(a.s.l:ℝ) ≤ U := by linarith [h.2.1,z.1.1]
  let n := N a.s.l a.f.top
  let k := W a.s.l a.d.bot a.f.top
  let v := ceil (15461*n*(U*U)) (50000*k)
  let r := 15461*b s f*(U:ℝ)^2/(50000*w s d f)
  have hk : 0 < k := wint_pos hl
  have hq : r ≤ v := by
    apply le_trans _ (ceil_ge (by positivity : 0 < 50000*k))
    unfold r n k
    push_cast
    rw [bint,wint]
    have ht := mul_le_mul_of_nonneg_right (ratio h h₀ z.1.1 z.2.1.bot2 z.2.2.top2)
      (by positivity : (0:ℝ) ≤ 15461*U^2/50000)
    simp only [div_eq_mul_inv,mul_inv_rev] at ht ⊢
    linarith only [ht]
  have hr : 0 ≤ r := by unfold r;positivity
  have hl' : 69078000000000+r ≤ ((69078000000000+v:ℤ):ℝ) := by push_cast;linarith
  have hm := add_le_add (sqrt_floor hl') (sqrt_floor hq)
  have hp : 0 < Real.sqrt (69078000000000+r)+Real.sqrt r := by positivity
  have hp' : 0 < up (69078000000000+v)+up v := by exact_mod_cast hp.trans_le hm
  apply (floor_le hp').trans
  unfold minimum
  dsimp only
  push_cast
  exact div_le_div_of_nonneg_left (by norm_num) hp hm

lemma width_mono {a : Box} {s d f : ℝ} (h : feasible s d f) (z : Inside a s d f)
    (hu : GoodBox a) : 0 ≤ (direction a).x.l ∧ 0 ≤ (direction a).y.l ∧
    0 ≤ (direction a).x.h ∧ 0 ≤ (direction a).y.h := by
  have hh := dir_hits h z hu
  refine ⟨?_,?_,?_,?_⟩
  · exact_mod_cast (show (0:ℝ) ≤ (direction a).x.l from down_pos _)
  · exact_mod_cast (show (0:ℝ) ≤ (direction a).y.l from down_pos _)
  · exact_mod_cast (first_pos h).1.le.trans hh.1.2
  exact_mod_cast (first_pos h).2.trans hh.2.1.2

end Small

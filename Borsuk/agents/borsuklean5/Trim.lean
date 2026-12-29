import Narrow

noncomputable section
namespace Small

variable {a : Box} {s d f : ℝ}

lemma increase {x y z g : ℝ} (h : z^2 ≤ g^2) :
    b x z * w x y g ≤ b x g * w x y z := by
  unfold b w
  linarith only [mul_nonneg (sub_nonneg.mpr h) (sq_nonneg ((U:ℝ)-x)),
    mul_nonneg (sub_nonneg.mpr h) (sq_nonneg y)]

lemma ratio {x y z : ℝ} (hf : feasible s d f)
    (hx : 0 ≤ x) (hxs : x ≤ s) (hy : y^2 ≤ d^2) (hz : f^2 ≤ z^2) :
    b s f / w s d f ≤ b x z / w x y z := by
  have ht := hf.2.1
  have hg := hf.2.2.1
  have hl : 10*x ≤ (U:ℝ) := by linarith
  have hf' : f^2 ≤ s^2 := by simpa using pow_le_pow_left₀ (abs_nonneg _) hg 2
  apply le_trans (b := b x f / w x y f)
  · rw [div_le_div_iff₀ (wpos ht) (wpos hl)]
    exact sharp hx hxs ht hy hf'
  rw [div_le_div_iff₀ (wpos hl) (wpos hl)]
  exact increase hz

lemma domain (h : feasible s d f) (z : Inside a s d f) (hl : 0 ≤ a.s.l) :
    (mm:ℝ)*w a.s.l a.d.bot a.f.top ≤ nn*b a.s.l a.f.top := by
  have hx : 0 ≤ (a.s.l:ℝ) := by exact_mod_cast hl
  have hh : 10*(a.s.l:ℝ) ≤ U := by linarith [z.1.1,h.2.1]
  have hm : 0 < (nn:ℝ) := by norm_num [nn]
  have he := ratio h hx z.1.1 z.2.1.bot2 z.2.2.top2
  have hg : (mm:ℝ)/nn ≤ b s f/w s d f := by
    rw [div_le_div_iff₀ hm (wpos h.2.1),mul_comm (b s f)]
    exact h.2.2.2.2
  have hd := hg.trans he
  rw [div_le_div_iff₀ hm (wpos hh),mul_comm (b _ _)] at hd
  exact hd

lemma loss_bound (h : feasible s d f) : 15*(mm:ℝ)*d^2 ≤ loss s := by
  have hs := h.2.2.2.2
  have hh := pow_le_pow_left₀ (abs_nonneg _) h.2.2.1 2
  rw [sq_abs] at hh
  unfold b w mm nn at hs
  unfold loss mm nn
  push_cast at *
  linarith only [hh,hs]

lemma trim_spec (h : feasible s d f) (z : Inside a s d f) (hl : 0 ≤ a.s.l) :
    ∃ b, trim a = some b ∧ Inside b s d f ∧ 0 ≤ b.s.l ∧ b.s.h ≤ a.s.h := by
  have hm : (0:ℝ) < mm := by norm_num [mm]
  let k := 15*mm*a.d.bot*a.d.bot
  have hk : (k:ℝ) ≤ loss s := by
    unfold k
    push_cast
    linarith only [loss_bound h,mul_le_mul_of_nonneg_left z.2.1.bot2 hm.le]
  have hw := loss_mono z.1.1 h.2.1
  have hf : ¬ L a.s.l < k := by
    rw [not_lt]
    have he := hk.trans hw
    rw [← lint] at he
    exact_mod_cast he
  let y := if L a.s.h < k then cut k a.s.l a.s.h 24 else a.s.h
  have hy : s ≤ y := by unfold y;split;exact cut_le 24 hk z.1.2 h.2.1;exact z.1.2
  have hhi : y ≤ a.s.h := by unfold y;split;exact cut_upper ..;exact le_rfl
  let e := up (ceil (L a.s.l) (15*mm))
  have hd : |d| ≤ (e:ℝ) := by
    apply le_of_sq_le_sq _ up_pos
    rw [sq_abs]
    apply le_trans _ (up_sq _)
    apply le_trans _ (ceil_ge (by norm_num [mm] : 0 < 15*mm))
    rw [lint,le_div_iff₀ (by norm_num [mm] : 0 < ((15*mm:ℤ):ℝ))]
    push_cast
    linarith only [loss_bound h,hw]
  let b : Box := ⟨⟨max a.s.l (a.f.cap y).bot,y⟩,a.d.cap e,a.f.cap y⟩
  have hz : Inside b s d f := by
    have hh := z.2.2.cap (h.2.2.1.trans hy)
    refine ⟨⟨?_,hy⟩,z.2.1.cap hd,hh⟩
    change ((max a.s.l (a.f.cap y).bot:ℤ):ℝ) ≤ s
    rw [Int.cast_max]
    exact max_le z.1.1 (hh.bot.trans h.2.2.1)
  have hlo : 0 ≤ b.s.l := le_max_of_le_left hl
  have hp := domain h hz hlo
  rw [← wint,← bint] at hp
  have he : ¬ N b.s.l b.f.top * nn < W b.s.l b.d.bot b.f.top * mm := by
    rw [not_lt,mul_comm _ nn,mul_comm _ mm]; exact_mod_cast hp
  refine ⟨b,?_,hz,hlo,hhi⟩
  unfold trim
  dsimp only
  rw [ite_eq_right hf]
  change (if b.s.empty || b.d.empty || b.f.empty then none else
    if N b.s.l b.f.top * nn < W b.s.l b.d.bot b.f.top * mm then none else some b) = some b
  rw [hz.1.nonempty,hz.2.1.nonempty,hz.2.2.nonempty,ite_eq_right he];rfl

end Small

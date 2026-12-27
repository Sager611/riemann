import Chain

namespace Three.Dense

variable {X : Set Pt} {a a' : V} {n m i j : ℕ} {b : Bool}
    {f g : ℕ → Pt} {d e : ℕ → V} {δ : ℝ}

def orbit (b : Bool) (a : V) (i : ℕ) :=
  if i%4 = 0 then a else if i%4 = 1 then StepVec b a else
    if i%4 = 2 then neg a else neg (StepVec b a)

lemma spin (c : Chain X b a δ n f d) (hi : i ≤ n) : d i = orbit b (d 0) i := by
  induction i with
  | zero => rfl
  | succ i ih =>
    rw [(c.link i hi).2.2,ih (by omega)]
    have hi' : i%4 = 0 ∨ i%4 = 1 ∨ i%4 = 2 ∨ i%4 = 3 := by omega
    rcases hi' with h|h|h|h <;> cases b <;>
      simp [orbit, Nat.add_mod, h, StepVec, neg, V.left]

lemma sense (a v : V) (h : (i+j)%4 = 1 ∨ (i+j)%4 = 3) :
    (orbit true a i).dot (orbit false v j) =
      if (i+j)%4 = 1 then -a.det v else a.det v := by
  have hi : i%4 = 0 ∨ i%4 = 1 ∨ i%4 = 2 ∨ i%4 = 3 := by omega
  have hj : j%4 = 0 ∨ j%4 = 1 ∨ j%4 = 2 ∨ j%4 = 3 := by omega
  rcases hi with u|u|u|u <;> rcases hj with v|v|v|v <;>
    first | omega | (simp [orbit,u,v,Nat.add_mod,V.dot,V.det,StepVec,V.left,neg]; ring)

lemma sign_det {u v : V} (hu : signed a u) (hv : signed a' v) :
    |u.det v| = |a.det a'| := by
  rcases hu with rfl|rfl <;> rcases hv with rfl|rfl <;>
    simp [V.det,neg] <;> grind [abs_eq_max_neg]

lemma cross_chain (c : Chain X true a δ n f d) (c' : Chain X false a' δ m g e)
    (mX : Model X) (hi : I (f 0)) (hj : I (g 0))
    (sep : 1/5 ≤ |a.det a'|) :
    ∃ q : ℕ, q < 4 ∧ ∀ i j, i ≤ n → j ≤ m → (i+j)%4 = q →
      (f i).rad*(g j).rad ≤ 20 * (Other (f i) + Other (g j)) := by
  have hd := sign_det ((c.at' 0 (Nat.zero_le _)).ref hi) ((c'.at' 0 (Nat.zero_le _)).ref hj)
  rw [← hd,le_abs] at sep
  let q : ℕ := if 1/5 ≤ (d 0).det (e 0) then 1 else 3
  have hq : q = 1 ∨ q = 3 := by unfold q; split <;> simp
  refine ⟨q,by omega,?_⟩
  intro i j hin hjm hh
  have hn := c.at' i hin
  have hm := c'.at' j hjm
  have he : (d i).dot (e j) ≤ -(1/5) := by
    rw [spin c hin,spin c' hjm,sense _ _ (by omega)]
    unfold q at hh
    split at hh
    next h => rw [hh];simp;linarith
    next h => rw [hh];norm_num;rcases sep with h'|h' <;> linarith
  have hp := (abs_le.mp (dot_err hn.near hm.near)).2
  have he' : (f i).rad*(g j).rad/10 ≤ -(f i).b.dot (g j).b := by
    have hg := mul_pos hn.pos hm.pos
    linarith only [hp,hg,mul_le_mul_of_nonneg_right he hg.le]
  rcases c.alt mX hi hin with ⟨l,r⟩|⟨l,r⟩ <;>
    rcases c'.alt mX hj hjm with ⟨u,v⟩|⟨u,v⟩
  · omega
  · exact relation mX hn.mem hm.mem r v hn.low hm.low he'
  · rw [mul_comm,add_comm]
    exact relation mX hm.mem hn.mem v r hm.low hn.low (by rw [mul_comm,V.comm];exact he')
  omega

lemma extend_bound (c : Chain X b a δ n f d) (mX : Model X) (hi : i ≤ n)
    (u : ℝ) (_hu : 0 < u) (h : 2 * u ≤ 900 * Other (f i) / (f i).rad) :
    (∀ k, k+1=i → 2*u ≤ (f k).rad) ∧ (∀ k, k=i+1 → k≤n → 2*u ≤ (f k).rad) := by
  have g := c.at' i hi
  rw [le_div_iff₀ g.pos] at h
  have aux (k : ℕ) (hk : k ≤ n) (he : i+1 = k ∨ k+1 = i) : 2*u ≤ (f k).rad := by
    have h' := other (mX.good _ g.mem) (mX.good _ (c.at' k hk).mem) (Side c hi hk he)
    apply le_of_mul_le_mul_left _ g.pos
    linarith
  exact ⟨fun k hk => aux k (by omega) (.inr hk),fun k hk hkn => aux k hkn (.inl hk.symm)⟩

lemma conflict (c : Chain X true a δ n f d) (c' : Chain X false a' δ m g e)
    (mX : Model X) (hi : I (f 0)) (hj : I (g 0)) (sep : 1/5 ≤ |a.det a'|)
    {ρ : ℝ} (hn : 3 ≤ n) (hm : 4 ≤ m) (hf : ∀ i, i < n → (f i).rad < ρ)
    (hf' : ρ ≤ (f n).rad) (hg : ∀ j, j ≤ 4 → (g j).rad < ρ)
    (hg' : ∀ j, j ≤ m → m ≤ j+3 → ρ ≤ (g j).rad) : False := by
  obtain ⟨q,hq,h⟩ := cross_chain c c' mX hi hj sep
  let S (i : ℕ) := if i ≤ n then (f i).rad else 1
  let T (j : ℕ) := if j ≤ m then (g j).rad else 1
  have hs (i : ℕ) (hi : i ≤ n) : S i = (f i).rad := ite_eq_left hi
  have ht (i : ℕ) (hi : i ≤ m) : T i = (g i).rad := ite_eq_left hi
  apply HalfCircle.no_coexistence S T 2 ρ n m q (by norm_num) hq hn
  · intro i; unfold S;split
    next h => exact (c.at' i h).pos
    exact one_pos
  · intro i; unfold T;split
    next h => exact (c'.at' i h).pos
    exact one_pos
  · intro i hil;rw [hs i hil.le];exact hf i hil
  · rw [hs n le_rfl]; exact hf'
  · intro i hil; rw [ht i (hil.trans hm)]; exact hg i hil
  · intro i him hmi; rw [ht i him]; exact hg' i him hmi
  · exact hm
  intro i j hin hjm he
  have pi := (c.at' i hin).pos
  have pj := (c'.at' j hjm).pos
  rw [hs _ hin,ht _ hjm]
  by_cases hi' : 2*(g j).rad ≤ 900 * Other (f i) / (f i).rad
  · obtain ⟨u,v⟩ := extend_bound c mX hin _ pj hi'
    left; constructor
    · intro k hk;rw [hs k (by omega)];exact u k hk
    intro k hk hn';rw [hs k hn'];exact v k hk hn'
  have hj' : 2*(f i).rad ≤ 900 * Other (g j) / (g j).rad := by
    rw [le_div_iff₀ pi] at hi'
    rw [le_div_iff₀ pj]
    linarith only [h i j hin hjm he, hi',mul_pos pi pj]
  obtain ⟨u,v⟩ := extend_bound c' mX hjm _ pi hj'
  right; constructor
  · intro k hk;rw [ht k (by omega)];exact u k hk
  intro k hk hm';rw [ht k hm'];exact v k hk hm'

end Three.Dense

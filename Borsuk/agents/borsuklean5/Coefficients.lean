import Scores

namespace Five.Moment

def rho (c : Cell) (k j : J) : ℤ :=
  c.multipliers[3*k.val+j.val]?.getD 0

def L (c : Cell) : ℚ := ((c.multipliers[9]?.getD 365900 : ℤ):ℚ)/1000000

def minS (c : Cell) : ℚ :=
  if c.lo = 0 then 36384/100000 else L c - ((c.hi:ℚ)/1000000)^2

def gap (c : Cell) : ℚ := 3/8 - minS c

def budget (c : Cell) : ℚ := 16 * gap c / (1 - 8*gap c)

def bin (i : I) : ℚ := ![1, 1/2, -1/8, 1/16, -5/128, 7/256, -21/1024] i

def slope (s : ℚ) (i : I) : ℚ := bin i * (s/4)^i.val / 12
def charge (s : ℚ) (i : I) : ℚ := (-1:ℚ)^(i.val+1) * (s/4)^i.val / 8

def good (c : Cell) (k j : J) (α : Coeff) : Bool :=
  decide (0 < α.den) && decide (0 ≤ α.beta) && decide (α.beta = rho c k j) &&
  (List.finRange 7).all fun i => i == 0 ||
    (decide ((2:ℚ)*α.a i = α.den * slope (budget c) i) &&
     decide ((2:ℚ)*α.b i = α.den * charge (budget c) i))

def work (c : Cell) (f : J → J → Coeff) : Bool :=
  [0,1,2].all fun k => [0,1,2].all fun j => good c k j (f k j) && check (f k j) k j

noncomputable section

def payment (c : Cell) (k j : J) (w : I → ℝ) : ℝ :=
  ∑ r : Fin 6, ∑ x : J, ∑ y : J,
    (((slope (budget c) r.succ : ℚ) : ℝ) * xx j x * (ww k y + 6*(r.succ.val:ℝ) - 3) -
      ((rho c k j:ℝ)/2) * (charge (budget c) r.succ:ℝ)) *
      (emean w * (proj * emean w)^r.val) x y

lemma revenue_eq {c : Cell} {k j : J} {α : Coeff} (h : good c k j α = true)
    (w : I → ℝ) :
    revenue α k j (fun i => emean w * (proj * emean w)^(i.val-1)) =
      (α.den:ℝ) * payment c k j w := by
  simp only [good,Bool.and_eq_true,decide_eq_true_eq,List.all_eq_true,Bool.or_eq_true,
    beq_iff_eq] at h
  have he := h.1.2
  unfold revenue payment
  simp only [Finset.mul_sum,Fin.val_succ,Nat.add_sub_cancel]
  apply Finset.sum_congr rfl
  intro r _
  obtain ⟨a,b⟩ := (h.2 r.succ (by simp)).resolve_left (Fin.succ_ne_zero _)
  have a' : (2:ℝ)*α.a r.succ = (α.den:ℝ)*slope (budget c) r.succ := by exact_mod_cast a
  have b' : (2:ℝ)*α.b r.succ = (α.den:ℝ)*charge (budget c) r.succ := by exact_mod_cast b
  apply Finset.sum_congr rfl
  intro x _
  apply Finset.sum_congr rfl
  intro y _
  rw [he,a']
  have hb : (α.b r.succ:ℝ) = α.den * (charge (budget c) r.succ : ℝ) / 2 := by linarith
  rw [hb]
  ring

theorem paid {c : Cell} {f : J → J → Coeff} (h : work c f = true)
    (w : I → ℝ) (hw : ∀ i, 0 ≤ w i) (hu : ∑ i,w i = 1)
    {k j : J} (hk : k.val < 3) (hj : j.val < 3) :
    payment c k j w ≤ ((f k j).rhs:ℝ) / (f k j).den := by
  have mem (i : J) (hi : i.val < 3) : i ∈ [0,1,2] := by fin_cases i <;> simp_all
  obtain ⟨h₁,h₂⟩ := Bool.and_eq_true_iff.mp
    (List.all_eq_true.mp (List.all_eq_true.mp h k (mem k hk)) j (mem j hj))
  have he := moment_bound _ _ _ w hw hu h₂
  rw [revenue_eq h₁, mul_comm] at he
  have hd : 0 < (f k j).den := by
    simp only [good,Bool.and_eq_true,decide_eq_true_eq] at h₁
    exact h₁.1.1.1
  exact (le_div_iff₀ (by exact_mod_cast hd : (0:ℝ) < (f k j).den)).2 he

#print axioms paid
end
end Five.Moment

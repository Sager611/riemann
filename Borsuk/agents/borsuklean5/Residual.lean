import BlockForm

noncomputable section
namespace Small

def di (x y : Vec ℝ) := norm x + norm y - 2*prod x y
def approx (x y : Vec ℝ) (c s : ℤ) :=
  T*(norm x + norm y - (U:ℝ)^4) - 2*rotor c s x y - 2*(norm x + norm y)

def saturated (x y z w : Vec ℝ) :=
  approx x y cos0 sin0 ≤ 0 ∧ approx z y cos1 sin1 ≤ 0 ∧
  approx x w cos2 sin2 ≤ 0 ∧ (U:ℝ)^4 ≤ di z w

set_option maxHeartbeats 1500000 in
lemma account (c : Cert) (x y z w : Vec ℝ) (h : Qsym c) :
    form (fun i j : Fin 17 => entry c i j) (flat ⟨x,y,z,w⟩) =
      T*(ideal c.a x+ideal c.b y+ideal c.d z+ideal c.e w+c.c*(U:ℝ)^4) +
      c.l*approx x y cos0 sin0 + c.m*approx z y cos1 sin1 +
      c.n*approx x w cos2 sin2 - D*T*(di z w-(U:ℝ)^4) := by
  rw [expand]
  have h₀ := diagonal_eq c 0 x h.1
  have h₁ := diagonal_eq c 1 y h.2.1
  have h₂ := diagonal_eq c 2 z h.2.2.1
  have h₃ := diagonal_eq c 3 w h.2.2.2
  simp only [Fin.sum_univ_four] 
  simp [inc,Vec.get,Cert.get] at h₀ h₁ h₂ h₃ ⊢
  have sym := block_transpose c h
  have he := (pairs c x y).1
  have hg := (pairs c x w).2.1
  have hh := (pairs c y z).2.2.1
  have ht := (pairs c z w).2.2.2.1
  have hq := (pairs c x z).2.2.2.2.1
  have hr := (pairs c y w).2.2.2.2.2
  rw [sym x y 0 1,sym x z 0 2,sym x w 0 3,sym y z 1 2,sym y w 1 3,sym z w 2 3]
  unfold approx di
  linarith only [h₀,h₁,h₂,h₃,he,hg,hh,ht,hq,hr]

lemma reject (c : Cert) (x y z w : Vec ℝ) (h : Qsym c)
    (hc : signed c = true)
    (hd : pd 17 (freeze (fun i j : Fin 17 => entry c i j)) = true)
    (hx : ideal c.a x ≤ (c.a.bound:ℝ)*U^4)
    (hy : ideal c.b y ≤ (c.b.bound:ℝ)*U^4)
    (hz : ideal c.d z ≤ (c.d.bound:ℝ)*U^4)
    (hw : ideal c.e w ≤ (c.e.bound:ℝ)*U^4)
    (hs : saturated x y z w) : False := by
  have hp := pd_ok _ (symmetric c h) hd (flat ⟨x,y,z,w⟩)
  rw [account c x y z w h] at hp
  obtain ⟨a,b,d,f⟩ := of_decide_eq_true hc
  obtain ⟨h₁,h₂,h₃,h₄⟩ := hs
  have ha := mul_nonpos_of_nonneg_of_nonpos (by exact_mod_cast a : (0:ℝ) ≤ c.l) h₁
  have hb := mul_nonpos_of_nonneg_of_nonpos (by exact_mod_cast b : (0:ℝ) ≤ c.m) h₂
  have he := mul_nonpos_of_nonneg_of_nonpos (by exact_mod_cast d : (0:ℝ) ≤ c.n) h₃
  have hi := mul_nonneg (by norm_num [D,T] : (0:ℝ) ≤ ((D*T:ℤ):ℝ)) (sub_nonneg.mpr h₄)
  have f' : (c.c:ℝ)+c.a.bound+c.b.bound+c.d.bound+c.e.bound < 0 := by exact_mod_cast f
  have ho : ideal c.a x+ideal c.b y+ideal c.d z+ideal c.e w+c.c*(U:ℝ)^4 < 0 := by
    linarith only [hx,hy,hz,hw,mul_neg_of_neg_of_pos f' (pow_pos u0 4)]
  push_cast at hp hi
  linarith only [hp,ha,hb,he,hi,mul_neg_of_pos_of_neg t0 ho]

end Small

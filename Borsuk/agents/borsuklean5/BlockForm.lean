import Schur
import TreeBound

/-! Block expansion of the homogeneous certificate. The last coordinate
is U². Working coordinates are the actual geometric points times U². -/
noncomputable section
namespace Small

abbrev J := Fin 4

def tuple (x : Vec ℝ) : J → ℝ := ![x.x,x.y,x.z,x.t]

def flat (x : Vec (Vec ℝ)) (i : Fin 17) : ℝ :=
  if i.val = 16 then (U:ℝ)^2 else (x.get (i.val/4)).get (i.val%4)

def pack (i j : J) : Fin 17 := ⟨4*i.val+j.val,by omega⟩

lemma pack_eq (x : Vec (Vec ℝ)) (i j : J) : flat x (pack i j) = tuple (x.get i.val) j := by
  fin_cases i <;> fin_cases j <;> rfl

lemma sum17 (f : Fin 17 → ℝ) : ∑ i, f i = (∑ i, ∑ j, f (pack i j)) + f 16 := by
  simp only [Fin.sum_univ_succ,Finset.univ_eq_empty,Finset.sum_empty,add_zero]
  change f 0 + (f 1 + (f 2 + (f 3 + (f 4 + (f 5 + (f 6 + (f 7 + (f 8 + (f 9 + (f 10 + (f 11 + (f 12 + (f 13 + (f 14 + (f 15 + (f 16)))))))))))))))) =
    (f 0 + (f 1 + (f 2 + (f 3)))) + ((f 4 + (f 5 + (f 6 + (f 7)))) + ((f 8 + (f 9 + (f 10 + (f 11)))) + ((f 12 + (f 13 + (f 14 + (f 15))))))) + f 16
  ac_rfl

def quadBlock (c : Cert) (i j : J) (x y : Vec ℝ) : ℝ :=
  ∑ a : J, ∑ b : J, (block c i j a b:ℝ)*tuple x a*tuple y b

def blockLin (q : Quad) (x : Vec ℝ) :=
  q.lin.x*x.x + q.lin.y*x.y + q.lin.z*x.z + q.lin.t*x.t

def norm (x : Vec ℝ) := x.x^2+x.y^2+x.z^2+x.t^2

def prod (x y : Vec ℝ) := x.x*y.x+x.y*y.y+x.z*y.z+x.t*y.t

def rotor (c s : ℤ) (x y : Vec ℝ) :=
  c*(x.x*y.x+x.y*y.y)+s*(x.y*y.x-x.x*y.y)+T*(x.z*y.z+x.t*y.t)

def Qsym (c : Cert) := diag c.a ∧ diag c.b ∧ diag c.d ∧ diag c.e

lemma symmetric (c : Cert) (h : Qsym c) : Sym (fun i j : Fin 17 => entry c i j) := by
  have hh (i : J) (a b : J) : (c.get i).entry a b = (c.get i).entry b a := by
    have hg : diag (c.get i) := by
      fin_cases i
      · exact h.1
      · exact h.2.1
      · exact h.2.2.1
      exact h.2.2.2
    obtain ⟨h₁,h₂,h₃,h₄,h₅,h₆⟩ := hg
    fin_cases a <;> fin_cases b <;> simp [Quad.entry,Vec.get,h₁,h₂,h₃,h₄,h₅,h₆]
  intro i j
  simp only [entry]
  split_ifs <;> first | rfl | omega | skip
  all_goals
    unfold block
    have h₀ : (c.get (i.val/4)).entry (i.val%4) (j.val%4) =
        (c.get (i.val/4)).entry (j.val%4) (i.val%4) :=
      hh ⟨i.val/4,by omega⟩ ⟨_,by omega⟩ ⟨_,by omega⟩
    rcases lt_trichotomy (i.val/4) (j.val/4) with hlt | eq | hgt
    · simp [hlt,hlt.ne,hlt.ne',not_lt_of_ge hlt.le]
    · rw [← eq,h₀]; simp [eq_comm]
    simp [hgt,hgt.ne,hgt.ne',not_lt_of_ge hgt.le]

lemma block_transpose (c : Cert) (hc : Qsym c) (x y : Vec ℝ) (i j : J) :
    quadBlock c j i y x = quadBlock c i j x y := by
  unfold quadBlock
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro a _
  apply Finset.sum_congr rfl
  intro b _
  have he (r s u v : J) : entry c (pack r u) (pack s v) = block c r s u v := by
    unfold entry pack
    simp only
    rw [ite_eq_right (by omega),ite_eq_right (by omega)]
    congr <;> omega
  have hg := symmetric c hc (pack j b) (pack i a)
  dsimp only at hg
  rw [he,he] at hg
  rw [hg];ring

lemma diagonal_eq (c : Cert) (i : J) (x : Vec ℝ) (hg : diag (c.get i)) :
    quadBlock c i i x x + 2*T*(U:ℝ)^2*blockLin (c.get i) x =
      T*ideal (c.get i) x + (((inc c i:ℝ)-(if 2 ≤ i.val then (D:ℝ) else 0))*T-2*inc c i)*norm x := by
  obtain ⟨a,b,d,e,f,g⟩ := hg
  unfold quadBlock
  simp [tuple,block,Fin.sum_univ_four,Quad.entry,Vec.get,ideal,blockLin,norm,
    ← a,← b,← d,← e,← f,← g]
  split <;> ring

lemma pairs (c : Cert) (x y : Vec ℝ) :
    quadBlock c 0 1 x y = -(c.l:ℝ)*rotor cos0 sin0 x y ∧
    quadBlock c 0 3 x y = -(c.n:ℝ)*rotor cos2 sin2 x y ∧
    quadBlock c 1 2 x y = -(c.m:ℝ)*rotor cos1 sin1 y x ∧
    quadBlock c 2 3 x y = D*(T:ℝ)*prod x y ∧
    quadBlock c 0 2 x y = 0 ∧ quadBlock c 1 3 x y = 0 := by
  simp [quadBlock,Fin.sum_univ_four,block,cross,rot,rotor,tuple,prod]
  repeat' first | constructor | ring

lemma expand (c : Cert) (x : Vec (Vec ℝ)) :
    form (fun i j : Fin 17 => entry c i j) (flat x) =
    (∑ i : J, ∑ j : J, quadBlock c i j (x.get i) (x.get j)) +
      (∑ i : J, 2*T*(U:ℝ)^2*blockLin (c.get i) (x.get i)) +
      ((c.c:ℝ)-c.l-c.m-c.n+D)*T*U^4 := by
  have hh (i j a b : J) : entry c (pack i a) (pack j b) = block c i j a b := by
    unfold entry pack
    simp only
    rw [ite_eq_right (by omega),ite_eq_right (by omega)]
    congr <;> omega
  have hl (i a : J) : entry c 16 (pack i a) = (c.get i).lin.get a*T := by
    change (if (pack i a).val = 16 then _ else _) = _
    rw [ite_eq_right (by unfold pack;dsimp;omega)]
    unfold pack;dsimp only;congr <;> omega
  have hr (i a : J) : entry c (pack i a) 16 = (c.get i).lin.get a*T := by
    rw [← hl]
    simp [entry,show (pack i a).val ≠ 16 by unfold pack;dsimp;omega]
  have h₀ : entry c 16 16 = (c.c-c.l-c.m-c.n+D)*T := rfl
  have ht : flat x 16 = (U:ℝ)^2 := rfl
  unfold form
  simp only [sum17,hh,ht,pack_eq,Finset.sum_add_distrib]
  have hl' (i a : J) : entry c (16:Fin 17) (pack i a) = (c.get i).lin.get a*T := hl i a
  have hr' (i a : J) : entry c (pack i a) (16:Fin 17) = (c.get i).lin.get a*T := hr i a
  have h₀' : entry c (16:Fin 17) (16:Fin 17) = (c.c-c.l-c.m-c.n+D)*T := h₀
  simp only [hl',hr',h₀']
  have aux (i : J) :
      ∑ a : J, ∑ j : J, ∑ b : J, (block c i j a b:ℝ)*tuple (x.get i) a*tuple (x.get j) b =
      ∑ j : J, quadBlock c i j (x.get i) (x.get j) := by
    rw [Finset.sum_comm]; rfl
  simp only [aux]
  have lin (i : J) :
      (∑ a : J, (((c.get i).lin.get a * T:ℤ):ℝ)*tuple (x.get i) a*U^2) +
      (∑ a : J, (((c.get i).lin.get a * T:ℤ):ℝ)*(U:ℝ)^2*tuple (x.get i) a) =
      2*T*(U:ℝ)^2*blockLin (c.get i) (x.get i) := by
    simp [Fin.sum_univ_four,Vec.get,tuple,blockLin];ring
  rw [← add_assoc,add_assoc _ (∑ i : J, ∑ a : J, (((c.get i).lin.get a * T:ℤ):ℝ)*(U:ℝ)^2*tuple (x.get i) a),add_comm (∑ i : J, ∑ a : J, (((c.get i).lin.get a * T:ℤ):ℝ)*(U:ℝ)^2*tuple (x.get i) a),
    ← Finset.sum_add_distrib]
  simp only [lin]
  push_cast;ring

end Small

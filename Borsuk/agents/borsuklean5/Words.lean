import Sym

namespace Five.Moment

abbrev J := Fin 4
abbrev Mat (R : Type) := Matrix J J R

def freeze (f : J → J → ℤ) : Mat ℤ := Matrix.of f

def edge (i : I) (x y : J) : ℤ :=
  if i.val = 6 then 0 else
    let a : J := ![0,0,0,1,1,2,0] i
    let b : J := ![1,2,3,2,3,3,0] i
    if (x = a ∧ y = b) ∨ (x = b ∧ y = a) then 1 else 0

def base (x y : J) : ℤ := if x = y then 3 else -1

def sum4 (f : J → ℤ) := f 0 + f 1 + f 2 + f 3

/-- Raw data stores M₀ = count · I and Mₖ = Eᵢ (4P) Eⱼ ... Eₖ.
Thus projection for the leading factor and row sums both remain available. -/
structure Packet where
  rows : Vector (Vector (Vector ℤ 4) 4) 7

def make (f : I → Mat ℤ) : Packet :=
  ⟨Vector.ofFn fun i => Vector.ofFn fun j => Vector.ofFn (f i j)⟩

def Packet.read (m : Packet) (k : I) : Mat ℤ :=
  Matrix.of fun i j => m.rows[k.val][i.val][j.val]

instance : CoeFun Packet (fun _ => I → Mat ℤ) := ⟨Packet.read⟩
instance : Add Packet := ⟨fun a b => make fun i => a i + b i⟩

@[simp] lemma make_apply (f : I → Mat ℤ) (k : I) : (make f) k = f k := by
  ext i j; simp [Packet.read,make]

@[simp] lemma plus_apply (a b : Packet) (k : I) : (a+b) k = a k + b k := by
  exact make_apply (fun i => a i + b i) k

def unit : Packet := make fun k => if k.val = 0 then 1 else 0

def row (m : Packet) (k : I) : Mat ℤ :=
  if k.val = 0 then m 0 else
    freeze fun i j => sum4 fun r => base i r * m k r j

def step (i : I) (m : Packet) : Packet :=
  let a := make (row m)
  make fun k =>
    if k.val = 0 then m 0 else
      let M := a ⟨k.val - 1,by omega⟩
      freeze fun l j => sum4 fun r => edge i l r * M r j

def words := table step unit 6

lemma freeze_apply (f : J → J → ℤ) (i j : J) : freeze f i j = f i j := rfl

lemma sum4_eq (f : J → ℤ) : sum4 f = ∑ i, f i := by
  simp [Fin.sum_univ_four,sum4]

lemma step_zero (i : I) (m : Packet) : step i m 0 = m 0 := by
  simp [step]

lemma row_zero (m : Packet) : row m 0 = m 0 := rfl

lemma row_succ (m : Packet) (k : Fin 6) (i j : J) :
    row m k.succ i j = ∑ r, base i r * m k.succ r j := by
  simp [row,freeze_apply,sum4_eq]

lemma step_succ (i : I) (m : Packet) (k : Fin 6) (l j : J) :
    step i m k.succ l j = ∑ r, edge i l r * row m k.castSucc r j := by
  simp [step,freeze_apply,sum4_eq]
  rfl

end Five.Moment

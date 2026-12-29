import SmallCode

namespace Small

def splitQ (b : Box) : Nat × Int :=
  if 3*b.s.width ≥ b.d.width && b.s.width > 1 then (0,b.s.mid) else (1,b.d.mid)

def coarse (b : Box) := max (3*b.s.width) b.d.width

def conc (a : Box) : Nat → Bool
  | 0 => false
  | n+1 =>
    match trim a with
    | none => true
    | some b =>
      if 100*(direction b).x.l ≥ 92*U then true else
      let (k,m) := b.pick
      conc (b.left k m) n && conc (b.right k m) n

def separate (a b : Box) : Nat → Bool
  | 0 => false
  | n+1 =>
    match trim a, trim b with
    | some x, some y =>
      if dtest x y true then true else
      if coarse x ≥ coarse y then
        let (k,m) := splitQ x
        separate (x.left k m) y n && separate (x.right k m) y n
      else
        let (k,m) := splitQ y
        separate x (y.left k m) n && separate x (y.right k m) n
    | _,_ => true

structure Cert where
  l : Int
  m : Int
  n : Int
  c : Int
  a : Quad
  b : Quad
  d : Quad
  e : Quad
  deriving Repr, Inhabited

def Vec.get {α : Type} (x : Vec α) : Nat → α
  | 0 => x.x
  | 1 => x.y
  | 2 => x.z
  | _ => x.t

def Quad.entry (q : Quad) : Nat → Nat → Int
  | 0 => q.a.get
  | 1 => q.b.get
  | 2 => q.c.get
  | _ => q.d.get

def Cert.get (x : Cert) : Nat → Quad
  | 0 => x.a
  | 1 => x.b
  | 2 => x.d
  | _ => x.e

def cos0 : Int := 990268951101
def sin0 : Int := 139166822499
def cos1 : Int := 999618592047
def sin1 : Int := 27616488414
def cos2 : Int := 993734553589
def sin2 : Int := 111765992151

def rot (c s : Int) (i j : Nat) : Int :=
  if i = 0 && j = 0 || i = 1 && j = 1 then c else
  if i = 0 && j = 1 then -s else
  if i = 1 && j = 0 then s else
  if i = j then T else 0

def inc (x : Cert) : Nat → Int
  | 0 => x.l+x.n
  | 1 => x.l+x.m
  | 2 => x.m
  | _ => x.n

def cross (x : Cert) (i j a b : Nat) :=
  if i=0 && j=1 then -x.l * rot cos0 sin0 a b else
  if i=0 && j=3 then -x.n * rot cos2 sin2 a b else
  if i=1 && j=2 then -x.m * rot cos1 sin1 b a else
  if i=2 && j=3 && a=b then D*T else 0

def block (x : Cert) (i j a b : Nat) : Int :=
  if i = j then
    (x.get i).entry a b * T +
      if a=b then (inc x i - if 2 ≤ i then D else 0)*T-2*inc x i else 0
  else if i < j then cross x i j a b else cross x j i b a

def entry (x : Cert) (i j : Nat) : Int :=
  if i = 16 then
    if j = 16 then (x.c-x.l-x.m-x.n+D)*T else (x.get (j/4)).lin.get (j%4)*T
  else if j = 16 then (x.get (i/4)).lin.get (i%4)*T
  else block x (i/4) (j/4) (i%4) (j%4)

abbrev Sq (n : Nat) := Fin n → Fin n → Int

abbrev Store (n : Nat) := Vector (Vector Int n) n
def freeze {n : Nat} (M : Sq n) : Store n := Vector.ofFn fun i => Vector.ofFn (M i)
def thaw {n : Nat} (v : Store n) : Sq n := fun i j => v[i.val][j.val]

def step {n : Nat} (M : Sq (n+1)) (i j : Fin n) :=
  M i.succ j.succ - (M i.succ 0 * M 0 j.succ) / M 0 0 - (if i=j then (n:Int) else 0)

def pd : (n : Nat) → Store n → Bool
  | 0,_ => true
  | n+1,M => decide (0 < thaw M 0 0) && pd n (freeze (step (thaw M)))

def signed (x : Cert) :=
  decide (0 ≤ x.l ∧ 0 ≤ x.m ∧ 0 ≤ x.n ∧ x.c + x.a.bound+x.b.bound+x.d.bound+x.e.bound < 0)

def safe (x : Cert) (y : Vec Box) : Bool :=
  signed x && pd 17 (freeze (fun i j => entry x i j)) &&
  verify x.a false y.x 64 && verify x.b true y.y 64 &&
  verify x.d false y.z 64 && verify x.e true y.t 64

end Small

namespace Small

def param (a : Array Int) (n : Nat) : Int := a[n]?.getD 0

def readQ (a : Array Int) (k : Nat) : Quad :=
  let v := fun i => param a (8+14*k+i)
  ⟨⟨v 0,v 1,v 2,v 3⟩,⟨v 1,v 4,v 5,v 6⟩,⟨v 2,v 5,v 7,v 8⟩,
    ⟨v 3,v 6,v 8,v 9⟩,⟨v 10,v 11,v 12,v 13⟩,param a (4+k)⟩

def parse (a : Array Int) : Cert :=
  ⟨param a 0,param a 1,param a 2,param a 3,readQ a 0,readQ a 1,readQ a 2,readQ a 3⟩

def extract (s : String) := ((s.splitOn " ").map (fun a => (a.toInt?).getD 0)).toArray

def readings (a : Array Int) (n : Nat) : Box :=
  let v := fun i => param a (64+6*n+i)
  ⟨⟨v 0,v 1⟩,⟨v 2,v 3⟩,⟨v 4,v 5⟩⟩

def pilot (s : String) : Bool :=
  let a := extract s
  safe (parse a) ⟨readings a 0,readings a 1,readings a 2,readings a 3⟩

end Small

/-! Closed integer computations for the two phase exclusions. -/
namespace Small

def U : Int := 10000000
def T : Int := 1000000000000
def D : Int := 100000000
def rt : Int := 5560756
def mm : Int := 90992521
def nn : Int := 239042521

structure I where
  l : Int
  h : Int
  deriving Repr, Inhabited

structure Box where
  s : I
  d : I
  f : I
  deriving Repr, Inhabited

def full : Box := ⟨⟨0,1000000⟩,⟨-3333334,3333334⟩,⟨-1000000,1000000⟩⟩
def first : Box := {full with d := ⟨0,3333334⟩}
def positive : Box := {first with f := ⟨0,1000000⟩}

def I.cap (a : I) (t : Int) : I := ⟨max a.l (-t),min a.h t⟩
def I.neg (a : I) : I := ⟨-a.h,-a.l⟩
def I.bot (a : I) : Int := max 0 (max a.l (-a.h))
def I.top (a : I) : Int := max a.h (-a.l)
def I.mid (a : I) : Int := (a.l+a.h)/2
def I.rad (a : I) : Int := a.h-a.mid
def I.width (a : I) := a.h-a.l
def I.empty (a : I) := decide (a.h < a.l)

def next (n x : Nat) := (x+n/x)/2
def guess (n : Nat) : Nat :=
  let x := 1 <<< (n.log2/2+1)
  let a := next n (next n (next n x))
  let b := next n a
  let c := next n b
  min c (next n c)

def down (n : Int) : Int :=
  let a : Int := guess n.toNat
  if a*a ≤ n then a else 0
def ceil (n d : Int) := -((-n)/d)
def up (n : Int) : Int :=
  let a : Int := guess n.toNat
  if n ≤ a*a then a else
    if n ≤ (a+1)*(a+1) then a+1 else n+1

def rad (n w : Int) := down (n*(U*U)/w)
def ru (n w : Int) := up (ceil (n*(U*U)) w)
def W (s d f : Int) := 9*(U*U) - 30*U*s + 30*s*s + 15*d*d + 15*f*f
def N (s f : Int) := (2*U-5*s)*(2*U-5*s)+15*f*f
def L (s : Int) := nn * (4*(U*U)-20*U*s+40*s*s) - mm*(9*(U*U)-30*U*s+45*s*s)

def cut (z lo hi : Int) : Nat → Int
  | 0 => hi
  | n+1 =>
    if hi ≤ lo+1 then hi else
    let m := (hi+lo)/2
    if z ≤ L m then cut z m hi n else cut z lo m n

def trim (a : Box) : Option Box :=
  let z := 15*mm*a.d.bot*a.d.bot
  let b := L a.s.l
  if b < z then none else
    let u := if L a.s.h < z then cut z a.s.l a.s.h 24 else a.s.h
    let d := a.d.cap (up (ceil b (15*mm)))
    let f := a.f.cap u
    let s : I := ⟨max a.s.l f.bot,u⟩
    if s.empty || d.empty || f.empty then none else
      if N s.l f.top * nn < W s.l d.bot f.top * mm then none else some ⟨s,d,f⟩

structure Vec (α : Type) where
  x : α
  y : α
  z : α
  t : α
  deriving Repr, Inhabited

def Vec.map {α β : Type} (a : Vec α) (f : α → β) : Vec β :=
  ⟨f a.x,f a.y,f a.z,f a.t⟩

def uv (s : Int) := 3*U-5*s

def diff (s d f : I) : I :=
  ⟨if 0 ≤ d.l then rad (15*d.l*d.l) (W s.l d.l f.top)
    else -ru (15*d.l*d.l) (W s.h d.l f.bot),
   if d.h ≤ 0 then -rad (15*d.h*d.h) (W s.l d.h f.top)
    else ru (15*d.h*d.h) (W s.h d.h f.bot)⟩

def direction (b : Box) : Vec I :=
  let s := b.s
  let d := b.d
  let f := b.f
  ⟨⟨rad ((uv s.h)^2) (W s.h d.top f.top),ru ((uv s.l)^2) (W s.l d.bot f.bot)⟩,
   ⟨rad (5*s.l*s.l) (W s.l d.top f.top),ru (5*s.h*s.h) (W s.h d.bot f.bot)⟩,
   diff s d f,diff s f d⟩

def len (b : Box) : Int :=
  let n := N b.s.l b.f.top
  let w := W b.s.l b.d.bot b.f.top
  let v := ceil (15461*n*(U*U)) (50000*w)
  69078000000000/(up (69078000000000+v)+up v)

def swap (v : Vec I) : Vec I :=
  ⟨⟨(-2*v.x.h*T+2236067977499*v.y.l)/(3*T),ceil (-2*v.x.l*T+2236067977500*v.y.h) (3*T)⟩,
   ⟨(2236067977499*v.x.l+2*v.y.l*T)/(3*T),ceil (2236067977500*v.x.h+2*v.y.h*T) (3*T)⟩,
   v.t.neg,v.z.neg⟩

def I.low (a b : I) : Int :=
  min (min (a.l*b.l) (a.l*b.h)) (min (a.h*b.l) (a.h*b.h))

def dtest (a b : Box) (outer : Bool) : Bool :=
  let v := direction a
  let w := direction b
  let c := v.x.l*w.x.l-v.y.h*w.y.h
  let z := v.x.h*w.y.h+v.y.h*w.x.h
  let num := if outer then
      786256902960*c-617899735030*z-T*(v.z.top*w.t.top+v.t.top*w.z.top)
    else 763908125840*c-645325015225*z+T*(v.z.low w.t+v.t.low w.z)
  let x := len a
  let y := len b
  decide (0 ≤ c ∧ 0 < num ∧ 0 ≤ x ∧ 0 ≤ y ∧
    T*(U*U)*(x*x+y*y-U*U)+2*x*y*num > 0)

def Box.left (b : Box) (k : Nat) (m : Int) : Box :=
  match k with
  | 0 => {b with s.h := m}
  | 1 => {b with d.h := m}
  | _ => {b with f.h := m}

def Box.right (b : Box) (k : Nat) (m : Int) : Box :=
  match k with
  | 0 => {b with s.l := m}
  | 1 => {b with d.l := m}
  | _ => {b with f.l := m}

def Box.pick (b : Box) : Nat × Int :=
  if 4*b.s.width ≥ b.d.width && 4*b.s.width ≥ 2*b.f.width && b.s.width > 1 then
    (0,b.s.mid)
  else if b.d.width ≥ 2*b.f.width && b.d.width > 1 then (1,b.d.mid)
  else (2,b.f.mid)

structure Quad where
  a : Vec Int
  b : Vec Int
  c : Vec Int
  d : Vec Int
  lin : Vec Int
  bound : Int
  deriving Repr, Inhabited

def Vec.dot (a b : Vec Int) := a.x*b.x+a.y*b.y+a.z*b.z+a.t*b.t
def Quad.mul (q : Quad) (v : Vec Int) := Vec.mk (q.a.dot v) (q.b.dot v) (q.c.dot v) (q.d.dot v)

def g (y b : Int) (t : Int) := t*y+b*(U*U)
def mag (x : Int) := max x (-x)
def width (y b t : Int) := max (mag (g y b t)) (mag (g y b rt))

def quad (q : Quad) (c : Vec Int) (t : Int) : Int :=
  c.dot (q.mul c)*t*t + 2*q.lin.dot c*(U*U)*t

def error (q : Quad) (h : Vec Int) :=
  max q.a.x 0*h.x*h.x + max q.b.y 0*h.y*h.y + max q.c.z 0*h.z*h.z + max q.d.t 0*h.t*h.t +
    2*(mag q.a.y*h.x*h.y + mag q.a.z*h.x*h.z + mag q.a.t*h.x*h.t +
       mag q.b.z*h.y*h.z + mag q.b.t*h.y*h.t + mag q.c.t*h.z*h.t)

def center (a b t r : Int) : Bool :=
  let p := a*t*t+b*t
  let z := a*rt*rt+b*rt
  decide (p ≤ r ∧ z ≤ r ∧ (0 ≤ a ∨ b ≤ -2*a*t ∨ -2*a*rt ≤ b ∨ b*b ≤ -4*a*r))

def enough (q : Quad) (v : Vec I) (t : Int) : Bool :=
  let c := v.map I.mid
  let h := v.map I.rad
  let y := q.mul c
  let b := q.lin
  let k := width y.x b.x t*h.x + width y.y b.y t*h.y + width y.z b.z t*h.z + width y.t b.t t*h.t
  center (c.dot y) (2*b.dot c*(U*U)) t (q.bound*(U*U)*(U*U)-2*rt*k-rt*rt*error q h)

def verify (q : Quad) (j : Bool) (a : Box) : Nat → Bool
  | 0 => false
  | n+1 =>
    match trim a with
    | none => true
    | some b =>
      let v := direction b
      if enough q (if j then swap v else v) (len b) then true else
        let (k,m) := b.pick
        verify q j (b.left k m) n && verify q j (b.right k m) n

end Small

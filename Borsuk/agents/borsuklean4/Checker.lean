/-! Executable part of the interval certificate. All arithmetic uses unbounded integers. -/
namespace Three.Cert
def Q : Int := 16777216

structure Box where
  l : Int
  h : Int
  deriving Repr

def up (a b : Int) := -( -a / b)

namespace Box
def point (x : Int) : Box := ⟨x,x⟩
def one := point Q
def span (a b : Int) : Box := ⟨a * Q / b, up (a * Q) b⟩
def add (a b : Box) : Box := ⟨a.l + b.l, a.h + b.h⟩
def sub (a b : Box) : Box := ⟨a.l - b.h, a.h - b.l⟩
def neg (a : Box) : Box := ⟨-a.h, -a.l⟩
def meet (a b : Box) : Box := ⟨max a.l b.l, min a.h b.h⟩
def mul (a b : Box) : Box :=
  let u := a.l * b.l
  let v := a.l * b.h
  let w := a.h * b.l
  let z := a.h * b.h
  ⟨min (min u v) (min w z) / Q, up (max (max u v) (max w z)) Q⟩

instance : Add Box := ⟨add⟩
instance : Sub Box := ⟨sub⟩
instance : Neg Box := ⟨neg⟩
instance : Mul Box := ⟨mul⟩

end Box
open Box
structure Dir where
  x : Box
  y : Box
  L : Box
  deriving Repr

structure Cell where
  la : Box
  nu : Box
  deriving Repr

structure Pic where
  x : Box
  y : Box
  dot : Box
  det : Box
  r : Box
  deriving Repr

def plot (e : Dir) (c : Cell) : Pic :=
  let x := one + c.la * e.x - c.nu * e.y
  let y := c.la * e.y + c.nu * e.x
  let a := e.x + c.la
  let b := c.nu - e.y
  ⟨x, y, a, b, (x*x+y*y).meet (a*a+b*b)⟩

def proj (e : Dir) (p : Pic) := e.x * p.x + e.y * p.y
def orth (e : Dir) (p : Pic) := e.x * p.y - e.y * p.x + e.y
def cross (p q : Pic) := p.x * q.y - p.y * q.x
def turn (d e : Dir) (c : Cell) :=
  e.x + c.la * (d.x * e.x + d.y * e.y) + c.nu * (d.x * e.y - d.y * e.x)

def ms (p : Pic) : Int := (2*p.r.h) * Q / (3*p.r.h-Q)

def massLo (p : Pic) (sub : Bool) (a : Box) : Int :=
  if sub then max a.l (ms p) else max a.l p.x.l

def valid (e : Dir) (p : Pic) (sub : Bool) (a : Box) : Bool :=
  decide (p.y.l ≤ 0) && decide (0 ≤ p.dot.h) && decide (0 ≤ p.det.h) &&
  decide (massLo p sub a ≤ a.h) &&
  if sub then decide (p.x.l ≤ Q) && decide (Q ≤ p.r.h) &&
    decide (((point (ms p)) * (-e.y)).l ≤ p.det.h)
  else decide (Q ≤ a.h)

def cap (a b lhs rhs : Box) : Int := min b.h (up (a.h * rhs.h) lhs.l)
def factor (a b lhs rhs : Box) (lo : Int) : Bool :=
  decide (lhs.l ≤ rhs.h) || decide (lo ≤ cap a b lhs rhs)

def denom (z : Int) := 3 * Q - 2 * z
def nlo (r m : Int) := max 0 r * Q / denom m - Q
def dhi (r m : Int) := up (r * Q) (denom m) - Q

def alphaOK (r s : Box) (m k : Int) (nu pj : Box) : Bool :=
  decide (pj.l ≤ nu.h) || decide (denom k ≤ 0) ||
  decide (nlo r.l m ≤ 0) ||
  decide ((point (nlo r.l m) * pj).l ≤ (point (dhi s.h k) * nu).h)

def Box.width (a : Box) := a.h - a.l
def Box.low (a : Box) : Box := ⟨a.l,(a.l+a.h)/2⟩
def Box.high (a : Box) : Box := ⟨(a.l+a.h)/2,a.h⟩

def Cell.fork (c : Cell) : Cell × Cell :=
  if c.nu.width ≤ c.la.width then (⟨c.la.low,c.nu⟩,⟨c.la.high,c.nu⟩)
  else (⟨c.la,c.nu.low⟩,⟨c.la,c.nu.high⟩)

structure Chunk where
  cell : Cell
  mass : Box

def Chunk.fork (t : Chunk) : Chunk × Chunk :=
  if 10 * max t.cell.la.width t.cell.nu.width < 7 * t.mass.width then
    (⟨t.cell,t.mass.low⟩,⟨t.cell,t.mass.high⟩)
  else
    let pair := t.cell.fork
    (⟨pair.1,t.mass⟩, ⟨pair.2,t.mass⟩)

def tile {α : Type} (fork : α → α × α) (cut : α → Bool) : Nat → α → Bool
  | 0, c => cut c
  | n+1, c =>
    if cut c then true else
      let p := fork c
      tile fork cut n p.1 && tile fork cut n p.2

structure Band where
  l : Int
  h : Int
  deriving Repr

def Band.mass (b : Band) (sub : Bool) : Box :=
  if sub then ⟨1024 * Q / b.h, Q⟩ else ⟨Q, up (1536 * Q) b.l⟩

structure Query where
  d : Dir
  k : Chunk
  p : Pic
  sub : Bool

def possible (t : Query) (te : Box) (p : Pic) (sub : Bool) (m : Box) : Bool :=
  let lo := massLo p sub m
  let cr := cross t.p p
  let ce := p.dot
  (decide (0 ≤ cr.h) && factor t.k.mass m te ce lo &&
    (t.sub || decide (te.l ≤ ce.h) ||
     alphaOK t.p.r p.r t.k.mass.l (cap t.k.mass m te ce) t.k.cell.nu (orth t.d p))) ||
  (decide (cr.l ≤ 0) && factor t.k.mass m t.p.dot (proj t.d p) lo)

def reject (t : Query) (e : Dir) (te : Box) (sub : Bool) (m : Box) (c : Cell) : Bool :=
  let p := plot e c
  !(valid e p sub m && possible t te p sub m)

def startNu (sub : Bool) : Box := ⟨if sub then -(Q*3/8) else 0, 5*Q⟩

def cbox (e : Dir) (sub : Bool) : Cell :=
  ⟨⟨-e.x.h, e.L.h⟩,startNu sub⟩

def kill (b : Band) (t : Query) (e : Dir) : Bool :=
  let te := turn t.d e t.k.cell
  decide (0 < te.l) && decide (3*e.x.h < 2*te.l) && decide (e.x.h + e.L.h < te.l) &&
  tile Cell.fork (reject t e te false (b.mass false)) 24 (cbox e false) &&
  tile Cell.fork (reject t e te true (b.mass true)) 24 (cbox e true)

def exclude (b : Band) (d : Dir) (prev : List Dir) (sub : Bool) (k : Chunk) : Bool :=
  let p := plot d k.cell
  !valid d p sub k.mass || prev.any (kill b ⟨d,k,p,sub⟩)

def initial (b : Band) (d : Dir) (sub : Bool) : Chunk :=
  ⟨⟨⟨d.L.l,3*Q⟩,startNu sub⟩,b.mass sub⟩

def step (b : Band) (d : Dir) (prev : List Dir) : Bool :=
  tile Chunk.fork (exclude b d prev false) 44 (initial b d false) &&
  tile Chunk.fork (exclude b d prev true) 44 (initial b d true)

structure Entry where
  n : Int
  d : Int
  l : Int
  deriving Repr

namespace Entry
def den (a : Entry) := a.d*a.d+a.n*a.n
def co (a : Entry) := a.d*a.d-a.n*a.n
def si (a : Entry) := -(2*a.n*a.d)
def dir (a : Entry) := Dir.mk (span a.co a.den) (span a.si a.den) (span a.l 1024)
def ok (a : Entry) : Bool :=
  decide (0 < a.den) && decide (a.si < 0) && decide (0 ≤ a.l) && decide (a.l ≤ 1024) &&
    (decide (0 ≤ a.co) || decide (a.den - 6*a.co ≤ -10*a.si))

def final (a : Entry) : Bool :=
  decide (a.co < 0) && decide (a.l*a.den ≤ -1024*a.co)

def before (a e : Entry) : Bool := decide (0 < a.co * e.si - a.si * e.co)

def near (a e : Entry) : Bool :=
  let z := a.co * e.co + a.si * e.si
  decide (0 < z) &&
  decide (3*(1024*e.co + e.l*e.den)*a.den*a.den ≤ 2048*z*(a.co+3*a.den))

end Entry
abbrev Ix := Fin 47
abbrev Data := Ix → Entry

def data (xs : List Entry) : Data := fun i => xs[i.val]?.getD ⟨0,0,0⟩
def ids := List.finRange 47
def earlier (i : Ix) := (ids.filter (· < i)).reverse
def dirs (a : Data) (i : Ix) := (earlier i).map fun j => (a j).dir

def mesh (a : Data) (i : Ix) : Bool :=
  (a i).ok && (earlier i).all (fun j => (a i).before (a j)) &&
  (decide ((a i).den ≤ 2*(a i).co) || (earlier i).any (fun j => (a i).near (a j)))

def verify (b : Band) (a : Data) : Bool :=
  (a (Fin.last 46)).final && ids.all (mesh a) &&
    ids.all fun i => step b (a i).dir (dirs a i)

end Three.Cert

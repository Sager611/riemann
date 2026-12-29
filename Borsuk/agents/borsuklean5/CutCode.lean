/-! Homogeneous integer polytope checker. Crossings are restricted to
segments with at least three common tight inequalities. -/
namespace Five

structure H where
  x : Int
  y : Int
  z : Int
  t : Int
  d : Int
  deriving Repr

namespace H
def dot (p q : H) : Int := p.x*q.x + p.y*q.y + p.z*q.z + p.t*q.t + p.d*q.d
def sub (p q : H) : H := ⟨p.x-q.x,p.y-q.y,p.z-q.z,p.t-q.t,p.d-q.d⟩
def scale (a : Int) (p : H) : H := ⟨a*p.x,a*p.y,a*p.z,a*p.t,a*p.d⟩
def divide (p : H) (g : Int) := H.mk (p.x/g) (p.y/g) (p.z/g) (p.t/g) (p.d/g)
def common (p : H) : Int := Int.gcd p.x (Int.gcd p.y (Int.gcd p.z (Int.gcd p.t p.d)))
def shrink (p : H) := p.divide p.common
def meet (a p q : H) := ((scale (a.dot q) p).sub (scale (a.dot p) q)).shrink
def bind (L : List H) (p : H) := L.filter fun a => a.dot p == 0

def insertions (L : List H) (a : H) (right : List H) (p : H) : List H :=
  let active := bind L p
  (right.filter fun q => decide (3 ≤ (bind active q).length)).map (meet a p)

def clip (L : List H) (a : H) (v : List H) : List H :=
  let left := v.filter fun p => decide (a.dot p < 0)
  let right := v.filter fun q => decide (0 < a.dot q)
  (v.filter fun p => decide (a.dot p ≤ 0)) ++ left.flatMap (insertions L a right)

def run (L v : List H) : List H → List H
  | [] => v
  | a::r => run (a::L) (clip L a v) r

def initial (lo : Int) : List H :=
  [0,10].flatMap fun a => [0,10].flatMap fun b =>
    [0,10].flatMap fun c => [lo,10].map fun t => ⟨a,b,c,t,10⟩

def box (lo : Int) : List H :=
  [⟨-1,0,0,0,0⟩,⟨1,0,0,0,-1⟩,⟨0,-1,0,0,0⟩,⟨0,1,0,0,-1⟩,
   ⟨0,0,-1,0,0⟩,⟨0,0,1,0,-1⟩,⟨0,0,0,-10,lo⟩,⟨0,0,0,1,-1⟩]

def vertices (lo : Int) (cs : List H) := run (box lo) (initial lo) cs
end H

end Five

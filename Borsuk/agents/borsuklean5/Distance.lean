import CutCode

/-! Integer representation of a row and both cell diameter tests. -/
namespace Five

def scale : Int := 100000000
def grid : Int := 100000

structure Cut where
  label : Nat
  p : H
  deriving Repr

structure Cell where
  lo : Int
  hi : Int
  plane : H
  multipliers : List Int
  forms : List H
  below : List Cut
  above : List Cut
  deriving Repr

def gram (p : H) : H :=
  ⟨3*p.x+2*p.y+p.z,2*p.x+4*p.y+2*p.z,p.x+2*p.y+3*p.z,4*p.t,0⟩

def tangent (f p : H) : H :=
  let u := gram p
  let a := 4*grid*grid
  let b := 2*grid*scale
  ⟨a*f.x+b*u.x,a*f.y+b*u.y,a*f.z+b*u.z,a*f.t+b*u.t,a*f.d-scale*p.dot u⟩

def Cell.floor (c : Cell) : Int := if c.lo = 0 then -5 else -8
def Cell.cuts (c : Cell) (top : Bool) := if top then c.above else c.below

def Cell.planes (c : Cell) (top : Bool) : List H :=
  (if top then c.plane.scale (-1) else c.plane) ::
  ((c.cuts top).filterMap fun k => c.forms[k.label]?.map fun f => tangent f k.p)

def Cell.points (c : Cell) (top : Bool) := H.vertices c.floor (c.planes top)

def H.bary (p : H) : H :=
  ⟨3*p.x+2*p.y+p.z,-p.x+2*p.y+p.z,-p.x-2*p.y+p.z,4*p.t,-p.x-2*p.y-3*p.z⟩

def H.rev (p : H) (top : Bool) : H :=
  if top then ⟨p.x,p.d,p.z,p.t,p.y⟩ else ⟨p.d,p.z,p.y,p.t,p.x⟩

def H.sq (p : H) : Int := p.dot p

def within (top : Bool) (p q : H) : Bool :=
  let a := H.scale q.d p.bary
  let b := H.scale p.d (q.bary.rev top)
  decide ((a.sub b).sq * 10000000000 ≤ (4 * 99999 * p.d * q.d)^2)

def test (c : Cell) (top : Bool) : Bool :=
  let v := c.points top
  v.all (fun p => decide (0 < p.d) && v.all (within top p))

def both (c : Cell) := test c false && test c true

end Five

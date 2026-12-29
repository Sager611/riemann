import Coefficients

/-! Arithmetic tests underwriting each instance of the estimates.
All stored real parameters are clamped by rational inequalities. -/
namespace Five.Moment

def K : ℚ := 36384/100000
def U (c : Cell) : ℚ := ((c.multipliers[10]?.getD 366350 : ℤ):ℚ)/1000000
def G (c : Cell) : ℚ := 1-2*L c

def q : ℤ := 10^14
def root (x : ℚ) : ℚ := (Nat.sqrt (x.num.toNat * q.toNat^2 / x.den) : ℚ) / q
def up (x : ℚ) : ℚ := root x + 1/q

def lower (c : Cell) := (c.lo:ℚ)/1000000
def upperR (c : Cell) := (c.hi:ℚ)/1000000
def limit (c : Cell) := if c.multipliers.length = 9 then min (U c) (K + upperR c ^2) else U c
def freq (c : Cell) := if c.lo = 0 then budget c else
  min (budget c) (G c*(1+ up (limit c) / lower c) - 1)

def size (j : J) : ℚ := (j.val+1:ℚ)*(3-j.val)/4
def ratio (k : J) : ℚ := 1/(k.val+1:ℚ) - 1/4
def constant (k j : J) : ℚ := ((j.val:ℚ)+1)/4 -
  (max 0 ((k.val:ℚ)+j.val-2))/(k.val+1:ℚ)
def coeff (c : Cell) (k j : J) := c.forms[k.val]?.map
  (fun f => (![f.x,f.y,f.z,0] j : ℤ)) |>.getD 0

def range (x r u : ℚ) : Bool := decide (0 ≤ r ∧ r^2 ≤ x ∧ 0 ≤ u ∧ x ≤ u^2)

def sqrtOK (x : ℚ) := range x (root x) (up x)
def rem (x : ℚ) := 1-root (1-x) -
  ((List.finRange 6).map (fun i => |bin i.succ| * x^i.succ.val)).sum

def inv (x : ℚ) := 1/root (1-x) -
  ((List.finRange 6).map (fun i => |bin i.succ| * 2 * i.succ.val * x^i.val)).sum

def err (c : Cell) (k j : J) :=
  up (size j) * (up (ratio k) * rem (freq c) + freq c * inv (freq c)/4)

def derr (c : Cell) := (freq c)^7 / (32*(1-freq c))

def cap (c : Cell) (f : J → J → Coeff) (k j : J) :=
  constant k j - (((f k j).rhs:ℚ)/(f k j).den +
    (rho c k j:ℚ)/2 * (gap c + derr c) + err c k j)

def safe (c : Cell) (f : J → J → Coeff) (k j : J) : Bool :=
  let v := cap c f k j
  sqrtOK (size j) && sqrtOK (ratio k) &&
    decide ((coeff c k j:ℚ)/scale ≤ v * (if v < 0 then up 2 else root 2))

def horizontal (c : Cell) (f : J → J → Coeff) : Bool :=
  let n := freq c
  decide (0 < n ∧ n ≤ budget c ∧ budget c < 1 ∧ 0 < root (1-n) ∧
    0 ≤ rem n ∧ 0 ≤ inv n) &&
  sqrtOK (1-n) && sqrtOK 2 && sqrtOK (limit c) &&
  ([0,1,2] : List J).all fun k =>
    (match c.forms[k.val]? with
     | some p => decide (p.t = 0 ∧ (p.d:ℚ)/scale ≤ minS c - 1)
     | none => false) &&
    [0,1,2].all fun j => safe c f k j

def mu (c : Cell) :=
  min (1/5) (G c/2 + upperR c ^2 / (G c + 2*upperR c ^2))
def rise (c : Cell) := lower c * (1/mu c - 1)
def y2 (c : Cell) := limit c - rise c ^2
def yr (c : Cell) := up (y2 c)
def zr (c : Cell) := min (up (3/4) * yr c)
  ((G c/mu c - 1)/(4*root 2) + up (3/4)*yr c*(1-root (1-freq c)))
def eps (c : Cell) : ℚ := if U c ≤ 367/1000 then 76/100 else 79/100
def errH (c : Cell) := eps c * (upperR c - lower c)

def vertical (c : Cell) : Bool :=
  let a := lower c
  let b := upperR c
  sqrtOK (y2 c) && sqrtOK (3/4) && sqrtOK 3 &&
  match c.forms[3]?,c.forms[4]? with
  | some p, some r =>
    decide (p.x ≤ 0 ∧ p.y ≤ 0 ∧ p.z ≤ 0 ∧ (p.d:ℚ)/scale + |(p.t:ℚ)/scale+a+b| ≤ -min (limit c - a^2) K - errH c ∧
      (r.x:ℚ)/scale ≤ -up 3 * yr c ∧ (r.y:ℚ)/scale ≤ -2 * yr c ∧
      (r.z:ℚ)/scale ≤ -2 * zr c ∧ (r.d:ℚ)/scale + |(r.t:ℚ)/scale+2*rise c+a+b| ≤ L c-1+a^2+2*rise c*a-errH c)
  | _,_ => false

def cert (c : Cell) (f : J → J → Coeff) :=
  horizontal c f && if c.lo = 0 then decide (c.forms.length = 3)
  else vertical c && decide (c.forms.length = 5 ∧ 0 < c.lo ∧ c.lo ≤ c.hi ∧ c.hi ≤ 156000 ∧ 3659/10000 ≤ L c ∧ L c ≤ limit c ∧ limit c ≤ 3884/10000)

end Five.Moment

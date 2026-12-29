import MatrixCode

namespace Small

def put (v : Vec Box) (i : Nat) (b : Box) : Vec Box :=
  match i with
  | 0 => {v with x := b}
  | 1 => {v with y := b}
  | 2 => {v with z := b}
  | _ => {v with t := b}

def rootBox : Vec Box := ⟨first,full,full,full⟩

def dead (w : Vec Box) := (trim w.x).isNone || (trim w.y).isNone ||
  (trim w.z).isNone || (trim w.t).isNone

def impossible (w : Vec Box) : Bool :=
  match trim w.x,trim w.y with
  | some a,some b => dtest a b false
  | _,_ => true

inductive Job
  | split (i k : Nat) (m : Int)
  | empty
  | order
  | dist
  | matrix (x : Cert)

def read (s : String) : Job :=
  if s == "D" then .dist else
  if s == "I" then .empty else
  if s == "O" then .order else
  let a := extract s
  if s.startsWith "S" then .split (param a 1).toNat (param a 2).toNat (param a 3)
  else .matrix (parse a)

abbrev Stack := List (Vec Box)
def apply (w : Vec Box) (tail : Stack) : Job → Option Stack
  | .split i k m =>
    if k = 0 → 0 ≤ m ∧ 10*m ≤ U then
      some (put w i ((w.get i).left k m) :: put w i ((w.get i).right k m) :: tail)
    else none
  | .empty => if dead w then some tail else none
  | .order => if w.x.d.h < w.y.d.bot then some tail else none
  | .dist => if impossible w then some tail else none
  | .matrix x => if safe x w then some tail else none

def check : Stack → List String → Option Stack
  | l, [] => some l
  | [],_::_ => none
  | w::ws,s::ss =>
    match apply w ws (read s) with
    | none => none
    | some u => check u ss

deriving instance DecidableEq for I, Box, Vec
def part (s : String) (start goal : Stack) : Bool :=
  decide (check start (s.splitOn "\n") = some goal)

end Small

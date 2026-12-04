import LNPhiChk

/-! Kernel-cost pilot 2 (not a deliverable): count boxOK evaluations per depth-4 subtree. -/

namespace Borsuk58
namespace ThmA

def bbCount (n : ℕ) (η : ℚ) : ℕ → Box → Bool × ℕ
  | 0, b => (boxOK n η b, 1)
  | k + 1, b =>
    if boxOK n η b then (true, 1) else
      match bbCount n η k b.split.1 with
      | (true, c1) => match bbCount n η k b.split.2 with
        | (r2, c2) => (r2, 1 + c1 + c2)
      | (false, c1) => (false, 1 + c1)

def sub : List Bool → Box → Box
  | [], b => b
  | x :: xs, b => sub xs (if x then b.split.2 else b.split.1)

def paths : ℕ → List (List Bool)
  | 0 => [[]]
  | k + 1 => (paths k).flatMap fun p => [p ++ [false], p ++ [true]]

#eval (bbCount 5 (1/1000) 30 root).2
#eval (paths 4).map fun p => (p.map fun x => if x then 1 else 0, bbCount 5 (1/1000) 26 (sub p root))
#eval (paths 6).map fun p => (p.map fun x => if x then 1 else 0, (bbCount 5 (1/1000) 24 (sub p root)).2)

end ThmA
end Borsuk58

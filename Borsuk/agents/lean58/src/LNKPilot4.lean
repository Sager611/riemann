import LNPhiChk

/-! Kernel-cost pilot (not a deliverable): subtree with 45 boxOK evaluations. -/

namespace Borsuk58
namespace ThmA

def sub : List Bool → Box → Box
  | [], b => b
  | x :: xs, b => sub xs (if x then b.split.2 else b.split.1)

set_option maxRecDepth 100000 in
theorem kp45 : bb 5 (1 / 1000) 24 (sub [false, false, true, false, true, false] root) = true := by decide +kernel

end ThmA
end Borsuk58

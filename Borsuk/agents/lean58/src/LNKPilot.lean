import LNPhiChk

/-! Kernel-cost pilot (not a deliverable). -/

namespace Borsuk58
namespace ThmA

set_option maxRecDepth 100000

theorem kp0 : bb 5 (1 / 1000) 0 root = false := by decide +kernel

theorem kp4 : bb 5 (1 / 1000) 4 root = false := by decide +kernel

end ThmA
end Borsuk58

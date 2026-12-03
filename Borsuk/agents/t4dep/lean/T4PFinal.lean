import L7DRFinal
import T4PAsm
import T4PC_00
import T4PC_01
import T4PC_02
import T4PC_03
import T4PC_04
import T4PC_05
import T4PC_06
import T4PC_07
import T4PC_08
import T4PC_09
import T4PC_10
import T4PC_11
import T4PC_12
import T4PC_13
import T4PC_14
import T4PC_15
import T4PC_16
import T4PC_17
import T4PC_18
import T4PC_19
import T4PC_20
import T4PC_21
import T4PC_22
import T4PC_23
import T4PC_24
import T4PC_25
import T4PC_26
import T4PC_27
import T4PC_28
import T4PC_29

/-! # T4PFinal: T4Rule (365/1000) and the route with Open4 (365/1000) (agent t4dep)

Theorem B(0.365) (Borsuk/agents/t4dep/BAND.md): 30 cone certificates (T4PC_00 … T4PC_29, native_decide of the checker
T4PChk.coneOK on t4pd's certificates, data/T4P_cXX.txt with the sha256 in DATA_SHA256.txt), the checker soundness
(cone_sound) and the reduction (T4PRed, T4PAsm) give T4Rule (365/1000). With lean7's Band5 and P7Rule (759/2000):
Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8). -/

namespace T4P

theorem cones_good : ∀ c : Fin 30, ∃ C : Cone, ConeGood (chT c) (rkT c) C := by
  intro c
  fin_cases c
  · exact ⟨_, cone_sound _ _ _ cone_ok_00⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_01⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_02⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_03⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_04⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_05⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_06⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_07⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_08⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_09⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_10⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_11⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_12⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_13⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_14⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_15⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_16⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_17⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_18⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_19⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_20⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_21⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_22⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_23⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_24⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_25⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_26⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_27⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_28⟩
  · exact ⟨_, cone_sound _ _ _ cone_ok_29⟩

/-- **T4Rule (365/1000)**: four contacts and r ≥ 0.365 ⇒ K splits into 5 parts of diameter < 1. -/
theorem T4Rule_365 : Settle4.T4Rule (365/1000) := T4Rule_of_cones cones_good

end T4P

namespace Settle4

/-- **Route with Open4 lowered to 0.365**: Borsuk(4) ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8). -/
theorem borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8) := by
  rw [borsuk4_iff_open _ _ T4P.T4Rule_365 L7F.P7Rule_759]
  exact ⟨fun ⟨h3, h4, h5⟩ => ⟨h3, h4, open5_mono h5⟩, fun ⟨h3, h4, h5⟩ => ⟨h3, h4, open5_of_band5 band5 h5⟩⟩

end Settle4

#print axioms T4P.T4Rule_365
#print axioms Settle4.borsuk4_iff_open_365

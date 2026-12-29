import Analytic
import Choose
import Checked
import High0
import High1
import High2
import High3
import High4
import High5
import High6
import High7
import High8
import High9
import High10
import High11
import High12
import High13
import High14

namespace Five
open Moment

def higher : List (List Invoice) :=
  [block0,block1,block2,block3,block4,block5,block6,block7,block8,block9,block10,block11,block12,block13,block14]

def allRows : List Invoice := rows ++ higher.flatten
def endpoints : List ℚ :=
  (0 :: 1 :: allRows.flatMap (fun x => [lower x.1,upperR x.1])).mergeSort

theorem upperOK : ∀ l ∈ higher, l.all (fun r => cert r.1 r.2 && both r.1 && work r.1 r.2) = true := by
  intro l hl
  simp only [higher,List.mem_cons,List.not_mem_nil,or_false] at hl
  rcases hl with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact high0
  · exact high1
  · exact high2
  · exact high3
  · exact high4
  · exact high5
  · exact high6
  · exact high7
  · exact high8
  · exact high9
  · exact high10
  · exact high11
  · exact high12
  · exact high13
  · exact high14

theorem allOK (x : Invoice) (h : x ∈ allRows) : Good x := by
  rcases List.mem_append.mp h with h|h
  · have hh := documented x h
    have hg : x.1 ∈ cells := by
      rw [show cells = rows.map Prod.fst from rfl]
      exact List.mem_map.mpr ⟨_,h,rfl⟩
    exact ⟨hh.1,verified _ hg,hh.2⟩
  obtain ⟨l,hl,hx⟩ := List.mem_flatten.mp h
  have he := List.all_eq_true.mp (upperOK l hl) x hx
  simp only [Bool.and_eq_true] at he
  exact ⟨he.1.1,he.1.2,he.2⟩

theorem grid_data : ranges endpoints allRows = true ∧ endpoints.head? = some 0 ∧
    endpoints.getLast? = some 1 ∧ 2 ≤ endpoints.length := by native_decide

theorem select_band {R h : ℝ} (hl : 3659/10000 ≤ R) (hu : R ≤ 3884/10000)
    (hp : 0 ≤ h) (hh : 16*h^2 ≤ R) (hg : R-h^2 < 36384/100000) :
    ∃ c b, Band c b R h :=
  grid_sound allOK grid_data.1 grid_data.2.1 grid_data.2.2.1 grid_data.2.2.2 hl hu hp hh hg

end Five

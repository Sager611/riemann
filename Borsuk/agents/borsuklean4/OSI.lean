import Finite
import Table
import OK0
import OK1
import OK2
import OK3
import OK4
import OK5
import OK6
import OK7
import OK8
import OK9
import OK10
import OK11

/-! Composition of the twelve closed bands. Native evaluation is used only
for verify applied to the explicit data, once per band. -/
namespace Three
open Cert

theorem osi : OSI := by
  intro μ lo hi
  rcases le_or_gt (1024*μ) 1028 with h | h0
  · apply row_spec ok0 lo hi
    constructor <;> norm_num [b0] <;> linarith
  rcases le_or_gt (1024*μ) 1036 with h | h1
  · apply row_spec ok1 lo hi
    constructor <;> norm_num [b1] <;> linarith
  rcases le_or_gt (1024*μ) 1040 with h | h2
  · apply row_spec ok2 lo hi
    constructor <;> norm_num [b2] <;> linarith
  rcases le_or_gt (1024*μ) 1048 with h | h3
  · apply row_spec ok3 lo hi
    constructor <;> norm_num [b3] <;> linarith
  rcases le_or_gt (1024*μ) 1056 with h | h4
  · apply row_spec ok4 lo hi
    constructor <;> norm_num [b4] <;> linarith
  rcases le_or_gt (1024*μ) 1064 with h | h5
  · apply row_spec ok5 lo hi
    constructor <;> norm_num [b5] <;> linarith
  rcases le_or_gt (1024*μ) 1072 with h | h6
  · apply row_spec ok6 lo hi
    constructor <;> norm_num [b6] <;> linarith
  rcases le_or_gt (1024*μ) 1088 with h | h7
  · apply row_spec ok7 lo hi
    constructor <;> norm_num [b7] <;> linarith
  rcases le_or_gt (1024*μ) 1120 with h | h8
  · apply row_spec ok8 lo hi
    constructor <;> norm_num [b8] <;> linarith
  rcases le_or_gt (1024*μ) 1184 with h | h9
  · apply row_spec ok9 lo hi
    constructor <;> norm_num [b9] <;> linarith
  rcases le_or_gt (1024*μ) 1312 with h | h10
  · apply row_spec ok10 lo hi
    constructor <;> norm_num [b10] <;> linarith
  apply row_spec ok11 lo hi
  constructor <;> norm_num [b11] <;> linarith

theorem finite : C := finite_of_osi osi

#print axioms osi
#print axioms finite
end Three

import Label
import Row0
import Row1
import Row2
import Row3
import Row4
import Row5
import Row6
import Row7
import Row8
import Row9
import Row10
import Row11
import Row12
import Row13
import Row14
import Row15
import Row16
import Row17
import Row18
import Row19
import Row20
import Row21
import Row22
import Row23
import Row24
import Row25
import Row26
import Row27
import Row28
import Row29
import Row30
import Row31
import Row32
import Row33
import Row34
import Row35
import Row36
import Row37
import Row38
import Row39
import Row40
import Row41
import Row42
import Row43
import Row44
import Row45
import Row46
import Row47
import Row48
import Row49
import Row50

namespace Five

def cells : List Cell := [c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11,c12,c13,c14,c15,c16,c17,c18,c19,c20,c21,c22,c23,c24,c25,c26,c27,c28,c29,c30,c31,c32,c33,c34,c35,c36,c37,c38,c39,c40,c41,c42,c43,c44,c45,c46,c47,c48,c49,c50]

lemma verified : ∀ c ∈ cells, both c = true := by
  simp only [cells,List.mem_cons,List.not_mem_nil,or_false]
  intro c hc
  rcases hc with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact poly0
  · exact poly1
  · exact poly2
  · exact poly3
  · exact poly4
  · exact poly5
  · exact poly6
  · exact poly7
  · exact poly8
  · exact poly9
  · exact poly10
  · exact poly11
  · exact poly12
  · exact poly13
  · exact poly14
  · exact poly15
  · exact poly16
  · exact poly17
  · exact poly18
  · exact poly19
  · exact poly20
  · exact poly21
  · exact poly22
  · exact poly23
  · exact poly24
  · exact poly25
  · exact poly26
  · exact poly27
  · exact poly28
  · exact poly29
  · exact poly30
  · exact poly31
  · exact poly32
  · exact poly33
  · exact poly34
  · exact poly35
  · exact poly36
  · exact poly37
  · exact poly38
  · exact poly39
  · exact poly40
  · exact poly41
  · exact poly42
  · exact poly43
  · exact poly44
  · exact poly45
  · exact poly46
  · exact poly47
  · exact poly48
  · exact poly49
  · exact poly50

/-- All 51 rows, including the anchor row. No assumed external cell enumeration. -/
theorem certified {E : Type*} [MetricSpace E] {X : Set E} {c : Cell}
    (h : c ∈ cells) (m : Map X c) :
    ∃ A : Fin 5 → Set E, X ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ X) ≤ 99999/100000 :=
  m.cover (verified _ h)

#print axioms certified

end Five

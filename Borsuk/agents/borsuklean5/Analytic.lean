import Envelope
import Bill0
import Bill1
import Bill2
import Bill3
import Bill4
import Bill5
import Bill6
import Bill7
import Bill8
import Bill9
import Bill10
import Bill11
import Bill12
import Bill13
import Bill14
import Bill15
import Bill16
import Bill17
import Bill18
import Bill19
import Bill20
import Bill21
import Bill22
import Bill23
import Bill24
import Bill25
import Bill26
import Bill27
import Bill28
import Bill29
import Bill30
import Bill31
import Bill32
import Bill33
import Bill34
import Bill35
import Bill36
import Bill37
import Bill38
import Bill39
import Bill40
import Bill41
import Bill42
import Bill43
import Bill44
import Bill45
import Bill46
import Bill47
import Bill48
import Bill49
import Bill50

namespace Five.Moment

def rows : List (Cell × (J → J → Coeff)) :=
  [(c0,bill0),
   (c1,bill1),
   (c2,bill2),
   (c3,bill3),
   (c4,bill4),
   (c5,bill5),
   (c6,bill6),
   (c7,bill7),
   (c8,bill8),
   (c9,bill9),
   (c10,bill10),
   (c11,bill11),
   (c12,bill12),
   (c13,bill13),
   (c14,bill14),
   (c15,bill15),
   (c16,bill16),
   (c17,bill17),
   (c18,bill18),
   (c19,bill19),
   (c20,bill20),
   (c21,bill21),
   (c22,bill22),
   (c23,bill23),
   (c24,bill24),
   (c25,bill25),
   (c26,bill26),
   (c27,bill27),
   (c28,bill28),
   (c29,bill29),
   (c30,bill30),
   (c31,bill31),
   (c32,bill32),
   (c33,bill33),
   (c34,bill34),
   (c35,bill35),
   (c36,bill36),
   (c37,bill37),
   (c38,bill38),
   (c39,bill39),
   (c40,bill40),
   (c41,bill41),
   (c42,bill42),
   (c43,bill43),
   (c44,bill44),
   (c45,bill45),
   (c46,bill46),
   (c47,bill47),
   (c48,bill48),
   (c49,bill49),
   (c50,bill50)]

theorem fixed : rows.all (fun r => cert r.1 r.2) = true := by native_decide

lemma documented : ∀ r ∈ rows, cert r.1 r.2 = true ∧ work r.1 r.2 = true := by
  intro r hr
  refine ⟨List.all_eq_true.mp fixed r hr,?_⟩
  simp only [rows,List.mem_cons,List.not_mem_nil,or_false] at hr
  rcases hr with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact work0
  · exact work1
  · exact work2
  · exact work3
  · exact work4
  · exact work5
  · exact work6
  · exact work7
  · exact work8
  · exact work9
  · exact work10
  · exact work11
  · exact work12
  · exact work13
  · exact work14
  · exact work15
  · exact work16
  · exact work17
  · exact work18
  · exact work19
  · exact work20
  · exact work21
  · exact work22
  · exact work23
  · exact work24
  · exact work25
  · exact work26
  · exact work27
  · exact work28
  · exact work29
  · exact work30
  · exact work31
  · exact work32
  · exact work33
  · exact work34
  · exact work35
  · exact work36
  · exact work37
  · exact work38
  · exact work39
  · exact work40
  · exact work41
  · exact work42
  · exact work43
  · exact work44
  · exact work45
  · exact work46
  · exact work47
  · exact work48
  · exact work49
  · exact work50

end Five.Moment

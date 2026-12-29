import SmallLeaves
import Piece0
import Piece1
import Piece2
import Piece3
import Piece4
import Piece5
import Piece6
import Piece7
import Piece8
import Piece9
import Piece10
import Piece11
import Piece12
import Piece13
import Piece14
import Piece15
import Piece16
import Piece17
import Piece18
import Piece19
import Piece20
import Piece21
import Piece22
import Piece23
import Piece24
import Piece25
import Piece26
import Piece27
import Piece28
import Piece29
import Piece30
import Piece31
import Piece32
import Piece33
import Piece34
import Piece35

namespace Small

theorem finite_triple {p : Vec Params} {l : Vec ℝ} (h : Legal4 p) (e : lengths p l)
    {k u : ℝ} (h₀ : Compatible false k u) (h₁ : distTest p.x p.y l.x l.y k u ≤ 0)
    (v : valid4 p l) (ho : |p.y.d| ≤ p.x.d) : False := by
  have P := pass h e h₀ h₁ v ho
  have h0 : OK input0 ∧ Has input0 p := by
    refine ⟨?_,rootBox,List.mem_cons_self ..,enters h ho⟩
    simp [OK,input0,Ready,GoodBox,U]
  have h1 := P.keep h0 piece0
  have h2 := P.keep h1 piece1
  have h3 := P.keep h2 piece2
  have h4 := P.keep h3 piece3
  have h5 := P.keep h4 piece4
  have h6 := P.keep h5 piece5
  have h7 := P.keep h6 piece6
  have h8 := P.keep h7 piece7
  have h9 := P.keep h8 piece8
  have h10 := P.keep h9 piece9
  have h11 := P.keep h10 piece10
  have h12 := P.keep h11 piece11
  have h13 := P.keep h12 piece12
  have h14 := P.keep h13 piece13
  have h15 := P.keep h14 piece14
  have h16 := P.keep h15 piece15
  have h17 := P.keep h16 piece16
  have h18 := P.keep h17 piece17
  have h19 := P.keep h18 piece18
  have h20 := P.keep h19 piece19
  have h21 := P.keep h20 piece20
  have h22 := P.keep h21 piece21
  have h23 := P.keep h22 piece22
  have h24 := P.keep h23 piece23
  have h25 := P.keep h24 piece24
  have h26 := P.keep h25 piece25
  have h27 := P.keep h26 piece26
  have h28 := P.keep h27 piece27
  have h29 := P.keep h28 piece28
  have h30 := P.keep h29 piece29
  have h31 := P.keep h30 piece30
  have h32 := P.keep h31 piece31
  have h33 := P.keep h32 piece32
  have h34 := P.keep h33 piece33
  have h35 := P.keep h34 piece34
  have h36 := P.keep h35 piece35
  obtain ⟨w,hw,_⟩ := h36.2
  contradiction

end Small

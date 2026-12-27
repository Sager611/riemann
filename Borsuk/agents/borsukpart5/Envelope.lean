import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Algebraic core of PROOF.md, including the final univariate certificate. -/
namespace ContactCells

theorem payment {a g τ L R d e h j : ℝ} (ha : 0 ≤ a) (hg : 0 ≤ g)
    (hl : 0 < L) (hr : 0 < R)
    (hs : h*L ≤ τ*L^2+a*(d*L-g*d^2/2))
    (ht : j*R ≤ τ*R^2+a*(e*R-g*e^2/2)) :
    h*R + j*L ≤ 2*τ*L*R+a*(d*R+e*L-g*d*e) := by
  apply le_of_mul_le_mul_right _ (mul_pos hl hr)
  linarith only [mul_le_mul_of_nonneg_right hs (sq_nonneg R),
    mul_le_mul_of_nonneg_right ht (sq_nonneg L),
    mul_nonneg (mul_nonneg ha hg) (sq_nonneg (d*R-e*L))]

theorem cancellation (P Q b c d e g k : ℝ) :
    let L := b+g*P
    let R := c+g*Q
    let a := 1-k*g
    P*R+Q*L-k*L*R-g*P*Q-a*(d*R+e*L-g*d*e) =
      -k*b*c+a*((P-d)*c+(Q-e)*b+g*(P-d)*(Q-e)) := by
  dsimp
  ring

theorem gap {q : ℝ} (hl : 0.99995 ≤ q) (hr : q ≤ 1.7) :
    let g : ℝ := 0.187
    let k : ℝ := 5.001
    let z := (1+g-q/2)/2
    let t : ℝ := 1.9999
    0 < 2*z^2*(t-(2*k*g-1)*q-2*k*z^2)+(1-k*g)*g*(t-q)^2 := by
  dsimp
  let x := q-0.99995
  let y := 1.7-q
  have hx : 0 ≤ x := sub_nonneg.mpr hl
  have hy : 0 ≤ y := sub_nonneg.mpr hr
  have hp : 0 < x+y := by dsimp [x,y]; linarith
  have hw : 0 < (1.7-0.99995 : ℝ) := by linarith
  apply pos_of_mul_pos_right _ (show (0:ℝ) ≤ (1.7-0.99995)^4 by positivity)
  calc
    0 < 0.0001*(x+y)^4 +
      (0.00015946728005070805849609375-0.0001)*y^4 +
      (0.135878829263569140578125-0.0004)*x*y^3 +
      (0.1945368512969336840625-0.0006)*x^2*y^2 +
      (0.092091810890701255-0.0004)*x^3*y +
      (0.01450739649355006-0.0001)*x^4 := by
        norm_num
        positivity
    _ = _ := by dsimp [x,y]; ring

#print axioms payment
#print axioms cancellation
#print axioms gap
end ContactCells

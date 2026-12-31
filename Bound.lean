import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace Shuffle

/- A block of equal rows of the binary staircase, encoded by its size
   and its row length minus the mean row length. -/
structure Block where
  m : ℚ
  d : ℚ
  valid : 0 ≤ m

def mass : List Block → ℚ
  | [] => 0
  | r :: rs => r.m + mass rs

def cubes : List Block → ℚ
  | [] => 0
  | r :: rs => r.m^3 + cubes rs

def stair (x : ℚ) : List Block → ℚ
  | [] => 0
  | r :: rs => r.m * ((x+r.m)*r.d - r.d^2) + stair (x+2*r.m) rs

theorem telescope (rs : List Block) (x : ℚ) :
    24*stair x rs + 2*cubes rs ≤ (x+2*mass rs)^3 - x^3 := by
  induction rs generalizing x with
  | nil => simp [stair,cubes,mass]
  | cons r rs ih =>
    simp only [stair,cubes,mass]
    linarith only [ih (x+2*r.m), mul_nonneg r.valid (sq_nonneg (x+r.m-2*r.d))]

theorem rankCap (rs : List Block) :
    12*stair (-(mass rs)) rs ≤ mass rs ^ 3 - cubes rs := by
  linarith only [telescope rs (-(mass rs))]

/- Numerator of the interaction covariance over (n)_4. Lower-case
   parameters are symmetric contractions, upper-case ones skew. -/
def overlaps (n d D r R t : ℚ) :=
  (n-2)*(n-3)*(d+D) - (n-3)*(r+R-2*(d+D)) + 2*(t-r+d)

theorem split (n d D r R t : ℚ) :
    overlaps n d D r R t =
    (n-1)*(n-2)*d - (n-1)*r + 2*t + n*(n-3)*D - (n-3)*R := by
  unfold overlaps
  ring

theorem overlapCap {n d D r R t : ℚ} (hn : 4 ≤ n)
    (hD : 0 ≤ D) (hR : 0 ≤ R) (ht : 2*t ≤ (n-1)*r) :
    overlaps n d D r R t ≤ (n-1)*(n-2)*(d+D) := by
  rw [split]
  linarith only [hD,ht,mul_nonneg (show 0 ≤ n-3 by linarith) hR]

/- Off-diagonal projection of a fully centered table. The mean of
   the diagonal is m. z is the squared length of the centered diagonal.
   u is the mean off the diagonal. a is the norm squared of the removed
   centered linear part times n-2. -/
theorem diagonalLoss {n m z u a full rem : ℚ} (hn : 4 ≤ n)
    (ha : a = 2*z)
    (h : (n-2)*(full-rem-z-n*m^2-n*(n-1)*u^2) = a) :
    n*z ≤ (n-2)*(full-rem) := by
  have h1 : 0 ≤ n-2 := by linarith
  have h2 : 0 ≤ n := by linarith
  have h3 : 0 ≤ n-1 := by linarith
  linarith only [h,ha,mul_nonneg h1 (mul_nonneg h2 (sq_nonneg m)),
    mul_nonneg h1 (mul_nonneg (mul_nonneg h2 h3) (sq_nonneg u))]

/- v is the interaction variance before division by (pq)^2. w is the
   variance of the additive correction incurred by using the proxy.
   b stands for pq, c for the sum of cubes of type sizes. -/
theorem shuffleError {n d D r R t v w full z b c : ℚ}
    (hn : 4 ≤ n) (hD : 0 ≤ D) (hR : 0 ≤ R) (ht : 2*t ≤ (n-1)*r)
    (hv : n*(n-1)*(n-2)*(n-3)*v = overlaps n d D r R t)
    (hw : 0 ≤ w) (hc : (n-1)*(n-2)^2*w ≤ n*z)
    (hl : n*z ≤ (n-2)*(full-(d+D)))
    (hs : 12*n*full ≤ b*(n^3-c)) :
    12*n^2*(n-3)*(v+w) ≤ b*(n^3-c) := by
  have h2 : 0 < n-2 := by linarith
  have h1 : 0 < n-1 := by linarith
  have huv : n*(n-3)*v ≤ d+D := by
    apply le_of_mul_le_mul_left _ (mul_pos h1 h2)
    linarith only [hv, overlapCap (d := d) hn hD hR ht]
  have huw : n*(n-3)*w ≤ full-(d+D) := by
    apply le_of_mul_le_mul_left _ h2
    linarith only [hc,hl,mul_nonneg h2.le hw]
  have h : n*(n-3)*(v+w) ≤ full := by linarith only [huv,huw]
  linarith only [hs,mul_le_mul_of_nonneg_left h (show 0 ≤ n by linarith)]

end Shuffle
#print axioms Shuffle.rankCap
#print axioms Shuffle.overlapCap
#print axioms Shuffle.diagonalLoss
#print axioms Shuffle.shuffleError

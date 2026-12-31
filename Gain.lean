import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace Shuffle

-- The two variances of tie-count gaps after common scaling.
def separate (h : ℚ) : ℚ :=
  let k := 2*h-1
  k*((k*(2*h^2-1)-(h+1))*(k-2)+(h-2)*(h-1)^2*h^2+(h-2)^2*h*(h^2-1))
    -(h-1)*(h^4+(h^2-1)^2)*(k-2)

def shared (h : ℚ) : ℚ :=
  (2*h-3)*(h*(2*h-1)^2-(h-1))

theorem expand (h : ℚ) :
    separate h = 8*h^5-18*h^4+2*h^3+12*h^2-3 ∧
    shared h = (2*h-3)*(4*h^3-4*h^2+1) ∧
    (4*h+1)*shared h - 4*separate h = 20*h^3-28*h^2-10*h+9 := by
  unfold separate shared
  constructor
  · ring
  constructor <;> ring

theorem gain {h : ℚ} (hh : 4 ≤ h) :
    0 < shared h ∧ h*shared h < separate h ∧
    4*separate h < (4*h+1)*shared h := by
  have x : 0 ≤ h-4 := by linarith
  have y := sq_nonneg (h-4)
  have z := mul_nonneg x y
  have w := mul_nonneg y y
  rw [(expand h).1,(expand h).2.1]
  constructor
  · linarith only [x,y,z,w]
  constructor <;> linarith only [x,y,z,w]

end Shuffle
#print axioms Shuffle.expand
#print axioms Shuffle.gain

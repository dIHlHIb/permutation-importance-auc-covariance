/- Balanced two-type score construction. Each of the six type orders
   has four realizations among the 24 identity permutations. -/
namespace Shuffle
structure Order4 where
  a : Nat
  b : Nat
  c : Nat
  d : Nat

def orders : List Order4 :=
  [⟨0,0,1,1⟩, ⟨0,1,0,1⟩, ⟨0,1,1,0⟩,
   ⟨1,0,0,1⟩, ⟨1,0,1,0⟩, ⟨1,1,0,0⟩]

def win (x y : Nat) : Nat := if x > y then 1 else 0

-- Positive scores 0 or 2. Negative scores 1 or 3.
def wins (s : Order4) : Nat :=
  let p := 2*s.a
  let q := 2*(1-s.b)
  let r := 2*s.c+1
  let t := 2*(1-s.d)+1
  win p r + win p t + win q r + win q t

-- Twice the sum of the four independent-donor row contributions.
-- Each contribution already sums over both opposite receivers.
def linear2 (s : Order4) : Nat :=
  2*(s.a+(1-s.b)+(1-s.c)+s.d)

def sum (f : Order4 → Int) : Int := (orders.map f).sum
def a (s : Order4) : Int := (wins s : Int)
def b (s : Order4) : Int := (linear2 s : Int)
def err (s : Order4) : Int := 2*a s - b s
def fitErr (s : Order4) : Int := 6*err s - sum err

-- Every assignment indicator has zero correlation with the error.
-- Check the event that the assigned type is 1 for each receiver.
theorem orthogonal :
    sum fitErr = 0 ∧
    sum (fun s => fitErr s * s.a) = 0 ∧ sum (fun s => fitErr s * s.b) = 0 ∧
    sum (fun s => fitErr s * s.c) = 0 ∧ sum (fun s => fitErr s * s.d) = 0 := by
  decide

def varianceNumerator (f : Order4 → Int) :=
  6*sum (fun s => f s ^ 2) - sum f ^ 2

-- AUC = a/4, unshifted proxy = b/8. The factor 36 comes from six orders.
theorem tightFour :
    8*varianceNumerator a = 36*4^2 ∧
    12*varianceNumerator b = 36*8^2 ∧
    24*varianceNumerator err = 36*8^2 := by
  decide
end Shuffle
#print axioms Shuffle.orthogonal
#print axioms Shuffle.tightFour

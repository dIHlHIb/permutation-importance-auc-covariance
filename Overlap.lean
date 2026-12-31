import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/- Exact overlap calculation for centered donor kernels. The input matrices
   have zero diagonal, so double sums can include equal indices. -/
open Finset
namespace Shuffle
variable {ι : Type} [Fintype ι] [DecidableEq ι]

structure Centered (f : ι → ι → ℚ) : Prop where
  diag : ∀ a, f a a = 0
  row : ∀ a, ∑ b, f a b = 0
  col : ∀ b, ∑ a, f a b = 0

def avoid (a b : ι) : Finset ι := (univ.erase a).erase b

lemma omitTwo (u : ι → ℚ) (a b : ι) (h : a ≠ b) :
    ∑ c ∈ avoid a b, u c = (∑ c, u c) - u a - u b := by
  have ha := sum_erase_add (univ : Finset ι) u (mem_univ a)
  have hb := sum_erase_add (univ.erase a) u (show b ∈ univ.erase a by simp [Ne.symm h])
  unfold avoid
  linarith

variable {g : ι → ι → ℚ}

theorem third (hg : Centered g) (a b : ι) (h : a ≠ b) :
    ∑ c ∈ avoid a b, g a c = -g a b := by
  rw [omitTwo _ _ _ h, hg.row, hg.diag]
  ring

theorem fourth (hg : Centered g) (a b : ι) (h : a ≠ b) :
    ∑ c ∈ avoid a b, ∑ d ∈ avoid a b, g c d = g a b + g b a := by
  simp_rw [omitTwo (g _) a b h, hg.row, zero_sub, sub_eq_add_neg]
  rw [sum_add_distrib, sum_neg_distrib, sum_neg_distrib,
      omitTwo _ _ _ h, omitTwo _ _ _ h, hg.col, hg.col, hg.diag, hg.diag]
  ring

def prodSum (f g : ι → ι → ℚ) : ℚ := ∑ a, ∑ b, f a b * g a b

lemma against {f : ι → ι → ℚ} (hf : Centered f)
    (v w : ι → ι → ℚ) (eq : ∀ a b, a ≠ b → v a b = w a b) :
    prodSum f v = prodSum f w := by
  apply sum_congr rfl
  intro a _
  apply sum_congr rfl
  intro b _
  by_cases h : a = b
  · subst b
    simp [hf.diag]
  · rw [eq a b h]

theorem tripleSum {f : ι → ι → ℚ} (hf : Centered f) (hg : Centered g) :
    prodSum f (fun a b => ∑ c ∈ avoid a b, g a c) = -prodSum f g := by
  rw [against hf _ (fun a b => -g a b) (third hg)]
  simp [prodSum, sum_neg_distrib]

theorem quadrupleSum {f : ι → ι → ℚ} (hf : Centered f) (hg : Centered g) :
    prodSum f (fun a b => ∑ c ∈ avoid a b, ∑ d ∈ avoid a b, g c d) =
      prodSum f g + prodSum f (fun a b => g b a) := by
  rw [against hf _ (fun a b => g a b + g b a) (fourth hg)]
  simp [prodSum, mul_add, sum_add_distrib]

def rows (k : ι → ι → ℚ) (a : ι) := ∑ b, k a b
def cols (k : ι → ι → ℚ) (b : ι) := ∑ a, k a b
def total (k : ι → ι → ℚ) := ∑ a, rows k a

theorem margins {k g l : ι → ι → ℚ} (hk : ∀ a, k a a = 0)
    (t : ℚ) (u v : ι → ℚ) (w : ℚ)
    (h : ∀ a b, a ≠ b → t*g a b = t*l a b - u a - v b + w) :
    t*prodSum k g = t*prodSum k l - (∑ a, rows k a*u a) -
      (∑ b, cols k b*v b) + total k*w := by
  have aux (a b : ι) :
      t*(k a b*g a b) = t*(k a b*l a b) - k a b*u a - k a b*v b + k a b*w := by
    by_cases he : a = b
    · subst b
      simp [hk]
    · rw [mul_left_comm, h a b he]
      ring
  have vc : (∑ a, ∑ b, k a b*v b) = ∑ b, cols k b*v b := by
    rw [sum_comm]
    simp only [cols, sum_mul]
  unfold prodSum
  simp only [mul_sum, aux, sum_add_distrib, sum_sub_distrib]
  rw [vc]
  simp only [total, rows, sum_mul]

def adj (n r c : ℚ) := (n-1)*((n-1)*r+c)

/- Equation (3) with the denominator cleared. k,l are raw kernels
   and f,g their interactions. No assumption on how the tables were made. -/
theorem gram {k f l : ι → ι → ℚ} (hg : Centered g)
    (hk : ∀ a, k a a = 0) (n : ℚ) (u v : ι → ℚ)
    (hf : ∀ a b, a ≠ b → f a b = k a b - u a - v b)
    (hl : ∀ a b, a ≠ b →
      n*(n-1)*(n-2)*g a b = n*(n-1)*(n-2)*l a b -
        adj n (rows l a) (cols l a) - adj n (cols l b) (rows l b) + n*total l) :
    n*(n-1)*(n-2)*prodSum f g = n*(n-1)*(n-2)*prodSum k l -
      (∑ a, rows k a*adj n (rows l a) (cols l a)) -
      (∑ b, cols k b*adj n (cols l b) (rows l b)) + total k*(n*total l) := by
  have swap (a b : ι → ι → ℚ) : prodSum a b = prodSum b a := by
    simp only [prodSum,mul_comm]
  have hfg : prodSum g f = prodSum g k := by
    have e := margins (g := f) (l := k) hg.diag 1 u v 0
      (by intro a b h; simp [hf a b h])
    simpa [rows, cols, hg.row, hg.col] using e
  rw [swap f g, hfg, swap g k]
  exact margins hk _ _ _ _ hl

end Shuffle
#print axioms Shuffle.tripleSum
#print axioms Shuffle.quadrupleSum
#print axioms Shuffle.gram

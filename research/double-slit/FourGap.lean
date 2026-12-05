import Lean

/-!
Algebra used by the four-gap test, for arbitrary finite lists of (weight, node)
over a commutative ring. The paper separately proves the Gaussian filtering,
positive-measure result, support restrictions, and statistical statements.
Lean 4.36.0, core only.
-/
namespace FourGap
open Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

variable {R : Type} [CommRing R]

def weighted (terms : List (R × R)) (f : R → R) : R :=
  match terms with
  | [] => 0
  | (w, q) :: xs => w * f q + weighted xs f

theorem centered (xs : List (R × R)) (r : R) :
    weighted xs (fun q => (q-r)*(q-r)) =
      weighted xs (fun q => q*q) - 2*r*weighted xs id + r*r*weighted xs (fun _ => 1) := by
  induction xs with
  | nil => simp [weighted]; grind
  | cons term xs ih =>
    obtain ⟨w, q⟩ := term
    simp only [weighted, id_eq]
    rw [ih]
    grind

theorem determinant_variance (xs : List (R × R)) (r : R)
    (h : weighted xs (fun _ => 1) * r = weighted xs id) :
    weighted xs (fun _ => 1) * weighted xs (fun q => q*q) - weighted xs id * weighted xs id =
      weighted xs (fun _ => 1) * weighted xs (fun q => (q-r)*(q-r)) := by
  rw [centered, ← h]
  grind

theorem two_rates (a b x y : R) :
    (a+b)*(a*x*x+b*y*y) - (a*x+b*y)*(a*x+b*y) = a*b*(x-y)*(x-y) := by
  grind

theorem two_node_construction (a b p r v : R)
    (hp : p*(b-a) = b-r) (hv : v = (r-a)*(b-r)) :
    p*a + (1-p)*b = r ∧ p*a*a+(1-p)*b*b = r*r+v := by
  constructor
  · grind
  · have hmul := congrArg (fun x => x*(a+b)) hp
    grind

#print axioms centered
#print axioms determinant_variance
#print axioms two_rates
#print axioms two_node_construction
end FourGap

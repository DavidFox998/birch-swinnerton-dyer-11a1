/-
  SCRATCH — 2-descent Selmer certificate for E = 11a1, finite F2 core.
  NOT part of the tree. Companion data:
  jump-11a1/descent11/certificate-data-11a1.json,
  jump-11a1/CERTIFICATE-11A1-2026-11-30.md.

  SCOPE — what this file machine-checks, and what it does not.
  Coordinates: F2^5 masks, bit i = exponent of basis element i of
  L*(S,2), basis [-1, eps, pi2, pi11a, pi11b] for the descent algebra
  L = Q[t]/(t^3 - 4t^2 - 160t - 1264) — the discriminant -44 cubic,
  the SAME field as the 143a1 descent algebra (polredabs of both
  polynomials is x^3 - x^2 + x + 1); class number 1, certified by
  PARI bnfcertify; S = {2, 11, oo}.
  This file verifies, by `decide`, the finite linear algebra of the
  certificate: the norm-kernel of the computed norm map is the stated
  4-element set {0, 2, 24, 26}, and the kernel of the full 10-row
  condition matrix (3 norm rows + 4 local rows at v=2 + 3 local rows
  at v=11) is exactly {0}: dim Sel^(2)(E/Q) = 0.
  It also checks the rational arithmetic of the torsion point (5,5)
  and of the local witnesses G(0) = -79 (a square in Q_11, since
  -79 = 3^2 in ZMod 11) and G(2) = -143 = 1 in ZMod 8 (a square
  in Q_2).
  NOT proved here (cited framework, as elsewhere on the sheet):
  the Schaefer/Simon identification of Sel^(2) with these algebra
  conditions, and Tate local duality / the local dimension formula
  behind the sampled local images' dimensions. The local image
  lines themselves are computed data, recorded in the certificate
  document with their point witnesses.
-/
import Mathlib.Tactic

set_option maxRecDepth 16384

namespace ScratchDescent11

/-- F2 dot product of two 5-bit masks, by structural recursion on bits
    (kernel-reducible; Nat.popCount is not). -/
def dotpBits : Nat → Nat → Nat → Nat
  | 0, _, _ => 0
  | (f + 1), r, c => ((r % 2) * (c % 2) + dotpBits f (r / 2) (c / 2)) % 2

def dotp (r c : Nat) : Nat := dotpBits 5 r c

/-- Norm map rows (square-class of the norm, over (-1, 2, 11)). -/
def normRows : List Nat := [1, 4, 24]

/-- All 10 condition rows: 3 norm rows + 7 local-condition rows
    (4 at v=2, 3 at v=11, pulled back to global coords). -/
def condRows : List Nat := [1, 4, 24, 4, 2, 27, 24, 8, 16, 5]

/-- The norm-kernel is exactly the 4 listed masks. -/
theorem kerN_masks :
    ∀ c ∈ List.range 32, (∀ r ∈ normRows, dotp r c = 0)
      ↔ c ∈ [0, 2, 24, 26] := by decide

/-- The full Selmer condition kernel is exactly {0}:
    dim Sel^(2)(E/Q) = 0. -/
theorem sel_masks :
    ∀ c ∈ List.range 32, (∀ r ∈ condRows, dotp r c = 0)
      ↔ c = 0 := by decide

/-- (5,5) lies on E: y^2 + y = x^3 - x^2 - 10x - 20 over Q.
    It generates E(Q)_tors = Z/5; its delta class is 0, as the
    certificate's validation battery confirms for all of its
    multiples (x = 5 and x = 16). -/
theorem pt55_on_curve : (5 : ℚ)^2 + 5 = (5 : ℚ)^3 - (5 : ℚ)^2 - 10 * 5 - 20 := by norm_num

/-- Local witness arithmetic at v=11: G(0) = -79, a square in Q_11
    since -79 = 3^2 in ZMod 11. -/
theorem G_zero : 4 * 0^3 - 4 * 0^2 - 40 * 0 - 79 = (-79 : ℤ) := by norm_num
theorem legendre_m79_11 : ∃ a : ZMod 11, a^2 = -79 := ⟨3, by decide⟩

/-- Local witness arithmetic at v=2: G(2) = -143, and -143 = 1 in
    ZMod 8, a square in Q_2. -/
theorem G_two : 4 * 2^3 - 4 * 2^2 - 40 * 2 - 79 = (-143 : ℤ) := by norm_num
theorem square_m143_2 : ∃ a : ZMod 8, a^2 = -143 := ⟨1, by decide⟩

end ScratchDescent11

#print axioms ScratchDescent11.kerN_masks
#print axioms ScratchDescent11.sel_masks
#print axioms ScratchDescent11.pt55_on_curve

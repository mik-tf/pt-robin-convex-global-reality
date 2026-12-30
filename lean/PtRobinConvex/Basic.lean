/-!
Zero-Mathlib ordered-field prelude for `PtRobinConvex`, using only built-in
`Lean.Grind` ordered-field typeclasses.
-/
namespace PtRobinConvex
open Lean.Grind

section
variable {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]

theorem mul_nonneg {a b : R} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b :=
  Lean.Grind.OrderedRing.mul_nonneg ha hb

theorem mul_pos {a b : R} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have h0 : 0 ≤ a * b := mul_nonneg (by grind) (by grind)
  by_cases hz : a * b = 0
  · have : a = 0 ∨ b = 0 := by grind
    grind
  · grind

theorem sq_nonneg (a : R) : 0 ≤ a * a := by
  by_cases ha : 0 ≤ a
  · exact mul_nonneg ha ha
  · have hneg : 0 ≤ -a := by grind
    have hmul : 0 ≤ (-a) * (-a) := mul_nonneg hneg hneg
    grind

theorem sq_pos_of_ne_zero {a : R} (ha : a ≠ 0) : 0 < a * a := by
  have h0 : 0 ≤ a * a := sq_nonneg a
  by_cases hz : a * a = 0
  · have : a = 0 := by grind
    grind
  · grind

theorem pos_of_mul_pos_of_nonneg_left {a b : R} (h : 0 < a * b) (ha : 0 ≤ a) : 0 < b := by
  by_cases hb : b ≤ 0
  · have hnb : 0 ≤ -b := by grind
    have hm : 0 ≤ a * (-b) := mul_nonneg ha hnb
    grind
  · grind

theorem pos_of_mul_pos_of_nonneg_right {a b : R} (h : 0 < a * b) (hb : 0 ≤ b) : 0 < a := by
  by_cases ha : a ≤ 0
  · have hna : 0 ≤ -a := by grind
    have hm : 0 ≤ (-a) * b := mul_nonneg hna hb
    grind
  · grind

theorem neg_of_mul_neg_of_pos_left {a b : R} (ha : 0 < a) (hab : a * b < 0) : b < 0 := by
  by_cases hb : 0 ≤ b
  · have hm : 0 ≤ a * b := mul_nonneg (by grind) hb
    grind
  · grind

theorem inv_pos {a : R} (ha : 0 < a) : 0 < a⁻¹ := by
  have h1 : a * a⁻¹ = 1 := Field.mul_inv_cancel (by grind)
  by_cases hi : a⁻¹ ≤ 0
  · have hneg : 0 ≤ -a⁻¹ := by grind
    have hm : 0 ≤ a * (-a⁻¹) := mul_nonneg (by grind) hneg
    grind
  · grind

theorem div_pos {a b : R} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hi : 0 < b⁻¹ := inv_pos hb
  have hm : 0 < a * b⁻¹ := mul_pos ha hi
  have hd : a / b = a * b⁻¹ := by grind
  grind

theorem one_pos : (0 : R) < 1 := by
  by_cases h : (1 : R) ≤ 0
  · have h01 : (0 : R) ≤ -1 := by grind
    have hsq : (0 : R) ≤ (-1 : R) * (-1 : R) := mul_nonneg h01 h01
    have hone : (-1 : R) * (-1 : R) = 1 := by grind
    have : (1 : R) = 0 := by grind
    have : (0 : R) < 1 := by grind
    exact this
  · grind

theorem two_pos : (0 : R) < 2 := by
  have h1 : (0 : R) < 1 := one_pos
  grind

theorem four_pos : (0 : R) < 4 := by
  have h2 : (0 : R) < 2 := two_pos
  grind

end
end PtRobinConvex

import PtRobinConvex.Basic

/-!
Dirichlet-point sign determination over `R` and reflected full-interval
PT-Robin transfer determinant identity over any commutative ring `C` with `i^2 = -1`.
-/
namespace PtRobinConvex
open Lean.Grind

theorem dirichlet_sign
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    (u du v dv q : R)
    (hW : v * du - u * dv = 1)
    (hE : 0 < du * dv + q * u * v)
    (hq : 0 < q) :
    (u = 0 → 0 < 2 * v * dv) ∧ (du = 0 → 2 * v * dv < 0) := by
  constructor
  · intro hu
    have hvdu : v * du = 1 := by grind
    have hdv_du : 0 < du * dv := by grind
    have hv_ne : v ≠ 0 := by
      intro hv0
      have : v * du = 0 := by grind
      have h01 : (0 : R) < 1 := one_pos
      grind
    have hv2 : 0 < v * v := sq_pos_of_ne_zero hv_ne
    have hprod : 0 < (v * v) * (du * dv) := mul_pos hv2 hdv_du
    have hid : (v * v) * (du * dv) = (v * du) * (v * dv) := by grind
    have hvdv : 0 < v * dv := by grind
    have h2 : (0 : R) < 2 := two_pos
    have h2vdv : 0 < 2 * (v * dv) := mul_pos h2 hvdv
    grind
  · intro hdu
    have hudv : u * dv = -1 := by grind
    have hquv : 0 < q * u * v := by grind
    have hdv_ne : dv ≠ 0 := by
      intro hdv0
      have : u * dv = 0 := by grind
      have h01 : (0 : R) < 1 := one_pos
      grind
    have hdv2 : 0 < dv * dv := sq_pos_of_ne_zero hdv_ne
    have hprod : 0 < (dv * dv) * (q * u * v) := mul_pos hdv2 hquv
    have hid : (dv * dv) * (q * u * v) = q * (-(v * dv)) := by
      have : (dv * dv) * (q * u * v) = q * ((u * dv) * (v * dv)) := by grind
      grind
    have hneg : 0 < q * (-(v * dv)) := by grind
    have hneg2 : -(v * dv) > 0 := by
      by_cases hle : -(v * dv) ≤ 0
      · have : 0 ≤ q * (v * dv) := mul_nonneg (by grind) (by grind)
        grind
      · grind
    have h2 : (0 : R) < 2 := two_pos
    have : 0 < 2 * (-(v * dv)) := mul_pos h2 hneg2
    grind

theorem pt_transfer
    {C : Type} [CommRing C]
    (u du v dv gamma i : C)
    (hi : i * i = -1)
    (hW : v * du - u * dv = 1) :
    ((v * du + u * dv) * (v * du + u * dv) - (2 * u * du) * (2 * v * dv) = 1) ∧
    ((2 * v * dv * 1 + (v * du + u * dv) * (i * gamma)) -
      (i * gamma) * ((v * du + u * dv) * 1 + (2 * u * du) * (i * gamma)) =
      2 * v * dv + gamma * gamma * (2 * u * du)) := by
  constructor
  · have hid : (v * du + u * dv) * (v * du + u * dv) - (2 * u * du) * (2 * v * dv) =
        (v * du - u * dv) * (v * du - u * dv) := by grind
    grind
  · have hid : (2 * v * dv * 1 + (v * du + u * dv) * (i * gamma)) -
        (i * gamma) * ((v * du + u * dv) * 1 + (2 * u * du) * (i * gamma)) =
        2 * v * dv - (i * i) * (gamma * gamma * (2 * u * du)) := by grind
    grind

end PtRobinConvex

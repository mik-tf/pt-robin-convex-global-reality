import PtRobinConvex.Basic

/-!
Reflected product lobe comparison (`z = u v`, `p(s) = z(a-s)`, `m(s) = -z(a+s)`)
for the 1D PT-symmetric Robin Schrodinger box with even convex potential.
-/
namespace PtRobinConvex
open Lean.Grind

theorem reflected_wronskian_pos
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    (L : R) (_hL : 0 < L)
    (p m dp dm ddp ddm qL qR eL eR dW : R → R)
    (hp0 : p 0 = 0) (hm0 : m 0 = 0)
    (hp_pos : ∀ s, 0 < s → s < L → 0 < p s)
    (hm_pos : ∀ s, 0 < s → s < L → 0 < m s)
    (hp_ode : ∀ s, 0 < s → s < L → ddp s = 2 * eL s - 4 * qL s * p s)
    (hm_ode : ∀ s, 0 < s → s < L → ddm s = -2 * eR s - 4 * qR s * m s)
    (heL : ∀ s, 0 < s → s < L → 0 < eL s)
    (heR : ∀ s, 0 < s → s < L → 0 < eR s)
    (hq : ∀ s, 0 < s → s < L → qL s ≤ qR s)
    (hdW : ∀ s, 0 < s → s < L → dW s = ddp s * m s - p s * ddm s)
    (hmvt : (∀ s, 0 < s → s < L → 0 < dW s) →
      ∀ s, 0 < s → s ≤ L → dp 0 * m 0 - p 0 * dm 0 < dp s * m s - p s * dm s) :
    ∀ s, 0 < s → s ≤ L → 0 < dp s * m s - p s * dm s := by
  have hW0 : dp 0 * m 0 - p 0 * dm 0 = 0 := by grind
  have hdW_pos : ∀ s, 0 < s → s < L → 0 < dW s := by
    intro s hs0 hsL
    have hp := hp_pos s hs0 hsL
    have hm := hm_pos s hs0 hsL
    have heLs := heL s hs0 hsL
    have heRs := heR s hs0 hsL
    have hqs := hq s hs0 hsL
    have h1 : 0 < 2 * eL s * m s := mul_pos (mul_pos two_pos heLs) hm
    have h2 : 0 < 2 * eR s * p s := mul_pos (mul_pos two_pos heRs) hp
    have hpm : 0 < p s * m s := mul_pos hp hm
    have h3 : 0 ≤ 4 * (qR s - qL s) * (p s * m s) :=
      mul_nonneg (mul_nonneg (by have := four_pos (R := R); grind) (by grind)) (by grind)
    have hode1 := hp_ode s hs0 hsL
    have hode2 := hm_ode s hs0 hsL
    have hdef := hdW s hs0 hsL
    have hid : dW s = 2 * eL s * m s + 2 * eR s * p s + 4 * (qR s - qL s) * (p s * m s) := by grind
    grind
  intro s hs0 hsL
  have hinc := hmvt hdW_pos s hs0 hsL
  grind

theorem reflected_lobe_dominates
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    (L : R) (hL : 0 < L)
    (p m dp dm : R → R)
    (hp_pos : ∀ s, 0 < s → s < L → 0 < p s)
    (hm_pos : ∀ s, 0 < s → s < L → 0 < m s)
    (hpL_nonneg : 0 ≤ p L) (hmL_nonneg : 0 ≤ m L)
    (hW : ∀ s, 0 < s → s ≤ L → 0 < dp s * m s - p s * dm s)
    (h_init_lim : ∀ ε, 0 < ε → ∀ s, 0 < s → s < L → ∃ a, 0 < a ∧ a < s ∧ 1 - ε < p a / m a)
    (h_quot_inc : ∀ a b, 0 < a → a < b → b < L →
      (∀ t, a ≤ t → t ≤ b → 0 < dp t * m t - p t * dm t) → p a / m a < p b / m b)
    (h_right_zero_deriv : p L = 0 → (∀ s, 0 < s → s < L → 0 < p s) → dp L ≤ 0) :
    (∀ s, 0 < s → s < L → m s < p s) ∧ 0 < p L := by
  have hge1 : ∀ b, 0 < b → b < L → 1 ≤ p b / m b := by
    intro b hb0 hbL
    by_cases hlt : p b / m b < 1
    · have heps : 0 < 1 - p b / m b := by grind
      rcases h_init_lim (1 - p b / m b) heps b hb0 hbL with ⟨a, ha0, hab, hpa⟩
      have hinc : p a / m a < p b / m b := h_quot_inc a b ha0 hab hbL (fun t hta htb =>
        hW t (by grind) (by grind))
      grind
    · grind
  constructor
  · intro s hs0 hsL
    have h2 : (0 : R) < 2 := two_pos
    have ha0 : 0 < s / 2 := div_pos hs0 h2
    have hmul : s / 2 * 2 = s := by
      have h2ne : (2 : R) ≠ 0 := by grind
      have hd : s / 2 = s * (2 : R)⁻¹ := by grind
      have hi : (2 : R)⁻¹ * 2 = 1 := by
        have := Field.mul_inv_cancel h2ne
        grind
      grind
    have has : s / 2 < s := by
      have : s / 2 + s / 2 = s := by grind
      grind
    have hage : 1 ≤ p (s / 2) / m (s / 2) := hge1 (s / 2) ha0 (by grind)
    have hinc : p (s / 2) / m (s / 2) < p s / m s := h_quot_inc (s / 2) s ha0 has hsL (fun t hta htb =>
      hW t (by grind) (by grind))
    have hgt1 : 1 < p s / m s := by grind
    have hms : 0 < m s := hm_pos s hs0 hsL
    have hms_ne : m s ≠ 0 := by grind
    have hmul_id : (p s / m s) * m s = p s := by
      have hd : p s / m s = p s * (m s)⁻¹ := by grind
      have hi : (m s)⁻¹ * m s = 1 := by
        have := Field.mul_inv_cancel hms_ne
        grind
      grind
    have hdiff : 0 < (p s / m s - 1) * m s := mul_pos (by grind) hms
    grind
  · by_cases hpz : p L = 0
    · have hdp_le : dp L ≤ 0 := h_right_zero_deriv hpz hp_pos
      have hWL : 0 < dp L * m L - p L * dm L := hW L hL (by grind)
      have hprod : 0 < dp L * m L := by grind
      have hdp_pos : 0 < dp L := pos_of_mul_pos_of_nonneg_right hprod hmL_nonneg
      grind
    · grind

theorem reflected_energy_no_first_zero
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    (L : R) (_hL : 0 < L)
    (eL eR deL deR p m rL rR : R → R)
    (he_init : eL 0 = eR 0)
    (heL_deriv : ∀ s, 0 < s → s < L → deL s = -(rL s) * p s)
    (heR_deriv : ∀ s, 0 < s → s < L → deR s = -(rR s) * m s)
    (hr_conc : ∀ s, 0 < s → s < L → 0 ≤ rR s ∧ rR s ≤ rL s)
    (hp_gt_m : ∀ s, 0 < s → s < L → m s < p s)
    (hm_pos : ∀ s, 0 < s → s < L → 0 < m s)
    (hmvt : (∀ s, 0 < s → s < L → 0 ≤ deR s - deL s) → eR 0 - eL 0 ≤ eR L - eL L)
    (heL_pos : 0 < eL L) :
    eL L ≤ eR L ∧ 0 < eR L := by
  have hdiff_nonneg : ∀ s, 0 < s → s < L → 0 ≤ deR s - deL s := by
    intro s hs0 hsL
    have hrc := hr_conc s hs0 hsL
    have hpm := hp_gt_m s hs0 hsL
    have hms := hm_pos s hs0 hsL
    have hp0 : 0 ≤ p s := by grind
    have h1 : 0 ≤ (rL s - rR s) * p s := mul_nonneg (by grind) hp0
    have h2 : 0 ≤ rR s * (p s - m s) := mul_nonneg hrc.1 (by grind)
    have hdeL := heL_deriv s hs0 hsL
    have hdeR := heR_deriv s hs0 hsL
    have hid : deR s - deL s = (rL s - rR s) * p s + rR s * (p s - m s) := by grind
    grind
  have hbound := hmvt hdiff_nonneg
  grind

end PtRobinConvex

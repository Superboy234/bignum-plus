import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Algebra and local calculus for the subcritical tower expansion

This file checks the coefficients of the density expansion, its reference
primitive, and the one-step density identity. Convergence of the density
product and the asymptotic remainder require additional arguments.
-/

namespace TowerAlgebra

private noncomputable def denominator₀ (t : ℝ) : ℝ := t + 1 / 2
private noncomputable def denominator₁ (t : ℝ) : ℝ := -(t ^ 2 / 2 + t / 2 + 1 / 6)
private noncomputable def denominator₂ (t : ℝ) : ℝ := t ^ 3 / 6 + t ^ 2 / 4 + t / 6 + 1 / 24
private noncomputable def numerator₁ (t : ℝ) : ℝ := -(t + 1) / 2
private noncomputable def numerator₂ (t : ℝ) : ℝ := t ^ 2 / 6 + t / 4 + 1 / 8

theorem density_coefficient_neg_one (t : ℝ) (ht : 0 ≤ t) :
    numerator₁ t / denominator₀ t - denominator₁ t / denominator₀ t ^ 2 =
      -(1 + 3 * t) / (3 * (1 + 2 * t) ^ 2) := by
  have ha : t + 1 / 2 ≠ 0 := by positivity
  have hb : 1 + 2 * t ≠ 0 := by positivity
  unfold numerator₁ denominator₀ denominator₁
  field_simp [ha, hb]
  ring

theorem density_coefficient_zero (t : ℝ) (ht : 0 ≤ t) :
    numerator₂ t / denominator₀ t -
      numerator₁ t * denominator₁ t / denominator₀ t ^ 2 +
      denominator₁ t ^ 2 / denominator₀ t ^ 3 -
      denominator₂ t / denominator₀ t ^ 2 =
      -(1 / 36) - t ^ 3 / (9 * (1 + 2 * t) ^ 3) := by
  have ha : t + 1 / 2 ≠ 0 := by positivity
  have hb : 1 + 2 * t ≠ 0 := by positivity
  unfold numerator₁ numerator₂ denominator₀ denominator₁ denominator₂
  field_simp [ha, hb]
  ring

noncomputable def gapMap (m v : ℝ) : ℝ := m * (1 - Real.exp (-v))
noncomputable def displacement (m v : ℝ) : ℝ := v - gapMap m v

theorem hasDerivAt_gapMap (m v : ℝ) :
    HasDerivAt (gapMap m) (m * Real.exp (-v)) v := by
  have h := ((hasDerivAt_id v).neg.exp.const_sub (1 : ℝ)).const_mul m
  simpa [gapMap] using h

theorem displacement_step (m v : ℝ) :
    displacement m (gapMap m v) =
      (m * Real.exp (-v)) * (Real.exp (displacement m v) - 1) := by
  have h : -gapMap m v = -v + displacement m v := by
    unfold displacement
    ring
  calc
    displacement m (gapMap m v) =
        gapMap m v - m * (1 - Real.exp (-gapMap m v)) := rfl
    _ = (m * Real.exp (-v)) * (Real.exp (displacement m v) - 1) := by
      rw [h, Real.exp_add]
      unfold gapMap
      ring

private theorem exp_neg_ge_cubic (x : ℝ) (hx : 0 ≤ x) :
    1 - x + x ^ 2 / 2 - x ^ 3 / 6 ≤ Real.exp (-x) := by
  have h₁ (y : ℝ) :
      HasDerivAt (fun z : ℝ => -Real.exp (-z) + 1 - z + z ^ 2 / 2)
        (Real.exp (-y) - 1 + y) y := by
    have hy : HasDerivAt (fun z : ℝ => z) 1 y := hasDerivAt_id y
    convert ((hy.neg.exp.neg.add_const 1).sub hy).add ((hy.pow 2).div_const 2) using 1
    simp only [Pi.neg_apply]
    ring
  have h₂ (y : ℝ) :
      HasDerivAt (fun z : ℝ => Real.exp (-z) - (1 - z + z ^ 2 / 2 - z ^ 3 / 6))
        (-Real.exp (-y) + 1 - y + y ^ 2 / 2) y := by
    have hy : HasDerivAt (fun z : ℝ => z) 1 y := hasDerivAt_id y
    have hpoly := ((hy.const_sub 1).add ((hy.pow 2).div_const 2)).sub ((hy.pow 3).div_const 6)
    convert hy.neg.exp.sub hpoly using 1
    simp only [Pi.neg_apply]
    ring
  have h₁pos : ∀ y : ℝ, 0 ≤ Real.exp (-y) - 1 + y := fun y => by
    linarith [Real.add_one_le_exp (-y)]
  have mono₁ := monotone_of_hasDerivAt_nonneg h₁ h₁pos
  have hdiff : Differentiable ℝ
      (fun z : ℝ => Real.exp (-z) - (1 - z + z ^ 2 / 2 - z ^ 3 / 6)) :=
    fun y => (h₂ y).differentiableAt
  have mono₂ : MonotoneOn
      (fun z : ℝ => Real.exp (-z) - (1 - z + z ^ 2 / 2 - z ^ 3 / 6)) (Set.Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0) hdiff.continuous.continuousOn
      hdiff.differentiableOn ?_
    intro y hy
    have hy₀ : 0 ≤ y := interior_subset hy
    rw [(h₂ y).deriv]
    simpa using mono₁ hy₀
  have h := mono₂ (show (0 : ℝ) ∈ Set.Ici 0 by simp) hx hx
  simpa [sub_nonneg] using h

private theorem gapMap_bounds (m v : ℝ) (hm : 0 < m) (hm₁ : m ≤ 1)
    (hv : 0 < v) (hv₁ : v ≤ 1) :
    0 < gapMap m v ∧ gapMap m v ≤ v - v ^ 2 / 3 := by
  have hexp_lt : Real.exp (-v) < 1 := by
    simpa using Real.exp_lt_exp.mpr (show -v < 0 by linarith)
  have hfactor : 0 < 1 - Real.exp (-v) := sub_pos.mpr hexp_lt
  refine ⟨mul_pos hm hfactor, ?_⟩
  calc
    gapMap m v ≤ 1 * (1 - Real.exp (-v)) :=
      mul_le_mul_of_nonneg_right hm₁ hfactor.le
    _ ≤ v - v ^ 2 / 3 := by
      have hcube : v ^ 3 ≤ v ^ 2 := by nlinarith [mul_nonneg (sq_nonneg v) (sub_nonneg.mpr hv₁)]
      linarith [exp_neg_ge_cubic v hv.le]

theorem gapMap_reciprocal_step (m v : ℝ) (hm : 0 < m) (hm₁ : m ≤ 1)
    (hv : 0 < v) (hv₁ : v ≤ 1) :
    1 / v + 1 / 3 ≤ 1 / gapMap m v := by
  obtain ⟨hpos, hupper⟩ := gapMap_bounds m v hm hm₁ hv hv₁
  calc
    1 / v + 1 / 3 ≤ 1 / (v - v ^ 2 / 3) := by
      apply (le_div_iff₀ (hpos.trans_le hupper)).2
      have h : (1 / v + 1 / 3) * (v - v ^ 2 / 3) = 1 - v ^ 2 / 9 := by
        field_simp [ne_of_gt hv]
        ring
      rw [h]
      nlinarith
    _ ≤ 1 / gapMap m v := one_div_le_one_div_of_le hpos hupper

noncomputable def gapOrbit (m v : ℝ) : ℕ → ℝ
  | 0 => v
  | n + 1 => gapMap m (gapOrbit m v n)

theorem gapOrbit_reciprocal (m v : ℝ) (hm : 0 < m) (hm₁ : m ≤ 1)
    (hv : 0 < v) (hv₁ : v ≤ 1) (n : ℕ) :
    0 < gapOrbit m v n ∧ gapOrbit m v n ≤ v ∧
      1 / v + (n : ℝ) / 3 ≤ 1 / gapOrbit m v n := by
  induction n with
  | zero => exact ⟨hv, le_rfl, by simp [gapOrbit]⟩
  | succ n ih =>
    obtain ⟨hn, hn₀, hn₁⟩ := ih
    obtain ⟨hpos, hupper⟩ := gapMap_bounds m (gapOrbit m v n) hm hm₁ hn (hn₀.trans hv₁)
    have hbound : gapMap m (gapOrbit m v n) ≤ gapOrbit m v n := hupper.trans (by nlinarith)
    refine ⟨hpos, hbound.trans hn₀, ?_⟩
    rw [gapOrbit, Nat.cast_succ]
    calc
      1 / v + ((n : ℝ) + 1) / 3 = (1 / v + (n : ℝ) / 3) + 1 / 3 := by ring
      _ ≤ 1 / gapOrbit m v n + 1 / 3 := by linarith only [hn₁]
      _ ≤ _ := gapMap_reciprocal_step m (gapOrbit m v n) hm hm₁ hn (hn₀.trans hv₁)

noncomputable def sinhRatio (d : ℝ) : ℝ :=
  if d = 0 then 1 else (d / 2) / Real.sinh (d / 2)

theorem sinhRatio_mul_exp_sub_one (d : ℝ) (hd : 0 < d) :
    sinhRatio d * (Real.exp d - 1) = d * Real.exp (d / 2) := by
  have hs : Real.sinh (d / 2) ≠ 0 :=
    ne_of_gt (Real.sinh_pos_iff.mpr (by positivity))
  have he : Real.exp d - 1 = 2 * Real.sinh (d / 2) * Real.exp (d / 2) := by
    have hsplit : Real.exp d = Real.exp (d / 2) * Real.exp (d / 2) := by
      rw [← Real.exp_add]
      congr 1
      ring
    have hcancel : Real.exp (d / 2) * Real.exp (-(d / 2)) = 1 := by
      rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
    rw [hsplit, Real.sinh_eq]
    calc
      Real.exp (d / 2) * Real.exp (d / 2) - 1 =
        Real.exp (d / 2) * Real.exp (d / 2) -
          Real.exp (d / 2) * Real.exp (-(d / 2)) := by rw [hcancel]
      _ = _ := by ring
  rw [sinhRatio, if_neg (ne_of_gt hd), he]
  field_simp [hs]

private theorem sinh_cosh_difference_nonneg (x : ℝ) (hx : 0 ≤ x) :
    0 ≤ x * Real.cosh x - Real.sinh x := by
  have h (y : ℝ) :
      HasDerivAt (fun z : ℝ => z * Real.cosh z - Real.sinh z) (y * Real.sinh y) y := by
    have hy : HasDerivAt (fun z : ℝ => z) 1 y := hasDerivAt_id y
    convert (hy.mul (Real.hasDerivAt_cosh y)).sub (Real.hasDerivAt_sinh y) using 1
    ring
  have hd : Differentiable ℝ (fun z : ℝ => z * Real.cosh z - Real.sinh z) :=
    fun y => (h y).differentiableAt
  have hmono := monotoneOn_of_deriv_nonneg (convex_Ici (0 : ℝ))
    hd.continuous.continuousOn hd.differentiableOn (fun y hy => by
      have hy₀ : 0 ≤ y := interior_subset hy
      rw [(h y).deriv]
      exact mul_nonneg hy₀ (Real.sinh_nonneg_iff.mpr hy₀))
  simpa using hmono (show (0 : ℝ) ∈ Set.Ici 0 by simp) hx hx

private theorem sinh_cosh_derivative_upper (x : ℝ) (hx : 0 ≤ x) :
    0 ≤ (3 + x ^ 2) * Real.sinh x - 3 * (x * Real.cosh x) := by
  have h (y : ℝ) :
      HasDerivAt (fun z : ℝ => (3 + z ^ 2) * Real.sinh z - 3 * (z * Real.cosh z))
        (y * (y * Real.cosh y - Real.sinh y)) y := by
    have hy : HasDerivAt (fun z : ℝ => z) 1 y := hasDerivAt_id y
    have hl := ((hy.pow 2).const_add 3).mul (Real.hasDerivAt_sinh y)
    have hr := (hy.mul (Real.hasDerivAt_cosh y)).const_mul 3
    convert hl.sub hr using 1
    simp only [Pi.pow_apply]
    ring
  have hd : Differentiable ℝ (fun z : ℝ => (3 + z ^ 2) * Real.sinh z - 3 * (z * Real.cosh z)) :=
    fun y => (h y).differentiableAt
  have hmono := monotoneOn_of_deriv_nonneg (convex_Ici (0 : ℝ))
    hd.continuous.continuousOn hd.differentiableOn (fun y hy => by
      have hy₀ : 0 ≤ y := interior_subset hy
      rw [(h y).deriv]
      exact mul_nonneg hy₀ (sinh_cosh_difference_nonneg y hy₀))
  simpa using hmono (show (0 : ℝ) ∈ Set.Ici 0 by simp) hx hx

private theorem sinhRatio_log_derivative_value_bounds (d : ℝ) (hd : 0 < d) :
    -(d / 12) ≤ 1 / d - Real.cosh (d / 2) / (2 * Real.sinh (d / 2)) ∧
      1 / d - Real.cosh (d / 2) / (2 * Real.sinh (d / 2)) ≤ 0 := by
  have hhalf : 0 ≤ d / 2 := by positivity
  have hs : 0 < Real.sinh (d / 2) := Real.sinh_pos_iff.mpr (by positivity)
  have hdsh : 0 < d * (2 * Real.sinh (d / 2)) := by positivity
  have hscaled :
      (1 / d - Real.cosh (d / 2) / (2 * Real.sinh (d / 2))) *
        (d * (2 * Real.sinh (d / 2))) =
          2 * Real.sinh (d / 2) - d * Real.cosh (d / 2) := by
    field_simp [ne_of_gt hd, ne_of_gt hs]
  constructor
  · apply (mul_le_mul_iff_of_pos_right hdsh).mp
    rw [hscaled]
    nlinarith only [sinh_cosh_derivative_upper (d / 2) hhalf]
  · apply (mul_le_mul_iff_of_pos_right hdsh).mp
    rw [hscaled, zero_mul]
    linarith [sinh_cosh_difference_nonneg (d / 2) hhalf]

theorem hasDerivAt_log_sinhRatio (d : ℝ) (hd : 0 < d) :
    HasDerivAt (fun z => Real.log (sinhRatio z))
      (1 / d - Real.cosh (d / 2) / (2 * Real.sinh (d / 2))) d := by
  have hhalf : 0 < d / 2 := by positivity
  have hs := Real.sinh_pos_iff.mpr hhalf
  have hid : HasDerivAt (fun z : ℝ => z) 1 d := hasDerivAt_id d
  have hlinear := hid.div_const (2 : ℝ)
  have hlog₁ := hlinear.log (ne_of_gt hhalf)
  have hlog₂ := hlinear.sinh.log (ne_of_gt hs)
  have h := hlog₁.sub hlog₂
  have heq : (fun z => Real.log (sinhRatio z)) =ᶠ[nhds d]
      (fun z => Real.log (z / 2) - Real.log (Real.sinh (z / 2))) := by
    filter_upwards [Ioi_mem_nhds hd] with z hz
    have hz₀ : 0 < z := hz
    have hzhalf : 0 < z / 2 := by positivity
    rw [sinhRatio, if_neg (ne_of_gt hz₀),
      Real.log_div (ne_of_gt hzhalf) (ne_of_gt (Real.sinh_pos_iff.mpr hzhalf))]
  convert h.congr_of_eventuallyEq heq using 1
  field_simp [ne_of_gt hd, ne_of_gt hs]

theorem log_sinhRatio_derivative_bounds (d : ℝ) (hd : 0 < d) :
    -(d / 12) ≤ deriv (fun z => Real.log (sinhRatio z)) d ∧
      deriv (fun z => Real.log (sinhRatio z)) d ≤ 0 := by
  rw [(hasDerivAt_log_sinhRatio d hd).deriv]
  exact sinhRatio_log_derivative_value_bounds d hd

noncomputable def densityFactor (m v : ℝ) : ℝ :=
  Real.exp (-v / 2) / displacement m v

theorem densityFactor_step (m v : ℝ) (hm : 0 < m) (hd : 0 < displacement m v) :
    densityFactor m (gapMap m v) * deriv (gapMap m) v =
      densityFactor m v * sinhRatio (displacement m v) := by
  have hstep : -gapMap m v / 2 = -v / 2 + displacement m v / 2 := by
    unfold displacement
    ring
  have hexp : Real.exp (displacement m v) - 1 ≠ 0 := by
    have h : Real.exp 0 < Real.exp (displacement m v) := Real.exp_lt_exp.mpr hd
    rw [Real.exp_zero] at h
    exact ne_of_gt (sub_pos.mpr h)
  have hratio :
      sinhRatio (displacement m v) =
        displacement m v * Real.exp (displacement m v / 2) /
          (Real.exp (displacement m v) - 1) :=
    (eq_div_iff hexp).2 (sinhRatio_mul_exp_sub_one _ hd)
  rw [(hasDerivAt_gapMap m v).deriv, densityFactor, hstep, Real.exp_add,
    displacement_step, hratio]
  unfold densityFactor
  field_simp [ne_of_gt hm, Real.exp_ne_zero, hexp, ne_of_gt hd]

noncomputable def referenceDensity (β v : ℝ) : ℝ :=
  2 / (v * (v + 2 * β)) - (v + 3 * β) / (3 * (v + 2 * β) ^ 2) -
    1 / 36 - β ^ 3 / (9 * (v + 2 * β) ^ 3)

noncomputable def referencePrimitive (β v : ℝ) : ℝ :=
  Real.log (1 + 2 * β / v) / β + Real.log (v + 2 * β) / 3 -
    β / (3 * (v + 2 * β)) + v / 36 - β ^ 3 / (18 * (v + 2 * β) ^ 2)

theorem referencePrimitive_at_scale (β s : ℝ) (hβ : 0 < β) (hs : 0 < s) :
    referencePrimitive β (β * s) =
      Real.log (1 + 2 / s) / β + Real.log β / 3 + Real.log (s + 2) / 3 -
        1 / (3 * (s + 2)) + β * (s / 36 - 1 / (18 * (s + 2) ^ 2)) := by
  have harg : 1 + 2 * β / (β * s) = 1 + 2 / s := by
    field_simp [ne_of_gt hβ, ne_of_gt hs]
  have hsum : β * s + 2 * β = β * (s + 2) := by ring
  have hshift : s + 2 ≠ 0 := by positivity
  rw [referencePrimitive, harg, hsum, Real.log_mul (ne_of_gt hβ) hshift]
  field_simp [ne_of_gt hβ, hshift]
  ring

theorem hasDerivAt_referencePrimitive (β v : ℝ) (hβ : 0 < β) (hv : 0 < v) :
    HasDerivAt (referencePrimitive β) (-referenceDensity β v) v := by
  have hv0 : v ≠ 0 := ne_of_gt hv
  have hshift : v + 2 * β ≠ 0 := by positivity
  have hlogArg : 1 + 2 * β / v ≠ 0 := by positivity
  have hx : HasDerivAt (fun x : ℝ => x) 1 v := hasDerivAt_id v
  have hdiv := (hasDerivAt_const v (2 * β)).div hx hv0
  have hlog₁ := ((hdiv.const_add (1 : ℝ)).log hlogArg).div_const β
  have hsum := hx.add_const (2 * β)
  have hlog₂ := (hsum.log hshift).div_const (3 : ℝ)
  have hden₁ : 3 * (v + 2 * β) ≠ 0 := by positivity
  have hquot₁ := (hasDerivAt_const v β).div (hsum.const_mul (3 : ℝ)) hden₁
  have hden₂ : 18 * (v + 2 * β) ^ 2 ≠ 0 := by positivity
  have hquot₂ := (hasDerivAt_const v (β ^ 3)).div
    ((hsum.pow 2).const_mul (18 : ℝ)) hden₂
  have h := ((((hlog₁.add hlog₂).sub hquot₁).add (hx.div_const (36 : ℝ))).sub hquot₂)
  convert h using 1
  unfold referenceDensity
  simp only [Pi.div_apply, Pi.pow_apply]
  field_simp [ne_of_gt hβ, hv0, hshift, hlogArg]
  ring

#print axioms density_coefficient_neg_one
#print axioms density_coefficient_zero
#print axioms densityFactor_step
#print axioms gapOrbit_reciprocal
#print axioms log_sinhRatio_derivative_bounds
#print axioms referencePrimitive_at_scale
#print axioms hasDerivAt_referencePrimitive

end TowerAlgebra

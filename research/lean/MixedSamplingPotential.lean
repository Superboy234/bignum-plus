import Mathlib.Algebra.Order.Floor.Semiring
import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# Ceiling costs for mixed sampling

The cost of a positive gap counts the interior points in an equal mesh
whose segment widths do not exceed the target tolerance. An arbitrary
interior split decreases this cost by at most one. A suitably small
interior split preserves it.
-/

namespace MixedSampling

noncomputable def gapCost (width tolerance : ℝ) : ℕ :=
  ⌈width / tolerance⌉₊ - 1

theorem gapCost_eq_zero_iff {width tolerance : ℝ}
    (hwidth : 0 < width) (htol : 0 < tolerance) :
    gapCost width tolerance = 0 ↔ width ≤ tolerance := by
  have hceil : 0 < ⌈width / tolerance⌉₊ := Nat.ceil_pos.mpr (div_pos hwidth htol)
  have hsub : ⌈width / tolerance⌉₊ - 1 = 0 ↔ ⌈width / tolerance⌉₊ ≤ 1 := by
    omega
  rw [gapCost, hsub, Nat.ceil_le, Nat.cast_one, div_le_iff₀ htol, one_mul]

private theorem ceil_add_le_ceil_add_one (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    ⌈a⌉₊ + ⌈b⌉₊ ≤ ⌈a + b⌉₊ + 1 := by
  have h : (⌈a⌉₊ : ℝ) + (⌈b⌉₊ : ℝ) < (⌈a + b⌉₊ : ℝ) + 2 := by
    linarith only [Nat.ceil_lt_add_one ha, Nat.ceil_lt_add_one hb, Nat.le_ceil (a + b)]
  have hn : ⌈a⌉₊ + ⌈b⌉₊ < ⌈a + b⌉₊ + 2 := by exact_mod_cast h
  omega

theorem gapCost_split_le {left right tolerance : ℝ}
    (hl : 0 < left) (hr : 0 < right) (htol : 0 < tolerance) :
    gapCost (left + right) tolerance ≤ gapCost left tolerance + gapCost right tolerance + 1 := by
  have hl₁ : 0 < ⌈left / tolerance⌉₊ := Nat.ceil_pos.mpr (div_pos hl htol)
  have hr₁ : 0 < ⌈right / tolerance⌉₊ := Nat.ceil_pos.mpr (div_pos hr htol)
  have h := Nat.ceil_add_le (left / tolerance) (right / tolerance)
  rw [gapCost, gapCost, gapCost, add_div]
  omega

theorem gapCost_split_nonincreasing {left right tolerance : ℝ}
    (hl : 0 < left) (hr : 0 < right) (htol : 0 < tolerance) :
    gapCost left tolerance + gapCost right tolerance ≤ gapCost (left + right) tolerance := by
  have hl₁ : 0 < ⌈left / tolerance⌉₊ := Nat.ceil_pos.mpr (div_pos hl htol)
  have hr₁ : 0 < ⌈right / tolerance⌉₊ := Nat.ceil_pos.mpr (div_pos hr htol)
  have h := ceil_add_le_ceil_add_one (left / tolerance) (right / tolerance)
    (div_pos hl htol).le (div_pos hr htol).le
  rw [gapCost, gapCost, gapCost, add_div]
  omega

theorem exists_gapCost_preserving_split {width tolerance : ℝ}
    (hwidth : 0 < width) (htol : 0 < tolerance) :
    ∃ left : ℝ, 0 < left ∧ left < width ∧
      gapCost left tolerance + gapCost (width - left) tolerance = gapCost width tolerance := by
  let x := width / tolerance
  let n := ⌈x⌉₊
  have hx : 0 < x := div_pos hwidth htol
  have hn : n ≠ 0 := Nat.ne_of_gt (Nat.ceil_pos.mpr hx)
  have hnBounds : (↑(n - 1) : ℝ) < x ∧ x ≤ ↑n := (Nat.ceil_eq_iff hn).mp rfl
  let r := min 1 (x - (↑(n - 1) : ℝ)) / 2
  have hmin : 0 < min 1 (x - (↑(n - 1) : ℝ)) := lt_min (by norm_num) (sub_pos.mpr hnBounds.1)
  have hr : 0 < r := div_pos hmin (by norm_num)
  have hrOne : r ≤ 1 := by
    dsimp only [r]
    linarith only [min_le_left 1 (x - (↑(n - 1) : ℝ))]
  have hrSlack : r < x - (↑(n - 1) : ℝ) := by
    dsimp only [r]
    linarith only [hmin, min_le_right 1 (x - (↑(n - 1) : ℝ))]
  have hrX : r < x := by
    have hnonneg : 0 ≤ (↑(n - 1) : ℝ) := Nat.cast_nonneg _
    linarith only [hrSlack, hnonneg]
  have hceilR : ⌈r⌉₊ = 1 := by
    apply (Nat.ceil_eq_iff (by decide : 1 ≠ 0)).mpr
    simpa using And.intro hr hrOne
  have hceilOther : ⌈x - r⌉₊ = n :=
    (Nat.ceil_eq_iff hn).mpr ⟨by linarith only [hrSlack], by linarith only [hnBounds.2, hr]⟩
  refine ⟨r * tolerance, mul_pos hr htol, (lt_div_iff₀ htol).mp hrX, ?_⟩
  have hleft : r * tolerance / tolerance = r := mul_div_cancel_right₀ r (ne_of_gt htol)
  have hright : (width - r * tolerance) / tolerance = x - r := by
    rw [sub_div, hleft]
  simp only [gapCost, hleft, hright, hceilR, hceilOther, Nat.sub_self, Nat.zero_add, n, x]

theorem uniform_grid_size {width tolerance : ℝ} (hwidth : 0 < width) (htol : 0 < tolerance) :
    0 < ⌈width / tolerance⌉₊ ∧ width / (⌈width / tolerance⌉₊ : ℝ) ≤ tolerance ∧
      gapCost width tolerance = ⌈width / tolerance⌉₊ - 1 := by
  have hceil : 0 < ⌈width / tolerance⌉₊ := Nat.ceil_pos.mpr (div_pos hwidth htol)
  have hcast : 0 < (⌈width / tolerance⌉₊ : ℝ) := Nat.cast_pos.mpr hceil
  refine ⟨hceil, (div_le_iff₀ hcast).mpr ?_, rfl⟩
  rw [mul_comm tolerance]
  exact (div_le_iff₀ htol).mp (Nat.le_ceil _)

/-- Extra knots may subdivide the uniform grid. Every resulting gap still
    fits the tolerance, since no interior grid point can lie in the gap. -/
theorem uniform_grid_gap {width tolerance x y : ℝ} (hwidth : 0 < width)
    (htol : 0 < tolerance) (hx : 0 ≤ x) (hy : y ≤ width)
    (hclear : ∀ k : ℕ, 0 < k → k < ⌈width / tolerance⌉₊ →
      ¬ (x < (k : ℝ) * (width / (⌈width / tolerance⌉₊ : ℝ)) ∧
        (k : ℝ) * (width / (⌈width / tolerance⌉₊ : ℝ)) < y)) :
    y - x ≤ tolerance := by
  let n := ⌈width / tolerance⌉₊
  let d := width / (n : ℝ)
  obtain ⟨hn, hstep, _⟩ := uniform_grid_size hwidth htol
  have hnreal : 0 < (n : ℝ) := Nat.cast_pos.mpr hn
  have hd : 0 < d := div_pos hwidth hnreal
  by_contra! hgap
  let k := ⌊x / d⌋₊ + 1
  have hk : 0 < k := Nat.succ_pos _
  have hleft : x < (k : ℝ) * d := by
    apply (div_lt_iff₀ hd).mp
    simpa only [k, Nat.cast_add, Nat.cast_one] using Nat.lt_floor_add_one (x / d)
  have hright : (k : ℝ) * d < y := by
    have hfloor := (le_div_iff₀ hd).mp (Nat.floor_le (div_nonneg hx hd.le))
    simp only [k, Nat.cast_add, Nat.cast_one, add_mul, one_mul]
    change d ≤ tolerance at hstep
    linarith
  have hnWidth : (n : ℝ) * d = width := by
    rw [mul_comm, div_mul_cancel₀ _ hnreal.ne']
  have hkn : k < n := by
    have h : (k : ℝ) * d < (n : ℝ) * d := by
      rw [hnWidth]
      exact hright.trans_le hy
    exact_mod_cast (lt_of_mul_lt_mul_right h hd.le)
  exact hclear k hk hkn ⟨hleft, hright⟩

#print axioms gapCost_eq_zero_iff
#print axioms gapCost_split_le
#print axioms gapCost_split_nonincreasing
#print axioms exists_gapCost_preserving_split
#print axioms uniform_grid_size
#print axioms uniform_grid_gap

end MixedSampling

import MixedSamplingPotential
import Mathlib.Data.Nat.Find

/-!
# Exact lower bound with free interior knots

The one-sided endpoint bound and the bounds on pairs of successive gaps
control the extent of a trimmed knot sequence. A curve concentrated in the
upper left has disjoint sets of observations in the two trimmed sequences.
-/

namespace MixedSampling

theorem span_le_of_adjacent_pairs (n : ℕ) (f : ℕ → ℝ) (tolerance : ℝ)
    (hlast : ∀ k, n = k + 1 → f n - f k ≤ tolerance)
    (hpairs : ∀ i, i + 2 ≤ n → f (i + 2) - f i ≤ 2 * tolerance) :
    f n - f 0 ≤ (n : ℝ) * tolerance := by
  induction n using Nat.strong_induction_on generalizing f with
  | h n ih =>
    cases n with
    | zero => simp
    | succ k =>
      cases k with
      | zero => simpa using hlast 0 rfl
      | succ m =>
        have htail := ih m (by omega) (fun i => f (i + 2))
          (by
            intro k hk
            exact hlast (k + 2) (by omega))
          (by
            intro i hi
            exact hpairs (i + 2) (by omega))
        have hhead := hpairs 0 (by omega)
        simp only [Nat.cast_succ]
        change f (m + 2) - f 0 ≤ ((↑m : ℝ) + 1 + 1) * tolerance
        linarith

/-- The positive slack to the last insufficient grid is preserved by trimming. -/
theorem gapCost_le_of_trimmed_span {width tolerance trimmed : ℝ} (n : ℕ)
    (htol : 0 < tolerance) (hspan : trimmed ≤ ((n : ℝ) + 1) * tolerance)
    (hslack : (↑(gapCost width tolerance) : ℝ) * tolerance < trimmed) :
    gapCost width tolerance ≤ n := by
  by_contra! h
  have hcast : (↑(n + 1) : ℝ) ≤ ↑(gapCost width tolerance) := by
    exact_mod_cast Nat.succ_le_of_lt h
  have hm := mul_le_mul_of_nonneg_right hcast htol.le
  push_cast at hm
  linarith

theorem gapCost_slack {width tolerance : ℝ} (hwidth : 0 < width) (htol : 0 < tolerance) :
    (↑(gapCost width tolerance) : ℝ) * tolerance < width := by
  have hceil : ⌈width / tolerance⌉₊ ≠ 0 := (Nat.ceil_pos.mpr (div_pos hwidth htol)).ne'
  exact (lt_div_iff₀ htol).mp ((Nat.ceil_eq_iff hceil).mp rfl).1

/-- The two retained sequences may share an endpoint, which is already
    subtracted from their counts. `p` is the last index in the left strip
    and `q` is the first index in the top strip. -/
theorem corner_query_lower_bound (n p q : ℕ) (x y : ℕ → ℝ)
    (width height horizontal vertical δx δy : ℝ)
    (hn : 0 < n) (hp : p < n) (hq : 0 < q) (hqn : q ≤ n) (hdisjoint : q ≤ p + 1)
    (hh : 0 < horizontal) (hv : 0 < vertical)
    (hx : width ≤ x n) (hy : y 0 ≤ 0) (hleft : x p ≤ δx) (htop : height - δy ≤ y q)
    (hslackx : (↑(gapCost width horizontal) : ℝ) * horizontal < width - δx)
    (hslacky : (↑(gapCost height vertical) : ℝ) * vertical < height - δy)
    (hlast : x n - x (n - 1) ≤ horizontal) (hfirst : y 1 - y 0 ≤ vertical)
    (hxpairs : ∀ i, i + 2 ≤ n → x (i + 2) - x i ≤ 2 * horizontal)
    (hypairs : ∀ i, i + 2 ≤ n → y (i + 2) - y i ≤ 2 * vertical) :
    gapCost width horizontal + gapCost height vertical ≤ n - 1 := by
  have hspanX : x n - x p ≤ (↑(n - p) : ℝ) * horizontal := by
    have h := span_le_of_adjacent_pairs (n - p) (fun i => x (p + i)) horizontal
      (by
        intro k hk
        simpa only [show p + (n - p) = n by omega, show p + k = n - 1 by omega] using hlast)
      (by
        intro i hi
        simpa only [Nat.add_assoc] using hxpairs (p + i) (by omega))
    simpa only [Nat.add_zero, show p + (n - p) = n by omega] using h
  have hspanY : y q - y 0 ≤ (q : ℝ) * vertical := by
    have h := span_le_of_adjacent_pairs q (fun i => -y (q - i)) vertical
      (by
        intro k hk
        simp only [Nat.sub_self, show q - k = 1 by omega, neg_sub_neg]
        exact hfirst)
      (by
        intro i hi
        rw [neg_sub_neg]
        exact (show y (q - i) - y (q - (i + 2)) ≤ 2 * vertical by
          simpa only [show q - (i + 2) + 2 = q - i by omega] using
            hypairs (q - (i + 2)) (by omega)))
    simpa only [Nat.sub_self, Nat.sub_zero, neg_sub_neg] using h
  have hxCount : gapCost width horizontal ≤ n - p - 1 := by
    apply gapCost_le_of_trimmed_span (n - p - 1) hh (trimmed := x n - x p)
    · have heq : (↑(n - p - 1) : ℝ) + 1 = ↑(n - p) := by
        exact_mod_cast (show n - p - 1 + 1 = n - p by omega)
      rwa [heq]
    · linarith
  have hyCount : gapCost height vertical ≤ q - 1 := by
    apply gapCost_le_of_trimmed_span (q - 1) hv (trimmed := y q - y 0)
    · have heq : (↑(q - 1) : ℝ) + 1 = q := by exact_mod_cast (show q - 1 + 1 = q by omega)
      rwa [heq]
    · linarith
  omega

theorem query_lower_bound_of_corner (n : ℕ) (x y : ℕ → ℝ)
    (width height horizontal vertical δx δy : ℝ)
    (hδy : 0 < δy ∧ δy < height) (hh : 0 < horizontal) (hv : 0 < vertical)
    (hx : width ≤ x n) (hy : y 0 ≤ 0) (hyend : height ≤ y n)
    (hcorner : ∀ i ≤ n, y i < height - δy → x i ≤ δx)
    (hslackx : (↑(gapCost width horizontal) : ℝ) * horizontal < width - δx)
    (hslacky : (↑(gapCost height vertical) : ℝ) * vertical < height - δy)
    (hlast : x n - x (n - 1) ≤ horizontal) (hfirst : y 1 - y 0 ≤ vertical)
    (hxpairs : ∀ i, i + 2 ≤ n → x (i + 2) - x i ≤ 2 * horizontal)
    (hypairs : ∀ i, i + 2 ≤ n → y (i + 2) - y i ≤ 2 * vertical) :
    gapCost width horizontal + gapCost height vertical ≤ n - 1 := by
  classical
  have htop : ∃ i, height - δy ≤ y i := ⟨n, by linarith [hδy.1]⟩
  let q := Nat.find htop
  have hq : 0 < q := by
    by_contra! h
    have heq : q = 0 := by omega
    have h := Nat.find_spec htop
    change height - δy ≤ y q at h
    rw [heq] at h
    linarith [hδy.2]
  have hqn : q ≤ n := Nat.find_min' htop (by linarith [hδy.1])
  have hpq : q - 1 < q := by omega
  have hleft : x (q - 1) ≤ δx :=
    hcorner (q - 1) (by omega) (lt_of_not_ge (Nat.find_min htop hpq))
  exact corner_query_lower_bound n (q - 1) q x y width height horizontal vertical δx δy
    (by omega) (by omega) hq hqn (by omega) hh hv hx hy hleft (Nat.find_spec htop)
    hslackx hslacky hlast hfirst hxpairs hypairs

#print axioms span_le_of_adjacent_pairs
#print axioms gapCost_slack
#print axioms query_lower_bound_of_corner

end MixedSampling

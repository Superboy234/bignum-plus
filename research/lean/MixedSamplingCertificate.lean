import Mathlib.Topology.Order.DenselyOrdered
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Tactic.Linarith

/-!
# Uniform error certificates on a sampling cell

Monotonicity provides the upper bound by confining both values to the
sampled range. For the lower bound, full interior realizability allows
an adversary to approach the far endpoint while the interpolant is still
arbitrarily close to the near endpoint.
-/

open Filter Set Topology

namespace MixedSampling

theorem cell_error_of_range {a b c d tolerance : ℝ} {f g : ℝ → ℝ}
    (hf : MapsTo f (Icc a b) (Icc c d)) (hg : MapsTo g (Icc a b) (Icc c d))
    (htol : d - c ≤ tolerance) :
    ∀ x ∈ Icc a b, |f x - g x| ≤ tolerance := by
  intro x hx
  have hfx := hf hx
  have hgx := hg hx
  exact abs_le.mpr ⟨by linarith only [hfx.1, hgx.2, htol],
    by linarith only [hfx.2, hgx.1, htol]⟩

theorem exists_cell_error_gt {a b c d tolerance : ℝ} {g : ℝ → ℝ}
    {family : Set (ℝ → ℝ)} (hab : a < b) (hcd : c < d)
    (hcont : ContinuousWithinAt g (Icc a b) a) (hleft : g a = c)
    (hfull : ∀ x ∈ Ioo a b, ∀ y ∈ Ioo c d, ∃ f ∈ family, f x = y)
    (htol : tolerance < d - c) :
    ∃ x ∈ Ioo a b, ∃ f ∈ family, tolerance < |f x - g x| := by
  let threshold := (c + d - tolerance) / 2
  have hthreshold : c < threshold := by dsimp [threshold]; linarith
  have hsum : threshold + tolerance < d := by dsimp [threshold]; linarith
  have hcont' : ContinuousWithinAt g (Ioo a b) a := hcont.mono Ioo_subset_Icc_self
  have hevent : ∀ᶠ x in 𝓝[Ioo a b] a, g x < threshold := by
    have hy : ∀ᶠ y in 𝓝 (g a), y < threshold :=
      Iio_mem_nhds (by rw [hleft]; exact hthreshold)
    exact hcont'.eventually hy
  haveI := left_nhdsWithin_Ioo_neBot hab
  have hmem : ∀ᶠ x in 𝓝[Ioo a b] a, x ∈ Ioo a b := self_mem_nhdsWithin
  obtain ⟨x, hx, hgx⟩ := (hmem.and hevent).exists
  obtain ⟨y, hy₁, hy₂⟩ := exists_between (max_lt hcd hsum)
  obtain ⟨f, hf, hfx⟩ := hfull x hx y ⟨(le_max_left _ _).trans_lt hy₁, hy₂⟩
  refine ⟨x, hx, f, hf, ?_⟩
  rw [hfx]
  have hy₃ : threshold + tolerance < y := (le_max_right _ _).trans_lt hy₁
  exact (show tolerance < y - g x by linarith).trans_le (le_abs_self _)

theorem cell_uniform_error_iff {a b c d tolerance : ℝ} {g : ℝ → ℝ}
    {family : Set (ℝ → ℝ)} (hab : a < b) (hcd : c < d)
    (hcont : ContinuousWithinAt g (Icc a b) a) (hleft : g a = c)
    (hg : MapsTo g (Icc a b) (Icc c d))
    (hrange : ∀ f ∈ family, MapsTo f (Icc a b) (Icc c d))
    (hfull : ∀ x ∈ Ioo a b, ∀ y ∈ Ioo c d, ∃ f ∈ family, f x = y) :
    (∀ f ∈ family, ∀ x ∈ Icc a b, |f x - g x| ≤ tolerance) ↔ d - c ≤ tolerance := by
  constructor
  · intro hbound
    by_contra! htol
    obtain ⟨x, hx, f, hf, herror⟩ := exists_cell_error_gt hab hcd hcont hleft hfull htol
    exact (not_lt_of_ge (hbound f hf x (Ioo_subset_Icc_self hx))) herror
  · intro htol f hf
    exact cell_error_of_range (hrange f hf) hg htol

/-- Necessary endpoint inequalities when every interior value can occur. -/
theorem relaxed_cell_endpoint_bounds_of_pointwise {a b c d tolerance : ℝ} {g : ℝ → ℝ}
    (hab : a < b) (hcd : c < d)
    (hleft : ContinuousWithinAt g (Icc a b) a)
    (hright : ContinuousWithinAt g (Icc a b) b)
    (herror : ∀ x ∈ Ioo a b, ∀ y ∈ Ioo c d, |y - g x| ≤ tolerance) :
    d - tolerance ≤ g a ∧ g b ≤ c + tolerance := by
  have hpoint (x : ℝ) (hx : x ∈ Ioo a b) : d - tolerance ≤ g x ∧ g x ≤ c + tolerance := by
    constructor
    · by_contra! h
      obtain ⟨y, hy, hyd⟩ := exists_between (show max c (g x + tolerance) < d by
        exact max_lt hcd (by linarith))
      have hgt := (le_max_right c (g x + tolerance)).trans_lt hy
      have hle := (abs_le.mp (herror x hx y ⟨(le_max_left _ _).trans_lt hy, hyd⟩)).2
      linarith
    · by_contra! h
      obtain ⟨y, hcy, hy⟩ := exists_between (show c < min d (g x - tolerance) by
        exact lt_min hcd (by linarith))
      have hlt := hy.trans_le (min_le_right d (g x - tolerance))
      have hge := (abs_le.mp (herror x hx y ⟨hcy, hy.trans_le (min_le_left _ _)⟩)).1
      linarith
  constructor
  · haveI := left_nhdsWithin_Ioo_neBot hab
    have hmem : ∀ᶠ x in 𝓝[Ioo a b] a, x ∈ Ioo a b := self_mem_nhdsWithin
    exact ge_of_tendsto (hleft.mono Ioo_subset_Icc_self)
      (hmem.mono fun x hx => (hpoint x hx).1)
  · haveI := right_nhdsWithin_Ioo_neBot hab
    have hmem : ∀ᶠ x in 𝓝[Ioo a b] b, x ∈ Ioo a b := self_mem_nhdsWithin
    exact le_of_tendsto (hright.mono Ioo_subset_Icc_self)
      (hmem.mono fun x hx => (hpoint x hx).2)

theorem relaxed_cell_endpoint_bounds {a b c d tolerance : ℝ} {g : ℝ → ℝ}
    {family : Set (ℝ → ℝ)} (hab : a < b) (hcd : c < d)
    (hleft : ContinuousWithinAt g (Icc a b) a)
    (hright : ContinuousWithinAt g (Icc a b) b)
    (hfull : ∀ x ∈ Ioo a b, ∀ y ∈ Ioo c d, ∃ f ∈ family, f x = y)
    (herror : ∀ f ∈ family, ∀ x ∈ Ioo a b, |f x - g x| ≤ tolerance) :
    d - tolerance ≤ g a ∧ g b ≤ c + tolerance := by
  apply relaxed_cell_endpoint_bounds_of_pointwise hab hcd hleft hright
  intro x hx y hy
  obtain ⟨f, hf, heq⟩ := hfull x hx y hy
  rw [← heq]
  exact herror f hf x hx

theorem edge_and_pairs_of_relaxed_bounds (n : ℕ) (y estimate : ℕ → ℝ) (tol : ℝ)
    (hn : 0 < n) (h₀ : estimate 0 = y 0) (hn' : estimate n = y n)
    (hbound : ∀ i < n, y (i + 1) - tol ≤ estimate i ∧ estimate (i + 1) ≤ y i + tol) :
    y 1 - y 0 ≤ tol ∧ y n - y (n - 1) ≤ tol ∧
      ∀ i, i + 2 ≤ n → y (i + 2) - y i ≤ 2 * tol := by
  have hleft := (hbound 0 hn).1
  have hright := (hbound (n - 1) (by omega)).2
  simp only [show n - 1 + 1 = n by omega, hn'] at hright
  refine ⟨by linarith, by linarith, ?_⟩
  intro i hi
  have hupper := (hbound i (by omega)).2
  have hlower := (hbound (i + 1) (by omega)).1
  change y (i + 2) - tol ≤ estimate (i + 1) at hlower
  linarith

theorem exists_strictMono_between_iff {n : ℕ} (lower upper : Fin n → ℝ) :
    (∃ p : Fin n → ℝ, StrictMono p ∧ ∀ i, lower i ≤ p i ∧ p i ≤ upper i) ↔
      (∀ i, lower i ≤ upper i) ∧ ∀ ⦃i j⦄, i < j → lower i < upper j := by
  constructor
  · rintro ⟨p, hp, hbounds⟩
    exact ⟨fun i => (hbounds i).1.trans (hbounds i).2,
      fun {i j} hij => (hbounds i).1.trans_lt ((hp hij).trans_le (hbounds j).2)⟩
  · rintro ⟨hself, hcross⟩
    classical
    let pairs := (Finset.univ : Finset (Fin n × Fin n)).filter (fun ij => ij.1 < ij.2)
    let slack (ij : Fin n × Fin n) := (upper ij.2 - lower ij.1) /
      ((ij.2.val : ℝ) - (ij.1.val : ℝ))
    obtain ⟨η, hη, hslack⟩ : ∃ η : ℝ, 0 < η ∧ ∀ ij ∈ pairs, η ≤ slack ij := by
      by_cases hne : pairs.Nonempty
      · refine ⟨pairs.inf' hne slack, (Finset.lt_inf'_iff hne).mpr ?_, ?_⟩
        · intro ij hij
          have hlt : ij.1 < ij.2 := (Finset.mem_filter.mp hij).2
          have hval : ij.1.val < ij.2.val := hlt
          have hcast : (ij.1.val : ℝ) < (ij.2.val : ℝ) := by exact_mod_cast hval
          exact div_pos (sub_pos.mpr (hcross hlt)) (sub_pos.mpr hcast)
        · intro ij hij
          exact Finset.inf'_le slack hij
      · exact ⟨1, by norm_num, fun ij hij => (hne ⟨ij, hij⟩).elim⟩
    let preceding (i : Fin n) := Finset.univ.filter (fun k : Fin n => k ≤ i)
    have hprefix (i : Fin n) : i ∈ preceding i := by simp [preceding]
    let offset (i : Fin n) : ℝ := η * (i.val : ℝ)
    let envelope (i : Fin n) := (preceding i).sup' ⟨i, hprefix i⟩ (fun k => lower k - offset k)
    let p (i : Fin n) := envelope i + offset i
    refine ⟨p, ?_, ?_⟩
    · intro i j hij
      have hval : i.val < j.val := hij
      have hcast : (i.val : ℝ) < (j.val : ℝ) := by exact_mod_cast hval
      have hoffset : offset i < offset j := mul_lt_mul_of_pos_left hcast hη
      have hmono : envelope i ≤ envelope j := by
        apply Finset.sup'_le
        intro k hk
        have hki : k ≤ i := (Finset.mem_filter.mp hk).2
        have hkj : k ∈ preceding j := by simp [preceding, hki.trans hij.le]
        exact Finset.le_sup' (fun k => lower k - offset k) hkj
      exact add_lt_add_of_le_of_lt hmono hoffset
    · intro i
      have hl : lower i - offset i ≤ envelope i :=
        Finset.le_sup' (fun k => lower k - offset k) (hprefix i)
      have hu : envelope i ≤ upper i - offset i := by
        apply Finset.sup'_le
        intro k hk
        have hki : k ≤ i := (Finset.mem_filter.mp hk).2
        rcases eq_or_lt_of_le hki with heq | hlt
        · subst k
          exact sub_le_sub_right (hself i) _
        · have hpairs : (k, i) ∈ pairs := by simp [pairs, hlt]
          have hval : k.val < i.val := hlt
          have hcast : (k.val : ℝ) < (i.val : ℝ) := by exact_mod_cast hval
          have hηle : η * ((i.val : ℝ) - (k.val : ℝ)) ≤ upper i - lower k :=
            (le_div_iff₀ (sub_pos.mpr hcast)).mp (hslack (k, i) hpairs)
          dsimp only [offset]
          linarith only [hηle]
      exact ⟨by dsimp only [p]; linarith only [hl], by dsimp only [p]; linarith only [hu]⟩

#print axioms cell_uniform_error_iff
#print axioms relaxed_cell_endpoint_bounds
#print axioms edge_and_pairs_of_relaxed_bounds
#print axioms exists_strictMono_between_iff

end MixedSampling

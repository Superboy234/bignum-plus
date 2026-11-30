import MixedSamplingAnalytic
import MixedSamplingCertificate
import MixedSamplingRelaxed
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.Data.List.OfFn
import Mathlib.Topology.Order.IntermediateValue

/-!
# Analytic towers and the relaxed sampling lower bound

A starting jointly analytic tower family is an input to the theorem. The
construction preserves the recurrence and observations and realizes any
interior point of a cell. The corner witness then forces the query bound.
-/

open Set MixedSamplingAnalytic

namespace MixedSampling

structure TowerFamily (bases : Set ℝ) where
  value : ℝ → ℝ → ℝ
  positive_base : ∀ b ∈ bases, 0 < b
  analytic : ∀ b ∈ bases, ∀ h > -2,
    AnalyticAt ℝ (fun p : ℝ × ℝ => value p.1 p.2) (b, h)
  increasing : ∀ b ∈ bases, StrictMonoOn (value b) (Ioi (-2 : ℝ))
  positive_slope : ∀ b ∈ bases, ∀ h > -2, 0 < deriv (value b) h
  zero : ∀ b ∈ bases, value b 0 = 1
  next : ∀ b ∈ bases, ∀ h > -2, value b (h + 1) = Real.exp (Real.log b * value b h)

theorem TowerFamily.one {bases : Set ℝ} (T : TowerFamily bases) {b : ℝ} (hb : b ∈ bases) :
    T.value b 1 = b := by
  simpa [T.zero b hb, Real.exp_log (T.positive_base b hb)] using T.next b hb 0 (by norm_num)

theorem TowerFamily.analyticAt_height {bases : Set ℝ} (T : TowerFamily bases)
    {b h : ℝ} (hb : b ∈ bases) (hh : -2 < h) : AnalyticAt ℝ (T.value b) h := by
  have hpoint : AnalyticAt ℝ (fun t : ℝ => (b, t)) h := analyticAt_const.prod analyticAt_id
  exact (T.analytic b hb h hh).comp hpoint

theorem TowerFamily.exists_height {bases : Set ℝ} (T : TowerFamily bases)
    {b a c y : ℝ} (hb : b ∈ bases) (ha : -2 < a) (hac : a < c)
    (hy : y ∈ Ioo (T.value b a) (T.value b c)) :
    ∃ h ∈ Ioo a c, T.value b h = y := by
  have hc : ContinuousOn (T.value b) (Icc a c) := by
    intro h hh
    exact (T.analyticAt_height hb (ha.trans_le hh.1)).continuousAt.continuousWithinAt
  obtain ⟨h, hh, heq⟩ := intermediate_value_Icc hac.le hc (Ioo_subset_Icc_self hy)
  have hna : h ≠ a := fun e => (ne_of_lt hy.1) (by simpa [e] using heq)
  have hnc : h ≠ c := fun e => (ne_of_gt hy.2) (by simpa [e] using heq)
  exact ⟨h, ⟨lt_of_le_of_ne hh.1 (Ne.symm hna), lt_of_le_of_ne hh.2 hnc⟩, heq⟩

private theorem periodic_deriv_bound {f : ℝ → ℝ} (hper : Function.Periodic f 1)
    (han : ∀ x, AnalyticAt ℝ f x) : ∃ D ≥ 0, ∀ x, |deriv f x| ≤ D := by
  have hdiff : ContDiff ℝ 1 f := contDiff_iff_contDiffAt.mpr fun x => (han x).contDiffAt
  have hcont : Continuous (fun x => |deriv f x|) := hdiff.continuous_deriv_one.abs
  have hdper : Function.Periodic (deriv f) 1 := by
    intro x
    rw [← deriv_comp_add_const, show (fun x => f (x + 1)) = f from funext hper]
  obtain ⟨z, hz, hmax⟩ := isCompact_Icc.exists_isMaxOn
    (nonempty_Icc.mpr (zero_le_one : (0 : ℝ) ≤ 1)) hcont.continuousOn
  refine ⟨|deriv f z|, abs_nonneg _, fun x => ?_⟩
  have heq : deriv f (Int.fract x) = deriv f x := by
    simpa only [Int.fract, zsmul_one] using hdper.sub_zsmul_eq (x := x) ⌊x⌋
  rw [← heq]
  exact hmax ⟨Int.fract_nonneg x, (Int.fract_lt_one x).le⟩

private noncomputable def baseScale : List ℝ → ℝ → ℝ
  | [], _ => 1
  | c :: cs, b => (b - c)^2 / (1 + (b - c)^2) * baseScale cs b

private theorem analytic_baseScale (cs : List ℝ) (b : ℝ) : AnalyticAt ℝ (baseScale cs) b := by
  induction cs with
  | nil => exact analyticAt_const
  | cons c cs ih =>
    have h : AnalyticAt ℝ (fun x : ℝ => (x - c)^2) b := by fun_prop
    have hden : AnalyticAt ℝ (fun x : ℝ => 1 + (x - c)^2) b := analyticAt_const.add h
    have hne : 1 + (b - c)^2 ≠ 0 := by positivity
    exact (h.div hden hne).mul ih

private theorem baseScale_bounds (cs : List ℝ) (b : ℝ) : 0 ≤ baseScale cs b ∧ baseScale cs b ≤ 1 := by
  induction cs with
  | nil => simp [baseScale]
  | cons c cs ih =>
    have hlo : 0 ≤ (b - c)^2 / (1 + (b - c)^2) := by positivity
    have hhi : (b - c)^2 / (1 + (b - c)^2) ≤ 1 := by
      exact (div_le_one (by positivity)).mpr (by linarith)
    exact ⟨mul_nonneg hlo ih.1, mul_le_one₀ hhi ih.1 ih.2⟩

private theorem baseScale_zero {cs : List ℝ} {b : ℝ} (hb : b ∈ cs) : baseScale cs b = 0 := by
  induction cs with
  | nil => simp at hb
  | cons c cs ih =>
    rcases List.mem_cons.mp hb with rfl | hb
    · simp [baseScale]
    · simp [baseScale, ih hb]

private theorem baseScale_pos {cs : List ℝ} {b : ℝ} (hb : b ∉ cs) : 0 < baseScale cs b := by
  induction cs with
  | nil => simp [baseScale]
  | cons c cs ih =>
    have hne : b - c ≠ 0 := sub_ne_zero.mpr fun e => hb (by simp [e])
    exact mul_pos (div_pos (sq_pos_of_ne_zero hne) (by positivity))
      (ih fun h => hb (List.mem_cons_of_mem c h))

private theorem steps_positive_deriv {bump slope : ℝ → ℝ} {bound : ℝ}
    (hd : ∀ h, HasDerivAt bump (slope h) h) (hbound : ∀ h, |slope h| ≤ bound)
    (steps : List ℝ) (hsmall : ∀ a ∈ steps, |a| * bound < 1) (h : ℝ) :
    ∃ d > 0, HasDerivAt (applySteps bump steps) d h := by
  induction steps with
  | nil => exact ⟨1, zero_lt_one, hasDerivAt_id h⟩
  | cons a previous ih =>
    obtain ⟨d, hdpos, hprevious⟩ := ih (fun u hu => hsmall u (by simp [hu]))
    let z := applySteps bump previous h
    have hs : |a * slope z| < 1 := by
      rw [abs_mul]
      exact (mul_le_mul_of_nonneg_left (hbound z) (abs_nonneg a)).trans_lt (hsmall a (by simp))
    have hdstep : HasDerivAt (step bump a) (1 + a * slope z) z :=
      (hasDerivAt_id z).add ((hd z).const_mul a)
    refine ⟨(1 + a * slope z) * d, mul_pos (by linarith [(abs_lt.mp hs).1]) hdpos, ?_⟩
    exact hdstep.comp h hprevious

theorem TowerFamily.transport {bases : Set ℝ} (T : TowerFamily bases)
    (other centers : List ℝ) {b u v : ℝ} (hnot : b ∉ other)
    (hcenters : ∀ c ∈ centers, c ∈ Icc (0 : ℝ) 1)
    (hgap : ∀ x ∈ uIcc u v, x ∈ Ioo (0 : ℝ) 1 ∧ x ∉ centers) :
    ∃ U : TowerFamily bases, U.value b u = T.value b v ∧
      (∀ c ∈ other, ∀ h, U.value c h = T.value c h) ∧
      ∀ h ∈ centers, U.value b h = T.value b h := by
  let K := trigBump 0 (0 :: centers)
  let bump := fun c h => baseScale other c * K h
  have hK (h : ℝ) : AnalyticAt ℝ K h := analyticAt_trigBump 0 _ _
  have hperiod (c h : ℝ) : bump c (h + 1) = bump c h := by
    simp only [bump, K, trigBump_add_one]
  have hzero (c : ℝ) : bump c 0 = 0 := by
    simp [bump, K, trigBump_zero_of_mem 0 (0 :: centers) (h := 0) (by simp)]
  have han (c h : ℝ) : AnalyticAt ℝ (fun p : ℝ × ℝ => bump p.1 p.2) (c, h) := by
    have hfst : AnalyticAt ℝ (fun p : ℝ × ℝ => p.1) (c, h) := analyticAt_fst
    have hsnd : AnalyticAt ℝ (fun p : ℝ × ℝ => p.2) (c, h) := analyticAt_snd
    have hbase : AnalyticAt ℝ (baseScale other ∘ (Prod.fst : ℝ × ℝ → ℝ)) (c, h) :=
      (analytic_baseScale other c).comp hfst
    have hheight : AnalyticAt ℝ (K ∘ (Prod.snd : ℝ × ℝ → ℝ)) (c, h) := (hK h).comp hsnd
    exact hbase.mul hheight
  obtain ⟨D, hD, hbound⟩ := periodic_deriv_bound (trigBump_add_one 0 _) hK
  let limit : ℝ := 1 / (D + 1)
  have hlim : 0 < limit := by dsimp [limit]; positivity
  have hbumpCont : Continuous (bump b) := continuous_iff_continuousAt.mpr fun h =>
    ((analyticAt_const (v := baseScale other b)).mul (hK h)).continuousAt
  obtain ⟨steps, hs, hvalue⟩ := exists_applySteps_eq_of_pos hlim hbumpCont.continuousOn
    (fun h hh => mul_pos (baseScale_pos hnot) (trigBump_pos_in_gap 0 _ (hgap h hh).1
      (by simpa using hcenters) (by simpa using And.intro (hgap h hh).1.1.ne' (hgap h hh).2)))
  let φ := fun c => applySteps (bump c) steps
  have hφderiv (c h : ℝ) : ∃ d > 0, HasDerivAt (φ c) d h := by
    apply steps_positive_deriv (slope := fun h => baseScale other c * deriv K h)
      (bound := D) (h := h)
    · intro h
      exact ((hK h).differentiableAt.hasDerivAt).const_mul _
    · intro h
      have hc := baseScale_bounds other c
      rw [abs_mul, abs_of_nonneg hc.1]
      exact (mul_le_mul_of_nonneg_right hc.2 (abs_nonneg _)).trans (by simpa using hbound h)
    · intro a ha
      have hl := (lt_div_iff₀ (by positivity : 0 < D + 1)).mp (hs a ha)
      nlinarith [abs_nonneg a]
  have hφmono (c : ℝ) : StrictMono (φ c) := by
    apply strictMono_of_hasDerivAt_pos (f' := deriv (φ c))
    · intro h
      obtain ⟨d, _, hd⟩ := hφderiv c h
      rw [hd.deriv]
      exact hd
    · intro h
      obtain ⟨d, hpos, hd⟩ := hφderiv c h
      simpa only [hd.deriv] using hpos
  have hφzero (c : ℝ) : φ c 0 = 0 := applySteps_fixed (hzero c) steps
  have hφshift (c h : ℝ) : φ c (h + 1) = φ c h + 1 := applySteps_add_one (hperiod c) steps h
  have hφdomain (c h : ℝ) (hh : -2 < h) : -2 < φ c h := by
    have h₁ := hφshift c (-1)
    have h₂ := hφshift c (-2)
    norm_num at h₁ h₂
    have heq : φ c (-2) = -2 := by linarith [hφzero c]
    simpa only [heq] using hφmono c hh
  let U : TowerFamily bases := {
    value := fun c h => T.value c (φ c h)
    positive_base := T.positive_base
    analytic := fun c hc h hh =>
      AnalyticAt.comp₂ (T.analytic c hc _ (hφdomain c h hh)) analyticAt_fst
        (analyticAt_applySteps (han c) steps h)
    increasing := by
      intro c hc x hx y hy hxy
      exact T.increasing c hc (hφdomain c x hx) (hφdomain c y hy) (hφmono c hxy)
    positive_slope := by
      intro c hc h hh
      obtain ⟨d, hpos, hd⟩ := hφderiv c h
      have hslope := T.positive_slope c hc _ (hφdomain c h hh)
      have ht := (T.analyticAt_height hc (hφdomain c h hh)).differentiableAt.hasDerivAt
      exact (ht.comp h hd).deriv.symm ▸ mul_pos hslope hpos
    zero := by intro c hc; rw [hφzero, T.zero c hc]
    next := by intro c hc h hh; rw [hφshift, T.next c hc _ (hφdomain c h hh)]
  }
  refine ⟨U, congrArg (T.value b) hvalue, ?_, ?_⟩
  · intro c hc h
    exact congrArg (T.value c) (applySteps_fixed (by simp [bump, baseScale_zero hc]) steps)
  · intro h hh
    exact congrArg (T.value b) (applySteps_fixed
      (by simp [bump, K, trigBump_zero_of_mem 0 _ (List.mem_cons_of_mem 0 hh)]) steps)

private theorem uIcc_subset_open {a c u v : ℝ} (hu : u ∈ Ioo a c) (hv : v ∈ Ioo a c) :
    uIcc u v ⊆ Ioo a c := by
  intro h hh
  change min u v ≤ h ∧ h ≤ max u v at hh
  exact ⟨(lt_min hu.1 hv.1).trans_le hh.1, hh.2.trans_lt (max_lt hu.2 hv.2)⟩

theorem TowerFamily.realize_in_cell {bases : Set ℝ} (T : TowerFamily bases)
    (other : List ℝ) {b : ℝ} (hb : b ∈ bases) (hnot : b ∉ other)
    (n : ℕ) (x : ℕ → ℝ) (hx : ∀ j ≤ n, x j ∈ Icc (0 : ℝ) 1)
    (hinc : ∀ j k, j < k → k ≤ n → x j < x k)
    {i : ℕ} (hi : i < n) {h y : ℝ} (hh : h ∈ Ioo (x i) (x (i + 1)))
    (hy : y ∈ Ioo (T.value b (x i)) (T.value b (x (i + 1)))) :
    ∃ U : TowerFamily bases, U.value b h = y ∧
      (∀ j ≤ n, U.value b (x j) = T.value b (x j)) ∧
      ∀ c ∈ other, ∀ t, U.value c t = T.value c t := by
  have hx₀ := hx i hi.le
  have hx₁ := hx (i + 1) (by omega)
  obtain ⟨v, hv, hyv⟩ := T.exists_height hb (by linarith [hx₀.1]) (hinc i (i + 1) (by omega) (by omega)) hy
  let centers := List.ofFn (fun j : Fin (n + 1) => x j)
  have hcenters : ∀ c ∈ centers, c ∈ Icc (0 : ℝ) 1 := by
    intro c hc
    obtain ⟨j, rfl⟩ := (List.mem_ofFn' _ _).mp hc
    exact hx j (by have := j.isLt; omega)
  obtain ⟨U, hEq, hOther, hFixed⟩ := T.transport other centers hnot hcenters (u := h) (v := v)
    (by
      intro z hz
      have hzCell := uIcc_subset_open hh hv hz
      refine ⟨⟨hx₀.1.trans_lt hzCell.1, hzCell.2.trans_le hx₁.2⟩, ?_⟩
      intro hmem
      obtain ⟨j, hEq⟩ := (List.mem_ofFn' _ _).mp hmem
      change x j = z at hEq
      rw [← hEq] at hzCell
      have hj : (j : ℕ) ≤ n := by have := j.isLt; omega
      by_cases hj' : (j : ℕ) ≤ i
      · have hle : x j ≤ x i := by
          rcases eq_or_lt_of_le hj' with heq | hlt
          · simp [heq]
          · exact (hinc j i hlt hi.le).le
        exact (not_lt_of_ge hle) hzCell.1
      · have hle : x (i + 1) ≤ x j := by
          rcases eq_or_lt_of_le (show i + 1 ≤ (j : ℕ) by omega) with heq | hlt
          · simp [heq]
          · exact (hinc (i + 1) j hlt hj).le
        exact (not_lt_of_ge hle) hzCell.2)
  refine ⟨U, hEq.trans hyv, ?_, hOther⟩
  intro j hj
  exact hFixed _ ((List.mem_ofFn' _ _).mpr ⟨⟨j, by omega⟩, rfl⟩)

/-- A fixed analytic family forces the lower bound on every successful finite
    transcript. The forward and inverse errors are given as graph inequalities,
    so the result also applies when the reconstruction outputs both functions
    as one mutually inverse pair. Other queried bases may be held fixed. -/
theorem exists_analytic_tower_requiring_queries {bases : Set ℝ} (T : TowerFamily bases)
    {b H V : ℝ} (hb : b ∈ bases) (hb₁ : 1 < b) (hH : 0 < H) (hV : 0 < V) :
    ∃ W : TowerFamily bases, ∀ (other : List ℝ), b ∉ other →
      ∀ (n : ℕ) (x : ℕ → ℝ) (P Q : ℝ → ℝ),
        0 < n → x 0 = 0 → x n = 1 →
        (∀ j ≤ n, x j ∈ Icc (0 : ℝ) 1) →
        (∀ j k, j < k → k ≤ n → x j < x k) →
        ContinuousOn P (Icc 0 1) → ContinuousOn Q (Icc 1 b) →
        P 0 = 1 → P 1 = b → Q 1 = 0 → Q b = 1 →
        (∀ U : TowerFamily bases,
          (∀ i ≤ n, U.value b (x i) = W.value b (x i)) →
          (∀ c ∈ other, ∀ h, U.value c h = W.value c h) →
          ∀ h ∈ Icc (0 : ℝ) 1,
            |U.value b h - P h| ≤ V ∧ |h - Q (U.value b h)| ≤ H) →
        gapCost 1 H + gapCost (b - 1) V ≤ n - 1 := by
  have hxgap := gapCost_slack (by norm_num : (0 : ℝ) < 1) hH
  have hygap := gapCost_slack (sub_pos.mpr hb₁) hV
  let δx := (1 - (↑(gapCost 1 H) : ℝ) * H) / 2
  let δy := (b - 1 - (↑(gapCost (b - 1) V) : ℝ) * V) / 2
  have hδx : δx ∈ Ioo (0 : ℝ) 1 := by
    constructor <;> dsimp [δx] <;> linarith [mul_nonneg (Nat.cast_nonneg (gapCost 1 H)) hH.le]
  have hδy : 0 < δy ∧ δy < b - 1 := by
    constructor <;> dsimp [δy] <;>
      linarith [mul_nonneg (Nat.cast_nonneg (gapCost (b - 1) V)) hV.le]
  obtain ⟨v, hv, hval⟩ := T.exists_height hb (by norm_num : (-2 : ℝ) < 0)
    (by norm_num : (0 : ℝ) < 1) (y := b - δy / 2)
    (by rw [T.zero b hb, T.one hb]; constructor <;> linarith [hδy.1, hδy.2])
  obtain ⟨W, hW, _, _⟩ := T.transport [] [] (by simp) (by simp)
    (u := δx) (v := v) (fun z hz => ⟨uIcc_subset_open hδx hv hz, by simp⟩)
  have hcornerValue : b - δy < W.value b δx := by rw [hW, hval]; linarith [hδy.1]
  refine ⟨W, ?_⟩
  intro other hnot n x P Q hn hx₀ hxn hx hinc hP hQ hP₀ hP₁ hQ₀ hQ₁ herror
  let y := fun i => W.value b (x i)
  have hy₀ : y 0 = 1 := by simp [y, hx₀, W.zero b hb]
  have hyn : y n = b := by simp [y, hxn, W.one hb]
  have hy (i : ℕ) (hi : i ≤ n) : y i ∈ Icc 1 b := by
    have hmono := (W.increasing b hb).monotoneOn
    have hxi := hx i hi
    have hdom : x i ∈ Ioi (-2 : ℝ) := by change -2 < x i; linarith [hxi.1]
    constructor
    · have hle := hmono (by norm_num : (0 : ℝ) ∈ Ioi (-2)) hdom hxi.1
      simpa [y, W.zero b hb] using hle
    · have hle := hmono hdom (by norm_num : (1 : ℝ) ∈ Ioi (-2)) hxi.2
      simpa [y, W.one hb] using hle
  have hsub {a c l r : ℝ} (ha : l ≤ a) (hc : c ≤ r) : Icc a c ⊆ Icc l r :=
    fun _ hz => ⟨ha.trans hz.1, hz.2.trans hc⟩
  have hcell (i : ℕ) (hi : i < n) :
      (y (i + 1) - V ≤ P (x i) ∧ P (x (i + 1)) ≤ y i + V) ∧
      (x (i + 1) - H ≤ Q (y i) ∧ Q (y (i + 1)) ≤ x i + H) := by
    have hi' : i + 1 ≤ n := by omega
    have hxi := hx i hi.le
    have hxi' := hx (i + 1) hi'
    have hxa := hinc i (i + 1) (by omega) hi'
    have hya : y i < y (i + 1) := W.increasing b hb
      (by change -2 < x i; linarith [hxi.1])
      (by change -2 < x (i + 1); linarith [hxi'.1]) hxa
    have hPcell := hP.mono (hsub hxi.1 hxi'.2)
    have hQcell := hQ.mono (hsub (hy i hi.le).1 (hy (i + 1) hi').2)
    have hp (s : ℝ) (hs : s ∈ Ioo (x i) (x (i + 1)))
        (t : ℝ) (ht : t ∈ Ioo (y i) (y (i + 1))) :
        |t - P s| ≤ V ∧ |s - Q t| ≤ H := by
      obtain ⟨U, heq, hsame, hother⟩ := W.realize_in_cell other hb hnot n x hx hinc hi hs ht
      have he := herror U hsame hother s (hsub hxi.1 hxi'.2 (Ioo_subset_Icc_self hs))
      simpa only [heq] using he
    exact ⟨relaxed_cell_endpoint_bounds_of_pointwise hxa hya
        (hPcell _ (left_mem_Icc.mpr hxa.le)) (hPcell _ (right_mem_Icc.mpr hxa.le))
        (fun s hs t ht => (hp s hs t ht).1),
      relaxed_cell_endpoint_bounds_of_pointwise hya hxa
        (hQcell _ (left_mem_Icc.mpr hya.le)) (hQcell _ (right_mem_Icc.mpr hya.le))
        (fun t ht s hs => (hp s hs t ht).2)⟩
  have hforward := edge_and_pairs_of_relaxed_bounds n y (fun i => P (x i)) V hn
    (by simp [hx₀, hy₀, hP₀]) (by simp [hxn, hyn, hP₁]) (fun i hi => (hcell i hi).1)
  have hinverse := edge_and_pairs_of_relaxed_bounds n x (fun i => Q (y i)) H hn
    (by simp [hx₀, hy₀, hQ₀]) (by simp [hxn, hyn, hQ₁]) (fun i hi => (hcell i hi).2)
  apply query_lower_bound_of_corner n x (fun i => y i - 1) 1 (b - 1) H V δx δy hδy hH hV
    (by simp [hxn]) (by simp [hy₀]) (by simp [hyn])
  · intro i hi htop
    by_contra! h
    have hiDom : x i ∈ Ioi (-2 : ℝ) := by change -2 < x i; linarith [(hx i hi).1]
    have hdDom : δx ∈ Ioi (-2 : ℝ) := by change -2 < δx; linarith [hδx.1]
    have hlt := W.increasing b hb hdDom hiDom h
    change W.value b (x i) - 1 < b - 1 - δy at htop
    linarith
  · dsimp [δx]; linarith
  · dsimp [δy]; linarith
  · exact hinverse.2.1
  · linarith [hforward.1]
  · exact hinverse.2.2
  · intro i hi
    linarith [hforward.2.2 i hi]

#print axioms TowerFamily.transport
#print axioms TowerFamily.realize_in_cell
#print axioms exists_analytic_tower_requiring_queries

end MixedSampling

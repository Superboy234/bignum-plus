import Mathlib.Analysis.Analytic.Constructions
import Mathlib.Analysis.Analytic.Order
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Topology.Order.Compact
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Finite transport by small height perturbations

The transport lemma starts from a bump with a positive lower bound on the
segment of interest. The other lemmas propagate monotonicity, integer-shift
equivariance, and fixed points through the same finite composition.
-/

namespace MixedSamplingAnalytic

noncomputable def step (bump : ℝ → ℝ) (amplitude h : ℝ) : ℝ :=
  h + amplitude * bump h

noncomputable def applySteps (bump : ℝ → ℝ) : List ℝ → ℝ → ℝ
  | [], h => h
  | amplitude :: previous, h => step bump amplitude (applySteps bump previous h)

theorem step_strictMono {bump slope : ℝ → ℝ} {amplitude bound : ℝ}
    (hderiv : ∀ h, HasDerivAt bump (slope h) h) (hbound : ∀ h, |slope h| ≤ bound)
    (hsmall : |amplitude| * bound < 1) : StrictMono (step bump amplitude) := by
  apply strictMono_of_hasDerivAt_pos (f' := fun h => 1 + amplitude * slope h)
  · intro h
    simpa [step] using (hasDerivAt_id h).add ((hderiv h).const_mul amplitude)
  · intro h
    have hsize : |amplitude * slope h| < 1 := by
      rw [abs_mul]
      exact (mul_le_mul_of_nonneg_left (hbound h) (abs_nonneg amplitude)).trans_lt hsmall
    linarith [(abs_lt.mp hsize).1]

theorem applySteps_strictMono {bump slope : ℝ → ℝ} {bound : ℝ}
    (hderiv : ∀ h, HasDerivAt bump (slope h) h) (hbound : ∀ h, |slope h| ≤ bound)
    (steps : List ℝ) (hsmall : ∀ a ∈ steps, |a| * bound < 1) :
    StrictMono (applySteps bump steps) := by
  induction steps with
  | nil => exact strictMono_id
  | cons a previous ih =>
    have hprevious := ih (fun v hv => hsmall v (List.mem_cons_of_mem a hv))
    have hcurrent := step_strictMono hderiv hbound (hsmall a (by simp))
    exact hcurrent.comp hprevious

theorem applySteps_add_one {bump : ℝ → ℝ} (hperiod : ∀ h, bump (h + 1) = bump h)
    (steps : List ℝ) (h : ℝ) : applySteps bump steps (h + 1) = applySteps bump steps h + 1 := by
  induction steps with
  | nil => rfl
  | cons a previous ih =>
    simp only [applySteps, ih, step, hperiod]
    ring

theorem applySteps_fixed {bump : ℝ → ℝ} {h : ℝ} (hzero : bump h = 0) (steps : List ℝ) :
    applySteps bump steps h = h := by
  induction steps with
  | nil => rfl
  | cons a previous ih => simp [applySteps, step, ih, hzero]

theorem analyticAt_applySteps {bump : ℝ → ℝ → ℝ} {base : ℝ}
    (hbump : ∀ h, AnalyticAt ℝ (fun p : ℝ × ℝ => bump p.1 p.2) (base, h))
    (steps : List ℝ) (h : ℝ) :
    AnalyticAt ℝ (fun p : ℝ × ℝ => applySteps (bump p.1) steps p.2) (base, h) := by
  induction steps with
  | nil =>
    change AnalyticAt ℝ (fun p : ℝ × ℝ => p.2) (base, h)
    exact analyticAt_snd
  | cons a previous ih =>
    let prev := fun p : ℝ × ℝ => applySteps (bump p.1) previous p.2
    have hfst : AnalyticAt ℝ (fun p : ℝ × ℝ => p.1) (base, h) := analyticAt_fst
    have hcomp : AnalyticAt ℝ (fun p : ℝ × ℝ => bump p.1 (prev p)) (base, h) :=
      AnalyticAt.comp₂ (hbump (prev (base, h))) hfst ih
    have ha : AnalyticAt ℝ (fun _ : ℝ × ℝ => a) (base, h) := by fun_prop
    exact ih.add (ha.mul hcomp)

theorem exists_applySteps_eq {bump : ℝ → ℝ} {x y lower amplitudeLimit : ℝ}
    (hlower : 0 < lower) (hlimit : 0 < amplitudeLimit)
    (hbound : ∀ h ∈ Set.uIcc x y, lower ≤ bump h) :
    ∃ steps : List ℝ, (∀ a ∈ steps, |a| < amplitudeLimit) ∧ applySteps bump steps x = y := by
  obtain ⟨n, hn⟩ := exists_nat_gt (max 0 (|y - x| / (amplitudeLimit * lower)))
  have hnreal : 0 < (n : ℝ) := (le_max_left _ _).trans_lt hn
  have hscale : 0 < amplitudeLimit * lower := mul_pos hlimit hlower
  have hincrement : |(y - x) / n| < amplitudeLimit * lower := by
    rw [abs_div, abs_of_pos hnreal, div_lt_iff₀ hnreal]
    have hs := (div_lt_iff₀ hscale).mp ((le_max_right _ _).trans_lt hn)
    rwa [mul_comm]
  let node (i : ℕ) : ℝ := x + (i : ℝ) / n * (y - x)
  have hnode (i : ℕ) (hi : i ≤ n) : node i ∈ Set.uIcc x y := by
    have hiReal : (i : ℝ) ≤ n := by exact_mod_cast hi
    have ht₀ : 0 ≤ (i : ℝ) / n := by positivity
    have ht₁ : (i : ℝ) / n ≤ 1 := (div_le_one hnreal).mpr hiReal
    have hx : min x y ≤ x := min_le_left ..
    have hy : min x y ≤ y := min_le_right ..
    have hx' : x ≤ max x y := le_max_left ..
    have hy' : y ≤ max x y := le_max_right ..
    have hn₁ : 0 ≤ 1 - (i : ℝ) / n := sub_nonneg.mpr ht₁
    constructor
    · dsimp [node]
      nlinarith [mul_nonneg hn₁ (sub_nonneg.mpr hx), mul_nonneg ht₀ (sub_nonneg.mpr hy)]
    · dsimp [node]
      nlinarith [mul_nonneg hn₁ (sub_nonneg.mpr hx'), mul_nonneg ht₀ (sub_nonneg.mpr hy')]
  have hsteps (i : ℕ) (hi : i ≤ n) :
      ∃ steps : List ℝ, (∀ a ∈ steps, |a| < amplitudeLimit) ∧
        applySteps bump steps x = node i := by
    induction i with
    | zero => exact ⟨[], by simp, by simp [applySteps, node]⟩
    | succ i ih =>
      have hi' : i ≤ n := Nat.le_of_succ_le hi
      obtain ⟨previous, hprevious, hvalue⟩ := ih hi'
      have hb := hbound (node i) (hnode i hi')
      have hbpos : 0 < bump (node i) := hlower.trans_le hb
      let a := ((y - x) / n) / bump (node i)
      have ha : |a| < amplitudeLimit := by
        dsimp [a]
        rw [abs_div, abs_of_pos hbpos, div_lt_iff₀ hbpos]
        exact hincrement.trans_le (mul_le_mul_of_nonneg_left hb hlimit.le)
      refine ⟨a :: previous, ?_, ?_⟩
      · intro v hv
        rcases List.mem_cons.mp hv with rfl | hv
        · exact ha
        · exact hprevious v hv
      · simp only [applySteps, hvalue, step, a, div_mul_cancel₀ _ hbpos.ne']
        simp only [node, Nat.cast_succ]
        ring
  obtain ⟨steps, hsmall, hvalue⟩ := hsteps n le_rfl
  refine ⟨steps, hsmall, hvalue.trans ?_⟩
  simp [node, hnreal.ne']

theorem exists_applySteps_eq_of_pos {bump : ℝ → ℝ} {x y amplitudeLimit : ℝ}
    (hlimit : 0 < amplitudeLimit) (hcont : ContinuousOn bump (Set.uIcc x y))
    (hpos : ∀ h ∈ Set.uIcc x y, 0 < bump h) :
    ∃ steps : List ℝ, (∀ a ∈ steps, |a| < amplitudeLimit) ∧ applySteps bump steps x = y := by
  obtain ⟨minimizer, hmem, hmin⟩ := isCompact_uIcc.exists_isMinOn Set.nonempty_uIcc hcont
  exact exists_applySteps_eq (hpos minimizer hmem) hlimit hmin

theorem applySteps_sub_eq_baseFactor {bump : ℝ → ℝ → ℝ} {factor : ℝ → ℝ}
    {residual : ℝ → ℝ → ℝ} (hfactor : ∀ b h, bump b h = factor b * residual b h)
    {base : ℝ}
    (hresidual : ∀ h, AnalyticAt ℝ (fun p : ℝ × ℝ => residual p.1 p.2) (base, h))
    (hbump : ∀ h, AnalyticAt ℝ (fun p : ℝ × ℝ => bump p.1 p.2) (base, h))
    (steps : List ℝ) : ∃ remainder : ℝ → ℝ → ℝ,
      (∀ h, AnalyticAt ℝ (fun p : ℝ × ℝ => remainder p.1 p.2) (base, h)) ∧
      ∀ b h, applySteps (bump b) steps h - h = factor b * remainder b h := by
  induction steps with
  | nil =>
    refine ⟨fun _ _ => 0, ?_, by simp [applySteps]⟩
    intro h
    fun_prop
  | cons a previous ih =>
    obtain ⟨remainder, hremAnalytic, hrem⟩ := ih
    refine ⟨fun b h => remainder b h + a * residual b (applySteps (bump b) previous h), ?_, ?_⟩
    · intro h
      have hfst : AnalyticAt ℝ (fun p : ℝ × ℝ => p.1) (base, h) := analyticAt_fst
      have hprevious := analyticAt_applySteps hbump previous h
      have hcomp : AnalyticAt ℝ (fun p : ℝ × ℝ =>
          residual p.1 (applySteps (bump p.1) previous p.2)) (base, h) :=
        AnalyticAt.comp₂ (hresidual _) hfst hprevious
      have hremAt := hremAnalytic h
      fun_prop
    · intro b h
      change applySteps (bump b) previous h + a * bump b (applySteps (bump b) previous h) - h = _
      rw [hfactor, add_sub_right_comm, hrem]
      ring

theorem applySteps_sub_eq_heightFactor {bump residual : ℝ → ℝ → ℝ}
    (center : ℝ) (order : ℕ)
    (hfactor : ∀ b h, bump b h = (h - center) ^ (order + 1) * residual b h)
    {base : ℝ}
    (hresidual : ∀ h, AnalyticAt ℝ (fun p : ℝ × ℝ => residual p.1 p.2) (base, h))
    (hbump : ∀ h, AnalyticAt ℝ (fun p : ℝ × ℝ => bump p.1 p.2) (base, h))
    (steps : List ℝ) : ∃ remainder : ℝ → ℝ → ℝ,
      (∀ h, AnalyticAt ℝ (fun p : ℝ × ℝ => remainder p.1 p.2) (base, h)) ∧
      ∀ b h, applySteps (bump b) steps h - h = (h - center) ^ (order + 1) * remainder b h := by
  induction steps with
  | nil =>
    refine ⟨fun _ _ => 0, ?_, by simp [applySteps]⟩
    intro h
    fun_prop
  | cons a previous ih =>
    obtain ⟨remainder, hremAnalytic, hrem⟩ := ih
    refine ⟨fun b h => remainder b h + a * (1 + (h - center) ^ order * remainder b h) ^
      (order + 1) * residual b (applySteps (bump b) previous h), ?_, ?_⟩
    · intro h
      have hfst : AnalyticAt ℝ (fun p : ℝ × ℝ => p.1) (base, h) := analyticAt_fst
      have hsnd : AnalyticAt ℝ (fun p : ℝ × ℝ => p.2) (base, h) := analyticAt_snd
      have hprevious := analyticAt_applySteps hbump previous h
      have hcomp : AnalyticAt ℝ (fun p : ℝ × ℝ =>
          residual p.1 (applySteps (bump p.1) previous p.2)) (base, h) :=
        AnalyticAt.comp₂ (hresidual _) hfst hprevious
      have hremAt := hremAnalytic h
      fun_prop
    · intro b h
      let prev := applySteps (bump b) previous h
      have hprev : prev - center = (h - center) * (1 + (h - center) ^ order * remainder b h) := by
        calc
          prev - center = (prev - h) + (h - center) := by ring
          _ = _ := by rw [show prev - h = _ from hrem b h, pow_succ]; ring
      change prev + a * bump b prev - h = _
      rw [hfactor, add_sub_right_comm, show prev - h = _ from hrem b h, hprev, mul_pow]
      ring

theorem applySteps_preserves_recurrence {bump tower : ℝ → ℝ} {next : ℝ → ℝ}
    (hperiod : ∀ h, bump (h + 1) = bump h) (htower : ∀ h, tower (h + 1) = next (tower h))
    (steps : List ℝ) (h : ℝ) :
    tower (applySteps bump steps (h + 1)) = next (tower (applySteps bump steps h)) := by
  rw [applySteps_add_one hperiod, htower]

noncomputable def trigBump (order : ℕ) : List ℝ → ℝ → ℝ
  | [], _ => 1
  | center :: centers, h => Real.sin (Real.pi * (h - center)) ^ (2 * (order + 1)) *
      trigBump order centers h

theorem trigBump_add_one (order : ℕ) (centers : List ℝ) (h : ℝ) :
    trigBump order centers (h + 1) = trigBump order centers h := by
  induction centers with
  | nil => rfl
  | cons center centers ih =>
    simp only [trigBump, ih]
    rw [show Real.pi * (h + 1 - center) = Real.pi * (h - center) + Real.pi by ring,
      Real.sin_add_pi]
    rw [pow_mul, pow_mul]
    ring

theorem analyticAt_trigBump (order : ℕ) (centers : List ℝ) (h : ℝ) :
    AnalyticAt ℝ (trigBump order centers) h := by
  induction centers with
  | nil =>
    change AnalyticAt ℝ (fun _ : ℝ => 1) h
    exact analyticAt_const
  | cons center centers ih =>
    have harg : AnalyticAt ℝ (fun x => Real.pi * (x - center)) h := by fun_prop
    have hsin : AnalyticAt ℝ (fun x => Real.sin (Real.pi * (x - center))) h :=
      Real.analyticAt_sin.comp harg
    exact (hsin.pow _).mul ih

theorem trigBump_pos (order : ℕ) (centers : List ℝ) (h : ℝ)
    (hoff : ∀ center ∈ centers, ∀ n : ℤ, h - center ≠ n) :
    0 < trigBump order centers h := by
  induction centers with
  | nil => exact zero_lt_one
  | cons center centers ih =>
    have hs : Real.sin (Real.pi * (h - center)) ≠ 0 := by
      intro hz
      obtain ⟨n, hn⟩ := Real.sin_eq_zero_iff.mp hz
      apply hoff center (by simp) n
      apply mul_left_cancel₀ Real.pi_ne_zero
      simpa [mul_comm] using hn.symm
    have hp : 0 < Real.sin (Real.pi * (h - center)) ^ (2 * (order + 1)) := by
      rw [pow_mul]
      exact pow_pos (sq_pos_of_ne_zero hs) _
    exact mul_pos hp (ih fun c hc => hoff c (List.mem_cons_of_mem center hc))

theorem trigBump_zero_of_mem (order : ℕ) (centers : List ℝ) {h : ℝ}
    (hmem : h ∈ centers) : trigBump order centers h = 0 := by
  induction centers with
  | nil => simp at hmem
  | cons center centers ih =>
    rcases List.mem_cons.mp hmem with rfl | hmem
    · have hn : 2 * (order + 1) ≠ 0 := by positivity
      simp [trigBump, hn]
    · simp [trigBump, ih hmem]

theorem trigBump_pos_in_gap (order : ℕ) (centers : List ℝ) {h : ℝ}
    (hunit : h ∈ Set.Ioo (0 : ℝ) 1) (hcenters : ∀ c ∈ centers, c ∈ Set.Icc (0 : ℝ) 1)
    (hmem : h ∉ centers) : 0 < trigBump order centers h := by
  apply trigBump_pos
  intro c hc n hn
  have hcunit := hcenters c hc
  have hnloReal : (-1 : ℝ) < n := by rw [← hn]; linarith [hunit.1, hcunit.2]
  have hnhiReal : (n : ℝ) < 1 := by rw [← hn]; linarith [hunit.2, hcunit.1]
  have hnlo : -1 < n := by exact_mod_cast hnloReal
  have hnhi : n < 1 := by exact_mod_cast hnhiReal
  have hnzero : n = 0 := by omega
  have hEq : h = c := by simpa [hnzero, sub_eq_zero] using hn
  exact hmem (hEq ▸ hc)

theorem exists_analytic_sin_quotient :
    ∃ quotient : ℝ → ℝ, (∀ x, AnalyticAt ℝ quotient x) ∧
      ∀ x, Real.sin x = x * quotient x := by
  obtain ⟨quotient, hzero, hfactor⟩ :=
    (Real.analyticAt_sin (x := (0 : ℝ))).exists_eq_sum_add_pow_mul 1
  have hsin (x : ℝ) : Real.sin x = x * quotient x := by
    simpa [smul_eq_mul] using hfactor x
  refine ⟨quotient, ?_, hsin⟩
  intro x
  by_cases hx : x = 0
  · simpa [hx] using hzero
  · have hdiv : AnalyticAt ℝ (fun t : ℝ => Real.sin t / t) x :=
      Real.analyticAt_sin.div analyticAt_id hx
    apply hdiv.congr
    filter_upwards [isOpen_ne.mem_nhds hx] with t ht
    rw [hsin, mul_comm, mul_div_cancel_right₀ _ ht]

theorem trigBump_height_factor (order : ℕ) (centers : List ℝ) {center : ℝ}
    (hmem : center ∈ centers) :
    ∃ quotient : ℝ → ℝ, (∀ h, AnalyticAt ℝ quotient h) ∧
      ∀ h, trigBump order centers h = (h - center) ^ (2 * (order + 1)) * quotient h := by
  induction centers with
  | nil => simp at hmem
  | cons c centers ih =>
    rcases List.mem_cons.mp hmem with rfl | hmem
    · obtain ⟨sineQuotient, hq, hsin⟩ := exists_analytic_sin_quotient
      refine ⟨fun h => (Real.pi * sineQuotient (Real.pi * (h - center))) ^ (2 * (order + 1)) *
        trigBump order centers h, ?_, ?_⟩
      · intro h
        have harg : AnalyticAt ℝ (fun x : ℝ => Real.pi * (x - center)) h := by fun_prop
        have hcomp : AnalyticAt ℝ (fun x : ℝ => sineQuotient (Real.pi * (x - center))) h :=
          (hq _).comp harg
        have hrest := analyticAt_trigBump order centers h
        fun_prop
      · intro h
        simp only [trigBump, hsin]
        rw [show Real.pi * (h - center) * sineQuotient (Real.pi * (h - center)) =
          (h - center) * (Real.pi * sineQuotient (Real.pi * (h - center))) by ring, mul_pow]
        ring
    · obtain ⟨quotient, hq, hfactor⟩ := ih hmem
      refine ⟨fun h => Real.sin (Real.pi * (h - c)) ^ (2 * (order + 1)) * quotient h, ?_, ?_⟩
      · intro h
        have harg : AnalyticAt ℝ (fun x : ℝ => Real.pi * (x - c)) h := by fun_prop
        have hsin : AnalyticAt ℝ (fun x : ℝ => Real.sin (Real.pi * (x - c))) h :=
          Real.analyticAt_sin.comp harg
        exact (hsin.pow _).mul (hq h)
      · intro h
        simp only [trigBump, hfactor]
        ring

#print axioms exists_applySteps_eq_of_pos
#print axioms applySteps_strictMono
#print axioms analyticAt_applySteps
#print axioms applySteps_sub_eq_baseFactor
#print axioms applySteps_sub_eq_heightFactor
#print axioms applySteps_preserves_recurrence
#print axioms trigBump_add_one
#print axioms analyticAt_trigBump
#print axioms trigBump_pos_in_gap
#print axioms trigBump_height_factor

end MixedSamplingAnalytic

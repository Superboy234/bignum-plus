import MixedSamplingPotential

/-!
# The adversarial query bound for mixed sampling

The cells of a transcript are recorded by their two positive side lengths.
A forward query fixes the horizontal split and an inverse query fixes the
vertical split. Each possible interior response on the other axis has a
continuation in the strategy. A redundant query costs time without splitting
a cell. Success requires both coordinate meshes to meet their tolerances.
-/

namespace MixedSampling

structure Cell where
  width : ℝ
  height : ℝ
  width_pos : 0 < width
  height_pos : 0 < height

def Cell.split (c : Cell) (x y : ℝ)
    (hx : 0 < x) (hx' : x < c.width)
    (hy : 0 < y) (hy' : y < c.height) : List Cell :=
  [⟨x, y, hx, hy⟩, ⟨c.width - x, c.height - y, sub_pos.mpr hx', sub_pos.mpr hy'⟩]

noncomputable def widthCost (tolerance : ℝ) (cells : List Cell) : ℕ :=
  (cells.map (fun c => gapCost c.width tolerance)).sum

noncomputable def heightCost (tolerance : ℝ) (cells : List Cell) : ℕ :=
  (cells.map (fun c => gapCost c.height tolerance)).sum

theorem widthCost_zero_iff {tolerance : ℝ} (htol : 0 < tolerance) (cells : List Cell) :
    widthCost tolerance cells = 0 ↔ ∀ c ∈ cells, c.width ≤ tolerance := by
  induction cells with
  | nil => simp [widthCost]
  | cons c cells ih =>
    change gapCost c.width tolerance + widthCost tolerance cells = 0 ↔ _
    simp [Nat.add_eq_zero_iff, gapCost_eq_zero_iff c.width_pos htol, ih]

theorem heightCost_zero_iff {tolerance : ℝ} (htol : 0 < tolerance) (cells : List Cell) :
    heightCost tolerance cells = 0 ↔ ∀ c ∈ cells, c.height ≤ tolerance := by
  induction cells with
  | nil => simp [heightCost]
  | cons c cells ih =>
    change gapCost c.height tolerance + heightCost tolerance cells = 0 ↔ _
    simp [Nat.add_eq_zero_iff, gapCost_eq_zero_iff c.height_pos htol, ih]

private theorem forward_response {horizontal vertical : ℝ} (hh : 0 < horizontal)
    (hv : 0 < vertical) (before after : List Cell) (c : Cell) {x : ℝ}
    (hx : 0 < x) (hx' : x < c.width) :
    ∃ (y : ℝ) (hy : 0 < y) (hy' : y < c.height),
      widthCost horizontal (before ++ c :: after) ≤
        widthCost horizontal (before ++ c.split x y hx hx' hy hy' ++ after) + 1 ∧
      heightCost vertical (before ++ c :: after) =
        heightCost vertical (before ++ c.split x y hx hx' hy hy' ++ after) := by
  obtain ⟨y, hy, hy', hpreserve⟩ := exists_gapCost_preserving_split c.height_pos hv
  refine ⟨y, hy, hy', ?_, ?_⟩
  · have hsplit := gapCost_split_le hx (sub_pos.mpr hx') hh
    rw [show x + (c.width - x) = c.width by abel] at hsplit
    simp [widthCost, Cell.split]
    omega
  · simp [heightCost, Cell.split]
    omega

private theorem inverse_response {horizontal vertical : ℝ} (hh : 0 < horizontal)
    (hv : 0 < vertical) (before after : List Cell) (c : Cell) {y : ℝ}
    (hy : 0 < y) (hy' : y < c.height) :
    ∃ (x : ℝ) (hx : 0 < x) (hx' : x < c.width),
      widthCost horizontal (before ++ c :: after) =
        widthCost horizontal (before ++ c.split x y hx hx' hy hy' ++ after) ∧
      heightCost vertical (before ++ c :: after) ≤
        heightCost vertical (before ++ c.split x y hx hx' hy hy' ++ after) + 1 := by
  obtain ⟨x, hx, hx', hpreserve⟩ := exists_gapCost_preserving_split c.width_pos hh
  refine ⟨x, hx, hx', ?_, ?_⟩
  · simp [widthCost, Cell.split]
    omega
  · have hsplit := gapCost_split_le hy (sub_pos.mpr hy') hv
    rw [show y + (c.height - y) = c.height by abel] at hsplit
    simp [heightCost, Cell.split]
    omega

inductive Strategy (horizontal vertical : ℝ) : List Cell → Type
  | stop (cells : List Cell)
      (width_ok : ∀ c ∈ cells, c.width ≤ horizontal)
      (height_ok : ∀ c ∈ cells, c.height ≤ vertical) : Strategy horizontal vertical cells
  | forward (before after : List Cell) (c : Cell) (x : ℝ)
      (hx : 0 < x) (hx' : x < c.width)
      (next : (y : ℝ) → (hy : 0 < y) → (hy' : y < c.height) →
        Strategy horizontal vertical (before ++ c.split x y hx hx' hy hy' ++ after)) :
      Strategy horizontal vertical (before ++ c :: after)
  | inverse (before after : List Cell) (c : Cell) (y : ℝ)
      (hy : 0 < y) (hy' : y < c.height)
      (next : (x : ℝ) → (hx : 0 < x) → (hx' : x < c.width) →
        Strategy horizontal vertical (before ++ c.split x y hx hx' hy hy' ++ after)) :
      Strategy horizontal vertical (before ++ c :: after)
  | redundant {cells : List Cell} (next : Strategy horizontal vertical cells) :
      Strategy horizontal vertical cells

/-- Counts of the three query types on one branch of the strategy. -/
def Strategy.HasCounts {horizontal vertical : ℝ} {cells : List Cell}
    (strategy : Strategy horizontal vertical cells) (f i r : ℕ) : Prop :=
  match strategy with
  | .stop _ _ _ => f = 0 ∧ i = 0 ∧ r = 0
  | .forward _ _ _ _ _ _ next =>
      ∃ y hy hy' f', f = f' + 1 ∧ (next y hy hy').HasCounts f' i r
  | .inverse _ _ _ _ _ _ next =>
      ∃ x hx hx' i', i = i' + 1 ∧ (next x hx hx').HasCounts f i' r
  | .redundant next => ∃ r', r = r' + 1 ∧ next.HasCounts f i r'

theorem Strategy.exists_adversarial_counts {horizontal vertical : ℝ}
    (hh : 0 < horizontal) (hv : 0 < vertical) {cells : List Cell}
    (strategy : Strategy horizontal vertical cells) :
    ∃ f i r, strategy.HasCounts f i r ∧ widthCost horizontal cells ≤ f ∧
      heightCost vertical cells ≤ i := by
  induction strategy with
  | stop cells hw ht =>
    refine ⟨0, 0, 0, by simp [Strategy.HasCounts], ?_, ?_⟩
    · exact le_of_eq ((widthCost_zero_iff hh cells).mpr hw)
    · exact le_of_eq ((heightCost_zero_iff hv cells).mpr ht)
  | forward before after c x hx hx' next ih =>
    obtain ⟨y, hy, hy', hw, ht⟩ := forward_response hh hv before after c hx hx'
    obtain ⟨f, i, r, hcounts, hfw, hit⟩ := ih y hy hy'
    refine ⟨f + 1, i, r, ⟨y, hy, hy', f, rfl, hcounts⟩, ?_, ?_⟩
    · exact hw.trans (Nat.add_le_add_right hfw 1)
    · exact ht.le.trans hit
  | inverse before after c y hy hy' next ih =>
    obtain ⟨x, hx, hx', hw, ht⟩ := inverse_response hh hv before after c hy hy'
    obtain ⟨f, i, r, hcounts, hfw, hit⟩ := ih x hx hx'
    refine ⟨f, i + 1, r, ⟨x, hx, hx', i, rfl, hcounts⟩, ?_, ?_⟩
    · exact hw.le.trans hfw
    · exact ht.trans (Nat.add_le_add_right hit 1)
  | redundant next ih =>
    obtain ⟨f, i, r, hcounts, hfw, hit⟩ := ih
    exact ⟨f, i, r + 1, ⟨r, rfl, hcounts⟩, hfw, hit⟩

theorem Strategy.initial_cell_lower_bound {horizontal vertical : ℝ}
    (hh : 0 < horizontal) (hv : 0 < vertical) (c : Cell)
    (strategy : Strategy horizontal vertical [c]) :
    ∃ f i r, strategy.HasCounts f i r ∧
      ⌈c.width / horizontal⌉₊ - 1 ≤ f ∧ ⌈c.height / vertical⌉₊ - 1 ≤ i ∧
      (⌈c.width / horizontal⌉₊ - 1) + (⌈c.height / vertical⌉₊ - 1) ≤ f + i + r := by
  obtain ⟨f, i, r, hcounts, hfw, hit⟩ := strategy.exists_adversarial_counts hh hv
  simp only [widthCost, heightCost, gapCost, List.map_cons, List.map_nil,
    List.sum_cons, List.sum_nil, Nat.add_zero] at hfw hit
  exact ⟨f, i, r, hcounts, hfw, hit, by omega⟩

#print axioms widthCost_zero_iff
#print axioms heightCost_zero_iff
#print axioms Strategy.initial_cell_lower_bound

end MixedSampling

"""Layered real arithmetic, tetration and super-logarithms."""

from ._constants import BNConfig, BNState
from ._core import BigNum
from ._crossing import tower_crossing_height_bounds
from ._natural import slog_e, tetrate_e
from ._regular import RegularTetration
from ._sampling import (
    TetrationSegment,
    recover_tetration_segment,
    recover_tetration_segment_intervals,
    sample_tetration_segment,
    sample_tetration_segment_intervals,
    tetration_query_budget,
)

BigNum.__module__ = __name__
BNConfig.__module__ = __name__
BNState.__module__ = __name__

__all__ = [
    "BigNum", "BNConfig", "BNState", "RegularTetration",
    "slog_e", "tetrate_e", "tower_crossing_height_bounds",
    "TetrationSegment", "recover_tetration_segment", "sample_tetration_segment",
    "recover_tetration_segment_intervals", "sample_tetration_segment_intervals",
    "tetration_query_budget",
]

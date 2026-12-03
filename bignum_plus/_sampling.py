"""Certified two-way recovery of a monotone fundamental tetration segment."""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from decimal import Decimal
from fractions import Fraction
from itertools import zip_longest
from math import ceil, isfinite
from typing import TypeVar


_Rational = Fraction | Decimal | int | str
_Point = tuple[Fraction, Fraction]
_Interval = tuple[_Rational, _Rational]
_IntervalSample = tuple[_Rational, _Rational, _Rational]
_Bounds = dict[Fraction, tuple[Fraction, Fraction]]
_Scalar = TypeVar("_Scalar", Fraction, float)


def _rational(value: _Rational, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (Fraction, Decimal, int, str)):
        raise TypeError(f"{name} must be a Fraction, Decimal, int or rational string")
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite rational") from exc


def _parameters(
    base: _Rational, height_tolerance: _Rational, value_tolerance: _Rational,
) -> tuple[Fraction, Fraction, Fraction]:
    b = _rational(base, "base")
    h = _rational(height_tolerance, "height_tolerance")
    v = _rational(value_tolerance, "value_tolerance")
    if b <= 1 or h <= 0 or v <= 0:
        raise ValueError("base must exceed 1 and both tolerances must be positive")
    return b, h, v


@dataclass(frozen=True, slots=True)
class TetrationSegment:
    """Strictly increasing rational polygon on the fundamental height interval."""

    heights: tuple[Fraction, ...]
    values: tuple[Fraction, ...]
    _float_knots: tuple[tuple[float, ...], tuple[float, ...]] | None = field(
        default=None, init=False, repr=False, compare=False,
    )

    def __post_init__(self) -> None:
        if not isinstance(self.heights, tuple) or not isinstance(self.values, tuple):
            raise TypeError("segment coordinates must be tuples of Fraction")
        if any(not isinstance(x, Fraction) for x in self.heights + self.values):
            raise TypeError("segment coordinates must be tuples of Fraction")
        if (len(self.heights) != len(self.values) or len(self.heights) < 2
                or self.heights[0] != 0 or self.heights[-1] != 1 or self.values[0] != 1
                or any(a >= b for a, b in zip(self.heights, self.heights[1:]))
                or any(a >= b for a, b in zip(self.values, self.values[1:]))):
            raise ValueError("segment coordinates must increase from (0, 1) to (1, base)")

    def tetrate(self, height: _Rational) -> Fraction:
        """Evaluate the polygon at a height in [0, 1]."""
        return self._evaluate(self.heights, self.values, _rational(height, "height"))

    def slog(self, value: _Rational) -> Fraction:
        """Evaluate the exact inverse polygon at a value in [1, base]."""
        return self._evaluate(self.values, self.heights, _rational(value, "value"))

    def __getstate__(self) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
        return self.heights, self.values

    def __setstate__(self, state: tuple[tuple[Fraction, ...], tuple[Fraction, ...]]) -> None:
        heights, values = state
        object.__setattr__(self, "heights", heights)
        object.__setattr__(self, "values", values)
        object.__setattr__(self, "_float_knots", None)
        self.__post_init__()

    def _binary64(self) -> tuple[tuple[float, ...], tuple[float, ...]]:
        if self._float_knots is None:
            try:
                xs, ys = tuple(map(float, self.heights)), tuple(map(float, self.values))
            except OverflowError as exc:
                raise ValueError("segment exceeds binary64 range") from exc
            if not isfinite(ys[-1]) or any(a >= b for a, b in zip(xs, xs[1:])) or any(
                a >= b for a, b in zip(ys, ys[1:])
            ):
                raise ValueError("segment knots must stay strictly increasing in binary64")
            object.__setattr__(self, "_float_knots", (xs, ys))
        return self._float_knots

    @staticmethod
    def _evaluate(
        xs: tuple[_Scalar, ...], ys: tuple[_Scalar, ...], x: _Scalar, *, origin: _Scalar = 0,
    ) -> _Scalar:
        if not xs[0] <= x <= xs[-1]:
            raise ValueError("argument is outside the segment")
        right = bisect_left(xs, x)
        if xs[right] == x:
            return ys[right] - origin
        left = right - 1
        if origin and x - xs[left] > xs[right] - x:
            return (ys[right] - origin) - (xs[right] - x) / (xs[right] - xs[left]) * (ys[right] - ys[left])
        return (ys[left] - origin) + (x - xs[left]) / (xs[right] - xs[left]) * (ys[right] - ys[left])


def tetration_query_budget(
    base: _Rational, *, height_tolerance: _Rational, value_tolerance: _Rational,
) -> int:
    """Return the mixed-query budget for a monotone segment with known endpoints.

    This is the exact minimax count for the subcritical real-analytic family
    in PRECISION_ROADMAP.md. The budget is also a valid upper bound whenever
    the input segment is continuous and strictly increasing.
    """
    b, h, v = _parameters(base, height_tolerance, value_tolerance)
    return ceil(1 / h) + ceil((b - 1) / v) - 2


def _recover(
    knots: list[_Point], base: Fraction, h: Fraction, v: Fraction,
) -> TetrationSegment | None:
    zero, one = Fraction(0), Fraction(1)
    limits = {zero: (one, one), one: (base, base)}

    def constrain(x: Fraction, lower: Fraction = one, upper: Fraction = base) -> None:
        if zero <= x <= one:
            old_lower, old_upper = limits.get(x, (one, base))
            limits[x] = max(lower, old_lower), min(upper, old_upper)

    for (x, y), (next_x, next_y) in zip(knots, knots[1:]):
        # The last two inequalities are the inverse error bounds written in
        # forward coordinates, so the same polygon satisfies both directions.
        constrain(x, lower=next_y - v)
        constrain(next_x, upper=y + v)
        constrain(x + h, lower=next_y)
        constrain(next_x - h, upper=y)

    return _polygon(limits, base)


def _polygon(limits: _Bounds, base: Fraction) -> TetrationSegment | None:
    xs = tuple(sorted(limits))
    values = _strict_values([limits[x] for x in xs], base - 1)
    return None if values is None else TetrationSegment(xs, values)


def _strict_values(
    bounds: list[tuple[Fraction, Fraction]], span: Fraction,
) -> tuple[Fraction, ...] | None:
    prefix_lower = bounds[0][0]
    slack = span
    for index, (lower, upper) in enumerate(bounds):
        if lower > upper or (index and prefix_lower >= upper):
            return None
        if index:
            slack = min(slack, upper - prefix_lower)
        prefix_lower = max(prefix_lower, lower)

    # Subtract the required separation, take a nondecreasing prefix maximum,
    # then restore the separation to get strictly increasing values.
    spacing = slack / (len(bounds) - 1)
    values = []
    envelope = bounds[0][0]
    for index, (lower, _) in enumerate(bounds):
        offset = index * spacing
        envelope = max(envelope, lower - offset)
        values.append(envelope + offset)
    return tuple(values)


def recover_tetration_segment(
    base: _Rational,
    samples: Iterable[tuple[_Rational, _Rational]],
    *,
    height_tolerance: _Rational,
    value_tolerance: _Rational,
) -> TetrationSegment | None:
    """Recover a forward/inverse pair certified by exact (height, value) samples.

    Endpoints are implicit. Return None when the samples alone cannot certify
    a single strictly increasing polygon for both uniform error bounds.
    """
    b, h, v = _parameters(base, height_tolerance, value_tolerance)
    points = {(Fraction(0), Fraction(1)), (Fraction(1), b)}
    for height, value in samples:
        x, y = _rational(height, "sample height"), _rational(value, "sample value")
        if not (0 <= x <= 1 and 1 <= y <= b):
            raise ValueError("sample is outside the fundamental segment")
        points.add((x, y))
    knots = sorted(points)
    if any(x >= nx or y >= ny for (x, y), (nx, ny) in zip(knots, knots[1:])):
        raise ValueError("sample points must lie on a strictly increasing graph")
    return _recover(knots, b, h, v)


def sample_tetration_segment(
    base: _Rational,
    tetrate: Callable[[Fraction], _Rational],
    slog: Callable[[Fraction], _Rational],
    *,
    height_tolerance: _Rational,
    value_tolerance: _Rational,
) -> TetrationSegment:
    """Sample two exact evaluators on mixed grids, stopping as soon as certified."""
    b, h, v = _parameters(base, height_tolerance, value_tolerance)
    knots = [(Fraction(0), Fraction(1)), (Fraction(1), b)]
    known_heights = {x for x, _ in knots}
    known_values = {y for _, y in knots}
    nx, ny = ceil(1 / h), ceil((b - 1) / v)
    min_knots = max(nx, ny) + 1  # One-axis span bound, including both endpoints.

    def insert(x: Fraction, y: Fraction) -> TetrationSegment | None:
        if not 0 < x < 1 or x in known_heights:
            raise ValueError("evaluators disagree with the known strictly increasing graph")
        index = bisect_left(knots, x, key=lambda point: point[0])
        if not knots[index - 1][1] < y < knots[index][1]:
            raise ValueError("evaluators disagree with the known strictly increasing graph")
        knots.insert(index, (x, y))
        known_heights.add(x)
        known_values.add(y)
        return _recover(knots, b, h, v) if len(knots) >= min_knots else None

    if nx == ny == 1:
        return TetrationSegment((Fraction(0), Fraction(1)), (Fraction(1), b))
    heights = (Fraction(i, nx) for i in range(1, nx))
    values = (1 + (b - 1) * i / ny for i in range(1, ny))
    for x, y in zip_longest(heights, values):
        if x is not None and x not in known_heights:
            result = insert(x, _rational(tetrate(x), "tetrate result"))
            if result is not None:
                return result
        if y is not None and y not in known_values:
            result = insert(_rational(slog(y), "slog result"), y)
            if result is not None:
                return result
    raise RuntimeError("the completed grids did not certify recovery")


def _read_intervals(
    samples: Iterable[_IntervalSample], xmin: Fraction, xmax: Fraction,
    ymin: Fraction, ymax: Fraction,
) -> list[tuple[Fraction, Fraction, Fraction]]:
    result = []
    for argument, lower, upper in samples:
        x = _rational(argument, "sample argument")
        lo = max(ymin, _rational(lower, "sample lower bound"))
        hi = min(ymax, _rational(upper, "sample upper bound"))
        if not xmin <= x <= xmax or lo > hi:
            raise ValueError("sample interval is inconsistent with the segment domain or range")
        result.append((x, lo, hi))
    return result


def _constrain(
    bounds: _Bounds, x: Fraction, lower: Fraction, upper: Fraction,
    ymin: Fraction, ymax: Fraction,
) -> None:
    lo, hi = bounds.get(x, (ymin, ymax))
    bounds[x] = max(lo, lower), min(hi, upper)


def _axis_bounds(
    direct: list[tuple[Fraction, Fraction, Fraction]],
    inverse: list[tuple[Fraction, Fraction, Fraction]],
    xmin: Fraction, xmax: Fraction, ymin: Fraction, ymax: Fraction,
) -> _Bounds:
    bounds = {xmin: (ymin, ymin), xmax: (ymax, ymax)}
    for x, lo, hi in direct:
        _constrain(bounds, x, lo, hi, ymin, ymax)
    for y, lo, hi in inverse:
        _constrain(bounds, lo, ymin, y, ymin, ymax)
        _constrain(bounds, hi, y, ymax, ymin, ymax)
    return bounds


def _axis_bands(
    bounds: _Bounds, ymin: Fraction, ymax: Fraction,
) -> Iterable[tuple[Fraction, Fraction, Fraction, Fraction]]:
    """Yield each open gap and the enclosing lower and upper step functions."""
    xs = sorted(bounds)
    suffix = [ymax] * len(xs)
    for i in range(len(xs) - 2, -1, -1):
        suffix[i] = min(suffix[i + 1], bounds[xs[i]][1])
    lower = ymin
    for i, (x, next_x) in enumerate(zip(xs, xs[1:])):
        lower = max(lower, bounds[x][0])
        yield x, next_x, lower, suffix[i + 1]


def recover_tetration_segment_intervals(
    base: _Rational,
    *,
    forward: Iterable[_IntervalSample] = (),
    inverse: Iterable[_IntervalSample] = (),
    height_tolerance: _Rational,
    value_tolerance: _Rational,
) -> TetrationSegment | None:
    """Certify against every increasing bijection consistent with the intervals.

    A forward triple is (height, lower value, upper value). An inverse triple
    is (value, lower height, upper height). Bounds are inclusive and exact.
    Inconsistent observations raise ValueError. Insufficient data return None.
    """
    b, h, v = _parameters(base, height_tolerance, value_tolerance)
    return _polygon(_interval_certificate(b, forward, inverse, h, v), b)


def _interval_certificate(
    b: Fraction, forward: Iterable[_IntervalSample], inverse: Iterable[_IntervalSample],
    h: Fraction, v: Fraction,
) -> _Bounds:
    zero, one = Fraction(0), Fraction(1)
    f = _read_intervals(forward, zero, one, one, b)
    g = _read_intervals(inverse, one, b, zero, one)
    direct = _axis_bounds(f, g, zero, one, one, b)
    backward = _axis_bounds(g, f, one, b, zero, one)
    if _strict_values([direct[x] for x in sorted(direct)], b - 1) is None:
        raise ValueError("sample intervals admit no strictly increasing graph")

    certified = {zero: (one, one), one: (b, b)}
    for x, next_x, lower, upper in _axis_bands(direct, one, b):
        _constrain(certified, x, upper - v, b, one, b)
        _constrain(certified, next_x, one, lower + v, one, b)
    for y, next_y, lower, upper in _axis_bands(backward, zero, one):
        if upper - h >= 0:
            _constrain(certified, upper - h, one, y, one, b)
        if lower + h <= 1:
            _constrain(certified, lower + h, next_y, b, one, b)
    return certified


def sample_tetration_segment_intervals(
    base: _Rational,
    tetrate: Callable[[Fraction], _Interval],
    slog: Callable[[Fraction], _Interval],
    *,
    height_tolerance: _Rational,
    value_tolerance: _Rational,
    max_refinements: int = 2,
) -> TetrationSegment | None:
    """Sample two enclosing evaluators, refining the grids up to the given limit.

    Each evaluator returns an inclusive interval containing the true result.
    Return None when the available data do not certify the requested errors.
    """
    b, h, v = _parameters(base, height_tolerance, value_tolerance)
    if type(max_refinements) is not int or max_refinements < 0:
        raise ValueError("max_refinements must be a nonnegative integer")
    forward: list[_IntervalSample] = []
    inverse: list[_IntervalSample] = []
    nx, ny = ceil(1 / h), ceil((b - 1) / v)

    def certify() -> TetrationSegment | None:
        return recover_tetration_segment_intervals(
            b, forward=forward, inverse=inverse, height_tolerance=h, value_tolerance=v,
        )

    result = certify()
    if result is not None:
        return result
    for level in range(max_refinements + 1):
        # All previous grid points have even indices on the refined grid.
        indices = slice(1, None, 2 if level else 1)
        xs = (Fraction(i, nx) for i in range(nx)[indices])
        ys = (1 + (b - 1) * i / ny for i in range(ny)[indices])
        for x, y in zip_longest(xs, ys):
            if x is not None:
                lo, hi = tetrate(x)
                forward.append((x, lo, hi))
                result = certify()
                if result is not None:
                    return result
            if y is not None:
                lo, hi = slog(y)
                inverse.append((y, lo, hi))
                result = certify()
                if result is not None:
                    return result
        nx, ny = 2 * nx, 2 * ny
    return None

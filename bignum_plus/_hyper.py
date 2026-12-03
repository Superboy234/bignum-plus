"""Iteration of exponentiation and logarithms in layered coordinates."""

from __future__ import annotations

import math
from bisect import bisect_right
from functools import lru_cache
from typing import TYPE_CHECKING, Sequence

from ._constants import CRITICAL_HEADERS, CRITICAL_TETR_VALUES, _DIRECT_LIMIT, _DIRECT_MINIMUM
from ._sampling import TetrationSegment
from ._large_data import LARGE_PHASE_ROWS

if TYPE_CHECKING:
    from ._core import BigNum


_MIN_TOWER_BASE = math.exp(-math.e)
_MAX_TOWER_BASE = math.exp(1 / math.e)
_BRANCH_POINT = -1 / math.e
# The rounded binary64 branch point is this far below the exact -1/e.
_BRANCH_POINT_ERROR = 1.2428753672788363e-17
_FloatKnots = tuple[tuple[float, ...], tuple[float, ...]]
_Cubics = tuple[tuple[float, float, float], ...]


class HyperOperations:
    """Higher operations for the canonical BigNum representation."""

    __slots__ = ()

    def tetrate(
        self,
        height: BigNum | int | float = 2.0,
        payload: BigNum | float | None = None,
        analytic: bool = True,
        linear_fallback: bool = True,
        max_iters: int = 10_000,
        *, segment: TetrationSegment | None = None,
    ) -> BigNum:
        """Iterate ``self ** x`` from payload (default 1).

        Integer heights use powers or, for negative heights, logarithms.
        Fractional heights use a shared coordinate for each monotone orbit
        for bases greater than 1. The orbit through 1 has finite heights
        greater than -2. Its fundamental segment uses the critical table for
        bases from 1.7 through 10, dedicated phase tables for 20 and 100,
        and an endpoint-matched profile for other bases.
        Pass ``segment`` to reuse a prepared curve for the same base, or
        ``analytic=False`` for the geometric approximation. Bases between 0 and 1 use an oscillating
        interpolation for positive heights. Base 1 is constant above zero.

        An invalid real orbit or exhausted iteration budget returns NaN.
        At infinite height, convergent towers return their fixed point.
        """
        cls = type(self)
        value = cls._one() if payload is None else self._ensure_other(payload)
        h = self._coerce_height(height)
        if self.isnan() or value.isnan() or (isinstance(h, float) and math.isnan(h)):
            return cls._nan()
        if h == 0:
            return value.copy()
        one = cls._one()
        base_float = self.to_float(percision=False)
        knots = self._custom_tower_knots(segment, base_float, analytic) if segment is not None else None
        # An orbit starting at 1 cannot already be at either fixed point.
        fixed_points = None if value == one else self._tower_fixed_points(base_float)
        if fixed_points is not None:
            lower, upper = fixed_points
            if value == lower or value == upper:
                return value.copy()
        if h == math.inf:
            return self._infinite_tower(value)
        if h == -math.inf:
            return upper if fixed_points is not None and value > lower and value.isfinite() else cls._nan()

        steps = math.floor(h)
        fraction = h - steps
        if fraction == 1:
            # A negative sub-ulp height can round h - floor(h) up to 1.
            steps += 1
            fraction = 0.0
        if not fraction:
            if self.iszero() and steps > 0:
                # Use 0^0 = 1 for this discrete tower recurrence.
                if value.sign < 0:
                    if steps == 1:
                        return cls._inf()
                    steps -= 1
                    value = cls._inf()
                return cls._zero() if (steps % 2) != value.iszero() else cls._one()
            return self._iterate(value, steps, max_iters)

        if self == one:
            return one if h > 0 else cls._nan()
        if self.isneg() or self.isinf():
            return cls._nan()

        use_table = knots is None and analytic and self._has_critical_table(base_float)
        if analytic and not use_table and knots is None and not linear_fallback:
            log_base = self._fallback_log_base(base_float)
            if log_base is None or self._large_phase_curve(log_base) is None:
                return cls._nan()
        if self < one:
            return self._oscillating_tower(value, steps, fraction, max_iters)

        anchor = one
        smooth = self._fallback_log_base(base_float) if analytic and not use_table and knots is None else None
        if value != one:
            anchor = self._tower_anchor(value, fixed_points)
            if anchor is None:
                return value.copy()
            if knots is not None and anchor != one:
                raise ValueError("segment applies to the orbit through 1")
            coordinate = self._slog_coordinate(value, anchor, base_float, use_table, max_iters, knots, smooth)
            if coordinate == math.inf:
                return value.copy()
            if coordinate is None:
                return cls._nan()
            whole, part = coordinate
            steps += whole
            fraction += part
            if fraction >= 1:
                fraction -= 1
                steps += 1

        unit_anchor = anchor is one or anchor == one
        if unit_anchor and (steps < -2 or (steps == -2 and fraction == 0)):
            return cls._nan()
        if steps in (-1, -2) and fraction and unit_anchor and (knots is not None or use_table):
            if max_iters < -steps:
                return cls._nan()
            # Work with a small difference from the nearest endpoint. Forming
            # T(t) first can round it to 1 or base and erase the subsequent log.
            log_base = math.log(base_float)
            origin = 1.0 if fraction <= .5 else base_float
            if knots is not None:
                delta = TetrationSegment._evaluate(*knots, fraction, origin=origin)
            else:
                delta = cls._interpolate_critical_row(
                    fraction, cls._critical_tetration_row(base_float), origin=origin)
            if origin != 1 and delta / base_float <= -.5:
                # A custom segment can remain close to 1 even at large t.
                if knots is not None:
                    delta = TetrationSegment._evaluate(*knots, fraction, origin=1.)
                else:
                    delta = cls._interpolate_critical_row(
                        fraction, cls._critical_tetration_row(base_float), origin=1.)
                origin = 1.
            if origin == 1:
                phase = cls.from_float(math.log1p(delta) / log_base)
                return phase if steps == -1 else self._tower_log(phase)
            correction = math.log1p(delta / base_float) / log_base
            return cls.from_float(1 + correction if steps == -1 else math.log1p(correction) / log_base)
        if not fraction:
            seed = anchor
        elif knots is not None:
            seed = cls.from_float(TetrationSegment._evaluate(*knots, fraction))
        elif use_table:
            seed = cls.from_float(self.tetrate_critical(base_float, fraction))
        elif unit_anchor:
            if smooth is not None:
                if steps == -2 and fraction > .5:
                    correction = self._smooth_fraction(fraction, smooth, origin=1)
                    if correction > -.5:
                        return cls.from_float(math.log1p(correction) / smooth) if max_iters > 1 else cls._nan()
                fraction = self._smooth_fraction(fraction, smooth)
            if steps == -1:
                return cls.from_float(fraction) if max_iters > 0 else cls._nan()
            if steps == -2:
                return self._tower_log(cls.from_float(fraction)) if max_iters > 1 else cls._nan()
            if smooth is None:
                seed = self ** fraction
            elif base_float is None:
                seed = cls.from_float(smooth * fraction).exp()
            else:
                seed = cls.from_float(min(base_float, math.exp(smooth * fraction)))
        else:
            seed = self._blend_tower_segment(anchor, self ** anchor, fraction)
        return self._iterate(seed, steps, max_iters)

    def _tetrate_linear(self, height: float, payload: BigNum, max_iters: int = 10_000) -> BigNum:
        return self.tetrate(height, payload=payload, analytic=False, max_iters=max_iters)

    def iterated_log(
        self, base: BigNum | float, height: BigNum | int | float, analytic: bool = True,
        max_iters: int = 10_000, *, segment: TetrationSegment | None = None,
    ) -> BigNum:
        """Apply repeated log in the same coordinate used by tetrate."""
        base = self._ensure_other(base)
        return base.tetrate(-self._coerce_height(height), payload=self, analytic=analytic,
                            max_iters=max_iters, segment=segment)

    def slog(
        self, base: BigNum | float | None = None, analytic: bool = True, *,
        payload: BigNum | float | None = None, max_iters: int = 10_000,
        segment: TetrationSegment | None = None,
    ) -> float:
        """Approximate the height that generates this value from payload.

        The default payload is 1. For bases greater than 1, payload and
        value must belong to the same nonconstant monotone orbit, with
        infinite heights allowed at its endpoints when applicable. Values
        close to a fixed point can lose height precision when rounded. Use
        the same ``analytic`` and ``segment`` options as for tetrate.
        For ``0 < base < 1``, the oscillating orbit through 1 has no unique
        inverse. Only x=0 and x=1 have assigned coordinates, -1 and 0.
        """
        cls = type(self)
        base = cls._ten() if base is None else self._ensure_other(base)
        one = cls._one()
        start = one if payload is None else self._ensure_other(payload)
        if self.isnan() or start.isnan() or base.isnan() or base.isinf() or not base.ispos() or base == one:
            return math.nan
        if base < one:
            if segment is not None:
                raise ValueError("segment requires a base greater than 1")
            if start != one:
                return math.nan
            if self == one:
                return 0.0
            return -1.0 if self.iszero() else math.nan
        base_float = base.to_float(percision=False)
        knots = base._custom_tower_knots(segment, base_float, analytic) if segment is not None else None
        use_table = knots is None and analytic and self._has_critical_table(base_float)
        smooth = base._fallback_log_base(base_float) if analytic and not use_table and knots is None else None
        fixed_points = base._tower_fixed_points(base_float)
        anchor = base._tower_anchor(start, fixed_points)
        if anchor is None or start.isinf():
            return math.nan
        if knots is not None and anchor != one:
            raise ValueError("segment applies to the orbit through 1")
        if self == start:
            return 0.0
        if fixed_points is not None:
            endpoint = base._orbit_endpoint(self, anchor, fixed_points)
            if endpoint is not None:
                return endpoint
        finish = base._slog_coordinate(self, anchor, base_float, use_table, max_iters, knots, smooth)
        if finish is None:
            return math.nan
        if finish == math.inf:
            return math.inf
        origin = base._slog_coordinate(start, anchor, base_float, use_table, max_iters, knots, smooth)
        if origin is None or origin == math.inf:
            return math.nan
        whole, fraction = finish
        start_whole, start_fraction = origin
        try:
            return (whole - start_whole) + (fraction - start_fraction)
        except OverflowError:
            return math.inf if whole > start_whole else -math.inf

    @staticmethod
    def _orbit_endpoint(
        value: BigNum, anchor: BigNum, fixed_points: tuple[BigNum, BigNum],
    ) -> float | None:
        lower, upper = fixed_points
        if anchor < lower and value >= lower:
            return math.inf if value == lower else math.nan
        if lower < anchor < upper:
            if value <= lower:
                return math.inf if value == lower else math.nan
            if value >= upper:
                return -math.inf if value == upper else math.nan
        if anchor > upper and value <= upper:
            return -math.inf if value == upper else math.nan
        return None

    def _slog_coordinate(
        self, value: BigNum, anchor: BigNum, base_float: float | None, use_table: bool,
        max_iters: int, knots: _FloatKnots | None = None, smooth: float | None = None,
    ) -> tuple[int, float] | float | None:
        cls = type(self)
        if value == anchor:
            return 0, 0.0
        if value.isinf():
            return math.inf if value.ispos() else None

        one = cls._one()
        unit_anchor = anchor == one
        if unit_anchor and value < one:
            if use_table or knots is not None:
                if max_iters < (2 if value.isneg() else 1):
                    return None
                log_base = math.log(base_float)
                y = value.to_float(percision=False)
                if y is None:
                    y = -math.inf
                if value.isneg():
                    phase = math.exp(log_base * y)
                    complement = math.expm1(log_base * y)
                    whole = -2
                else:
                    phase, complement, whole = y, y - 1, -1
                midpoint_log_ratio = math.log1p((1 / base_float - 1) / 2)
                if log_base * complement < midpoint_log_ratio:
                    origin = 1.
                    delta = math.expm1(log_base * phase)
                else:
                    origin = base_float
                    delta = base_float * math.expm1(log_base * complement)
                if knots is not None:
                    xs, ys = knots
                    fraction = TetrationSegment._evaluate(tuple(y - origin for y in ys), xs, delta)
                else:
                    fraction = self._invert_critical_row(
                        delta, self._critical_tetration_row(base_float), origin=origin)
                return whole, fraction
            if value.isneg():
                if max_iters < 2:
                    return None
                value = self ** value
                whole = -2
            else:
                if max_iters < 1:
                    return None
                whole = -1
            fraction = value.to_float(percision=False)
            if fraction is not None and smooth is not None:
                fraction = self._invert_smooth_fraction(fraction, smooth)
            return None if fraction is None else (whole, fraction)

        end = self if unit_anchor else self ** anchor
        if end == anchor or not end.isfinite():
            return None
        increasing = end > anchor
        low, high = (anchor, end) if increasing else (end, anchor)
        start_log = None if unit_anchor else anchor.ln()
        if start_log is not None:
            span = end.ln() - start_log
            if span.iszero():
                return None

        whole = 0
        if unit_anchor and self.layers == value.layers == 0 and value > end and max_iters > 0:
            from ._core import BigNum

            if cls is BigNum:
                # With a direct positive base, these are the same operations
                # as _tower_log. Each result is above 1 until the final step.
                y = value.log
                log_base = math.log(self.log) if smooth is None else smooth
                logarithm = math.log10 if self.log == 10 else math.log
                divisor = 1.0 if self.log == 10 else log_base
                for _ in range(max_iters):
                    if y <= self.log:
                        break
                    next_y = logarithm(y) / divisor
                    if next_y == y:
                        return None
                    if next_y > _DIRECT_LIMIT:
                        break
                    y = next_y
                    whole += 1
                if whole:
                    max_iters -= whole
                    value = cls.from_float(y)
        for _ in range(max_iters + 1):
            if low <= value <= high:
                if knots is not None:
                    y = value.to_float(percision=False)
                    if y is None:
                        return None
                    xs, ys = knots
                    fraction = TetrationSegment._evaluate(ys, xs, self._clamp(y, ys[0], ys[-1]))
                elif use_table:
                    row = self._critical_tetration_row(base_float)
                    fraction = self._invert_critical_row(value.to_float(percision=False), row)
                elif start_log is not None:
                    fraction = ((value.ln() - start_log) / span).to_float(percision=False)
                elif smooth is not None:
                    y = value.to_float(percision=False)
                    log_y = value.ln().to_float(percision=False) if y is None else math.log(y)
                    fraction = None if log_y is None else self._invert_smooth_fraction(log_y / smooth, smooth)
                else:
                    fraction = self._tower_log(value).to_float(percision=False)
                if fraction is None or not math.isfinite(fraction):
                    return None
                return whole, self._clamp(fraction, 0.0, 1.0)
            if (value < low) == increasing:
                powered = self ** value
                if powered.isnan() or powered == value:
                    return None
                value = powered
                whole -= 1
            else:
                logged = self._tower_log(value)
                if logged.isnan() or logged == value:
                    return None
                whole += 1
                if self._layer_step(value, logged, -1):
                    floor = self.layers + 3
                    whole += logged.layers - floor
                    logged = cls._norm(logged.log, floor, 1)
                value = logged
        return None

    @staticmethod
    def _custom_tower_knots(segment: TetrationSegment, base: float | None, analytic: bool) -> _FloatKnots:
        if not analytic:
            raise ValueError("segment requires analytic=True")
        xs, ys = segment._binary64()
        if base != ys[-1]:
            raise ValueError("segment base does not match the tetration base")
        return xs, ys

    def _fallback_log_base(self, base: float | None) -> float | None:
        # Keep the well-conditioned linear phase when the value range is
        # almost collapsed in binary64.
        if base is not None:
            return math.log(base) if base >= 1.0001 else None
        if self.layers in (1, 2) and self.log > 0 and self.isfinite() and self.ispos():
            return self.ln().to_float(percision=False)
        return None

    @classmethod
    def _smooth_fraction(cls, t: float, log_base: float, *, origin: float = 0.0) -> float:
        curve = cls._large_phase_curve(log_base)
        if curve is not None:
            return cls._interpolate_critical_row(t, *curve, origin=origin)
        # A(t) = (log(base)**t - 1) / (log(base) - 1). Its endpoint
        # derivatives satisfy A'(1) = log(base) * A'(0).
        phase = math.log(log_base)
        if origin == 1:
            return log_base * math.expm1(phase * (t - 1)) / (log_base - 1) if phase else t - 1
        value = math.expm1(phase * t) / (log_base - 1) if phase else t
        return cls._clamp(value, 0.0, 1.0) - origin

    @classmethod
    def _invert_smooth_fraction(cls, value: float, log_base: float) -> float:
        value = cls._clamp(value, 0.0, 1.0)
        if value in (0.0, 1.0) or log_base == 1:
            return value
        curve = cls._large_phase_curve(log_base)
        if curve is not None:
            return cls._invert_critical_row(value, *curve)
        phase = math.log(log_base)
        if log_base < 1 and value > 0.5:
            return math.log((1 - value) + log_base * value) / phase
        return math.log1p((log_base - 1) * value) / phase

    @classmethod
    @lru_cache(maxsize=256)
    def _large_phase_curve(cls, log_base: float) -> tuple[tuple[float, ...], _Cubics] | None:
        headers = tuple(math.log(float(b)) for b in LARGE_PHASE_ROWS)
        if not headers[0] <= log_base <= headers[-1]:
            return None
        for header, row in zip(headers, LARGE_PHASE_ROWS.values()):
            if abs(log_base - header) <= 4 * math.ulp(header):
                return row, tuple(cls._critical_cubic(row, i) for i in range(len(row) - 1))
        return None

    def _tower_fixed_points(self, base_float: float | None) -> tuple[BigNum, BigNum] | None:
        if base_float is None or not 1 < base_float <= _MAX_TOWER_BASE:
            return None
        cls = type(self)
        lower = self.tetrate_infinite_limit(base_float)
        upper = self.tetrate_infinite_limit(base_float, branch=-1)
        return cls.from_float(lower), cls.from_float(upper)

    def _tower_anchor(
        self, value: BigNum, fixed_points: tuple[BigNum, BigNum] | None,
    ) -> BigNum | None:
        """Select the reference point on the payload's monotone orbit."""
        if fixed_points is None or value < fixed_points[0]:
            return type(self)._one()
        lower, upper = fixed_points
        if value == lower or value == upper:
            return None
        # Match each orbit to a fundamental segment, starting at the
        # geometric mean of the roots or at twice the repelling root. These
        # are the same anchor choices as break_eternity's excess_slog.
        return (lower * upper).sqrt() if value < upper else 2 * upper

    def _oscillating_tower(self, value: BigNum, steps: int, fraction: float, max_iters: int) -> BigNum:
        cls = type(self)
        if steps < 0:
            # A decreasing exponential has no monotone fractional inverse.
            return cls._nan()
        if self.iszero():
            left = self.tetrate(steps, value, max_iters=max_iters)
            right = self.tetrate(steps + 1, value, max_iters=max_iters)
            if left == right:
                return left
            return left * (1 - fraction) + right * fraction
        seed = self._blend_tower_segment(value, self ** value, fraction)
        return self._iterate(seed, steps, max_iters)

    @staticmethod
    def _blend_tower_segment(start: BigNum, end: BigNum, fraction: float) -> BigNum:
        if start == end:
            return start.copy()
        if start.ispos() and end.ispos():
            return start ** (1 - fraction) * end ** fraction
        return start * (1 - fraction) + end * fraction

    @staticmethod
    def _coerce_height(height: BigNum | int | float) -> int | float:
        if isinstance(height, HyperOperations):
            if height.isnan():
                return math.nan
            if height.isinf():
                return math.copysign(math.inf, height.sign)
            if height.layers > 0 and height.log < 0:
                return height.to_float(percision=False) or 0.0
            converted = height.to_float(percision=False)
            return math.nan if converted is None else converted
        return height if isinstance(height, int) else float(height)

    def _tower_log(self, value: BigNum) -> BigNum:
        cls = type(self)
        if not value.ispos() or not self.ispos() or self == cls._one() or self.isinf():
            return cls._nan()
        if self == cls._ten():
            return value.log10()
        return value.logn(self)

    def _layer_step(self, old: BigNum, new: BigNum, direction: int) -> bool:
        """Check when a power/log step has reduced to shifting the layer."""
        return (
            old.sign == new.sign == 1
            and new.log == old.log > 0
            and min(old.layers, new.layers) >= self.layers + 3
            and new.layers == old.layers + direction
        )

    def _iterate(self, value: BigNum, steps: int, max_iters: int) -> BigNum:
        if not steps:
            return value.copy()
        from ._core import BigNum

        cls = type(self)
        initial = value
        previous = None
        direction = 1 if steps >= 0 else -1
        remaining = abs(steps)
        if (cls is BigNum and steps > 1 and max_iters > 0 and self.layers == value.layers == 0
                and self.isfinite() and self.ispos() and value.isfinite()):
            # This is the same math.pow operation used by BigNum.__pow__ in
            # layer zero. Materialize a BigNum only on exit or a layer change.
            current = value.to_float()
            last = None
            limit = min(remaining, max_iters)
            for _ in range(limit):
                try:
                    powered = math.pow(self.log, current)
                except OverflowError:
                    break
                if not _DIRECT_MINIMUM <= powered <= _DIRECT_LIMIT:
                    break
                remaining -= 1
                max_iters -= 1
                if powered == current:
                    return self._canonical_fixed_point(initial, cls.from_float(powered))
                if powered == last:
                    return cls.from_float(current if remaining % 2 else powered)
                last, current = current, powered
            if last is not None:
                value, previous = cls.from_float(current), cls.from_float(last)
        for _ in range(max_iters):
            if not remaining:
                break
            result = self ** value if direction == 1 else self._tower_log(value)
            remaining -= 1
            if result.isnan():
                return result
            if result == value:
                return self._canonical_fixed_point(initial, result) if direction > 0 else result
            if result == previous:
                return value if remaining % 2 else result
            if self._layer_step(value, result, direction):
                if direction == 1:
                    return cls._norm(result.log, result.layers + remaining, 1)
                skip = min(remaining, result.layers - self.layers - 3)
                result = cls._norm(result.log, result.layers - skip, 1)
                remaining -= skip
            previous, value = value, result
        return cls._nan() if remaining else value.copy()

    def _canonical_fixed_point(self, initial: BigNum, value: BigNum) -> BigNum:
        """Use the same fixed point for a rounded stationary tower and slog."""
        cls = type(self)
        if value.layers != 0 or not value.ispos() or self.layers != 0:
            return value
        b = self.to_float()
        limit = self.tetrate_infinite_limit(b)
        if limit is None:
            return value
        if 1 < b <= _MAX_TOWER_BASE:
            threshold = cls.from_float(self.tetrate_infinite_limit(b, branch=-1))
            if initial >= threshold:
                return threshold if initial == threshold else value
        fixed = cls.from_float(limit)
        return fixed if value.isclose(fixed, eps=8 * math.ulp(1.0), abs_tol=0.0) else value

    def _infinite_tower(self, payload: BigNum) -> BigNum:
        cls = type(self)
        if not self.ispos():
            return cls._nan()
        if self == cls._one():
            return cls._one()
        b = self.to_float(percision=False)
        if b is None:
            return cls._inf() if self > cls._one() else cls._nan()
        if b > _MAX_TOWER_BASE:
            return cls._inf()
        limit = self.tetrate_infinite_limit(b)
        if limit is None:
            return cls._nan()
        if b > 1:
            threshold = cls.from_float(self.tetrate_infinite_limit(b, branch=-1))
            if payload >= threshold:
                return threshold if payload == threshold else cls._inf()
        return cls.from_float(limit)

    def pentate(
        self, height: BigNum | int | float = 2, payload: BigNum | float | None = None,
        analytic: bool = True, max_iters: int = 10_000,
    ) -> BigNum:
        """Iterate ``self.tetrate`` at nonnegative integer pentation heights.

        Supports real bases at least 1 and nonnegative finite payloads.
        A divergent tower saturates at +Infinity when its next height is
        too large for a finite integer or binary64 conversion.
        """
        cls = type(self)
        h = self._coerce_height(height)
        if isinstance(h, float) and (not math.isfinite(h) or not h.is_integer()):
            return cls._nan()
        value = cls._one() if payload is None else self._ensure_other(payload)
        if h < 0 or self.isnan() or self < cls._one() or not value.isfinite() or value < 0:
            return cls._nan()
        steps = int(h)
        for _ in range(max_iters):
            if not steps:
                break
            tower_height = value.to_float(percision=False)
            if tower_height is None or not math.isfinite(tower_height):
                return self.tetrate(math.inf, analytic=analytic, max_iters=max_iters)
            result = self.tetrate(tower_height, analytic=analytic, max_iters=max_iters)
            steps -= 1
            if result.isnan() or result.isinf() or result == value:
                return result
            value = result
        return cls._nan() if steps else value.copy()

    def sroot(
        self, height: float, base: BigNum | float | None = None,
        analytic: bool = True, max_iters: int = 64,
    ) -> BigNum:
        """Find a super-root on the real branch with base at least 1."""
        cls = type(self)
        h = float(height)
        one = cls._one()
        if not math.isfinite(h) or h <= 0 or not self.isfinite() or self < one:
            return cls._nan()
        if h == 1 or self == one:
            return self.copy()

        if base is not None:
            hint = self._ensure_other(base)
            if one < hint and hint.isfinite() and hint.tetrate(h, analytic=analytic) == self:
                return hint.copy()
        if analytic and not h.is_integer():
            # The table/fallback switches need not be continuous in the base.
            # Check their anchor roots before a bracketed continuous search.
            for text in (str(CRITICAL_HEADERS[0]), str(CRITICAL_HEADERS[-1]), *LARGE_PHASE_ROWS):
                anchor = cls.from_str(text)
                if anchor.tetrate(h) == self:
                    return anchor

        low = cls._zero()
        ceiling = self.log10()
        if h < 1:
            high = max(ceiling / h, one)
            ceiling = None
        else:
            high = min(one, ceiling)

        def measure(log_base: BigNum) -> tuple[BigNum, BigNum]:
            candidate = log_base._pow10()
            if analytic and not h.is_integer() and candidate.layers == 0:
                for text in LARGE_PHASE_ROWS:
                    anchor_base = float(text)
                    if abs(candidate.log - anchor_base) < 32 * math.ulp(anchor_base):
                        # Isolated phase-table points were checked above.
                        # Keep the bracketing search on the fallback curve.
                        candidate = cls.from_float(anchor_base + 64 * math.ulp(anchor_base))
                        break
            return candidate, candidate.tetrate(h, analytic=analytic)

        if base is not None:
            hint = self._ensure_other(base)
            if one < hint and hint.isfinite():
                high = hint.log10() if ceiling is None else min(hint.log10(), ceiling)

        candidate, result = measure(high)
        for _ in range(max_iters):
            if result.isnan() or result >= self:
                break
            low, high = high, high * 2 if ceiling is None else min(high * 2, ceiling)
            if low == high:
                break
            candidate, result = measure(high)
        if result == self:
            return candidate
        if result.isnan() or result < self:
            return candidate if result.isclose(self) else cls._nan()

        for _ in range(max_iters):
            mid = (low + high) / 2
            candidate, result = measure(mid)
            if result == self:
                return candidate
            if result.isnan() or mid == low or mid == high:
                break
            if result < self:
                low = mid
            else:
                high = mid
        return candidate if result.isclose(self) else cls._nan()

    @classmethod
    def lambertw_real(cls, x: BigNum, branch: int = 0) -> BigNum:
        """Evaluate a real branch for arguments representable as binary64."""
        x = cls.from_any(x)
        xf = x.to_float(percision=False)
        if xf is None:
            return cls._inf() if x.isinf() and x.ispos() and branch == 0 else cls._nan()
        if xf == 0 and branch == 0:
            return x.copy()
        try:
            return cls.from_float(cls.lambertw_float(xf, branch=branch))
        except ValueError:
            return cls._nan()

    @staticmethod
    def lambertw_float(x: float, branch: int = 0, max_iter: int = 50, tol: float = 1e-14) -> float:
        """Solve the real Lambert W equation with safeguarded Newton steps."""
        if branch not in (0, -1):
            raise ValueError("Lambert W supports real branches 0 and -1")
        if math.isnan(x) or x < _BRANCH_POINT or (branch == -1 and x >= 0):
            raise ValueError("argument outside the real Lambert W branch")
        if x == _BRANCH_POINT:
            return -1.0
        if x == math.inf:
            return x
        if branch == 0 and abs(x) < 1e-8:
            return x * (1 - x * (1 - 1.5 * x))

        # The two branches meet at -1/e. The local series in NIST DLMF §4.13
        # avoids dividing a rounded residual by a derivative close to zero.
        if 0 < x - _BRANCH_POINT < 1e-8:
            distance = math.fsum((x, -_BRANCH_POINT, -_BRANCH_POINT_ERROR))
            p = math.sqrt(2 * math.e * distance)
            if branch == -1:
                p = -p
            return -1 + p * (1 + p * (-1 / 3 + p * (11 / 72 - p * 43 / 540)))

        target = math.log(abs(x))
        if branch == -1:
            lo, hi = min(-2.0, 2 * target), -1.0
        elif x < 0:
            lo, hi = -1.0, 0.0
        else:
            lo, hi = 0.0, max(1.0, target)

        increasing = branch == -1 or x > 0
        w = (lo + hi) / 2
        for _ in range(max_iter):
            residual = w + math.log(abs(w)) - target
            if residual == 0 or hi - lo <= tol * abs(w):
                return w
            if (residual < 0) == increasing:
                lo = w
            else:
                hi = w
            step = residual * w / (w + 1)
            if abs(step) <= tol * abs(w):
                return w
            proposal = w - step
            w = proposal if lo < proposal < hi else (lo + hi) / 2
        return w

    @classmethod
    @lru_cache(maxsize=256)
    def tetrate_infinite_limit(cls, base: float, branch: int = 0) -> float | None:
        """Return the attracting fixed point or the second real fixed point."""
        if branch not in (0, -1) or not _MIN_TOWER_BASE <= base <= _MAX_TOWER_BASE:
            return None
        if base == 1:
            return 1.0 if branch == 0 else None
        if base < 1 and branch == -1:
            return None
        if base == _MAX_TOWER_BASE:
            return math.e
        if base == _MIN_TOWER_BASE:
            return 1 / math.e
        ln_base = math.log(base)
        return math.exp(-cls.lambertw_float(max(_BRANCH_POINT, -ln_base), branch=branch))

    @staticmethod
    def _clamp(x: float, lo: float, hi: float) -> float:
        return lo if x < lo else hi if x > hi else x

    @staticmethod
    def _find_interval(headers: Sequence[float], base: float) -> int:
        return min(max(bisect_right(headers, base) - 1, 0), len(headers) - 2)

    @staticmethod
    def _has_critical_table(base: float | None) -> bool:
        return base is not None and CRITICAL_HEADERS[0] <= base <= CRITICAL_HEADERS[-1]

    @classmethod
    def _critical_row(
        cls, base: float, headers: Sequence[float], grid: Sequence[Sequence[float]],
    ) -> tuple[float, ...]:
        if len(headers) < 2 or len(grid) != len(headers) or not grid[0]:
            raise ValueError("critical grid must include two or more matching base samples")
        if any(len(row) != len(grid[0]) for row in grid):
            raise ValueError("critical grid rows must have equal length")
        index = cls._find_interval(headers, base)
        lo, hi = headers[index:index + 2]
        weight = cls._clamp((base - lo) / (hi - lo), 0.0, 1.0)
        return tuple(a + (b - a) * weight for a, b in zip(grid[index], grid[index + 1]))

    @classmethod
    def critical_section(
        cls, base: float, height: float, headers: Sequence[float],
        grid: Sequence[Sequence[float]],
    ) -> float:
        """Interpolate bases linearly and heights with monotone cubic Hermite."""
        if math.isnan(base) or math.isnan(height):
            return math.nan
        knots = cls._critical_row(base, headers, grid)
        return cls._interpolate_critical_row(height, knots)

    @classmethod
    def _interpolate_critical_row(
        cls, height: float, knots: Sequence[float], coefficients: _Cubics | None = None,
        *, origin: float = 0.0,
    ) -> float:
        """Uniform-grid PCHIP using Fritsch–Butland harmonic slopes.

        Slopes are in sample-index units. Endpoint slopes use the standard
        one-sided estimate with the monotonicity limiter.
        """
        if len(knots) < 2:
            raise ValueError("critical row requires at least two samples")
        position = cls._clamp(height, 0.0, 1.0) * (len(knots) - 1)
        index = int(position)
        if index == len(knots) - 1:
            return knots[index] - origin
        t = position - index
        a, b, c = cls._critical_cubic(knots, index) if coefficients is None else coefficients[index]
        if origin and t > .5:
            return (knots[index + 1] - origin) + (t - 1) * (a + (t + 1) * b + (t * (t + 1) + 1) * c)
        return (knots[index] - origin) + t * (a + t * (b + t * c))

    @staticmethod
    def _critical_cubic(knots: Sequence[float], index: int) -> tuple[float, float, float]:
        if len(knots) == 2:
            return knots[1] - knots[0], 0.0, 0.0

        def slope(i: int) -> float:
            if 0 < i < len(knots) - 1:
                left, right = knots[i] - knots[i - 1], knots[i + 1] - knots[i]
                if left * right <= 0:
                    return 0.0
                return 2 * left * right / (left + right)
            first, second = ((knots[1] - knots[0], knots[2] - knots[1]) if i == 0
                             else (knots[-1] - knots[-2], knots[-2] - knots[-3]))
            estimate = (3 * first - second) / 2
            if estimate * first <= 0:
                return 0.0
            if first * second <= 0 and abs(estimate) > 3 * abs(first):
                return 3 * first
            return estimate

        change = knots[index + 1] - knots[index]
        left, right = slope(index), slope(index + 1)
        return left, 3 * change - 2 * left - right, left + right - 2 * change

    @classmethod
    @lru_cache(maxsize=256)
    def _critical_tetration_row(cls, base: float) -> tuple[float, ...]:
        return cls._critical_row(base, CRITICAL_HEADERS, CRITICAL_TETR_VALUES)

    @classmethod
    def tetrate_critical(cls, base: float, height: float) -> float:
        if math.isnan(base) or math.isnan(height):
            return math.nan
        return cls._interpolate_critical_row(height, cls._critical_tetration_row(base))

    @classmethod
    def slog_critical(cls, base: float, height: float) -> float:
        """Return the inverse coordinate for a value in the interval [0, 1]."""
        if math.isnan(base) or math.isnan(height):
            return math.nan
        b = cls._clamp(base, CRITICAL_HEADERS[0], CRITICAL_HEADERS[-1])
        knots = cls._critical_tetration_row(b)
        return cls._invert_critical_row(b ** cls._clamp(height, 0.0, 1.0), knots) - 1

    @classmethod
    def _invert_critical_row(
        cls, value: float, knots: Sequence[float], coefficients: _Cubics | None = None,
        *, origin: float = 0.0,
    ) -> float:
        index = cls._find_interval(knots, value + origin)
        if value <= knots[0] - origin:
            return 0.0
        if value >= knots[-1] - origin:
            return 1.0
        if index > 0 and value < knots[index] - origin:
            index -= 1
        offset = value - (knots[index] - origin)
        if offset == 0:
            return index / (len(knots) - 1)
        a, b, c = cls._critical_cubic(knots, index) if coefficients is None else coefficients[index]
        lo, hi = 0.0, 1.0
        t = offset / (knots[index + 1] - knots[index])
        for _ in range(64):
            residual = t * (a + t * (b + t * c)) - offset
            if not residual:
                break
            if residual < 0:
                lo = t
            else:
                hi = t
            derivative = a + t * (2 * b + t * (3 * c))
            if derivative > 0:
                candidate = t - residual / derivative
                if candidate == t:
                    break
                if lo < candidate < hi:
                    t = candidate
                    continue
            t = (lo + hi) / 2
            if t == lo or t == hi:
                break
        return (index + t) / (len(knots) - 1)

"""Enclosed tetration and super-logarithm on the attracting real branch."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from decimal import Context, Decimal, localcontext
from fractions import Fraction
from math import isfinite
from typing import TYPE_CHECKING

from ._crossing import _ARB_LOCK
from ._sampling import TetrationSegment, _Rational, _interval_certificate, _polygon, _rational

if TYPE_CHECKING:
    from flint import arb

_RealInput = _Rational | float


def _input(value: _RealInput, name: str) -> Fraction:
    if isinstance(value, float):
        if not isfinite(value):
            raise ValueError(f"{name} must be finite")
        return Fraction.from_float(value)
    return _rational(value, name)


class _InsufficientPrecision(ArithmeticError):
    pass


@dataclass(frozen=True, slots=True)
class _Phase:
    log_base: arb
    multiplier: arb
    beta: arb
    tail_factor: arb
    tail_goal: arb
    anchor: arb
    slope_floor: arb


def _to_arb(value: Fraction, arb_type: type[arb]) -> arb:
    return arb_type(value.numerator) / value.denominator


def _binary_fraction(value: arb) -> Fraction:
    mantissa, exponent = map(int, value.man_exp())
    return Fraction(mantissa << exponent) if exponent >= 0 else Fraction(mantissa, 1 << -exponent)


def _bounds(value: arb, tolerance: Fraction) -> tuple[Fraction, Fraction]:
    if not value.is_finite():
        raise _InsufficientPrecision
    lower, upper = _binary_fraction(value.lower()), _binary_fraction(value.upper())
    if upper - lower > tolerance:
        raise _InsufficientPrecision
    return lower, upper


def _log_linearizer(
    w: arb, multiplier: arb, beta: arb, tail_factor: arb, tail_goal: arb, max_steps: int,
    *, derivative: bool = False,
) -> tuple[arb, arb | None]:
    if not w > 0:
        raise _InsufficientPrecision
    orbit_sum = type(w)(0)
    for steps in range(max_steps + 1):
        error = w * w * tail_factor
        if error < tail_goal:
            # The omitted correction to this quadratic-tail formula is in [0, error].
            log_value = w.log() + steps * beta - w / (2 * (1 - multiplier))
            slope = (-steps * beta - orbit_sum).exp() / w if derivative else None
            return log_value + type(w)(0, error.upper()), slope
        if steps == max_steps:
            break
        if derivative:
            orbit_sum += w
        w = -multiplier * (-w).expm1()
        if not w > 0:
            raise _InsufficientPrecision
    raise ArithmeticError("regular tower exceeded max_steps near the critical base")


def _slope_floor(multiplier: arb, beta: arb, max_steps: int) -> arb:
    """Lower bound d/dq log(chi(multiplier*q)) for 0 < q <= 1."""
    gap = multiplier
    total = type(gap)(0)
    contraction = 1 - multiplier
    steps = 0
    limit = min(2048, max_steps)
    while steps < limit and not gap <= contraction:
        total += gap
        gap = -multiplier * (-gap).expm1()
        steps += 1
    if not gap > 0:
        raise _InsufficientPrecision
    return multiplier * (-steps * beta - total - gap / contraction).exp() / gap


@dataclass(frozen=True, slots=True, init=False)
class RegularTetration:
    """The real Schröder branch from 1 for 1 < base < exp(1/e).

    Bound methods return inclusive Fraction endpoints. Scalar methods return
    Decimal approximations. Optional python-flint is loaded on first use.
    """

    base: Fraction
    max_steps: int
    _phases: dict[int, _Phase] = field(repr=False, compare=False, hash=False)

    def __init__(self, base: _RealInput, *, max_steps: int = 100_000) -> None:
        b = _input(base, "base")
        if b <= 1:
            raise ValueError("regular tetration requires 1 < base < exp(1/e)")
        if type(max_steps) is not int or max_steps <= 0:
            raise ValueError("max_steps must be a positive integer")
        object.__setattr__(self, "base", b)
        object.__setattr__(self, "max_steps", max_steps)
        object.__setattr__(self, "_phases", {})

    def _phase(self, bits: int, arb_type: type[arb]) -> _Phase:
        cached = self._phases.get(bits)
        if cached is not None:
            return cached
        log_base = _to_arb(self.base, arb_type).log()
        critical = (-arb_type(1)).exp()
        if log_base > critical:
            raise ValueError("regular tetration requires 1 < base < exp(1/e)")
        if not 0 < log_base < critical:
            raise _InsufficientPrecision
        multiplier = -(-log_base).lambertw()
        if not 0 < multiplier < 1:
            raise _InsufficientPrecision
        beta = -multiplier.log()
        tail_factor = (multiplier / (4 * (1 - multiplier)) + arb_type(1) / 24) / (1 - multiplier**2)
        tail_goal = arb_type(2) ** (-(bits // 2))
        anchor = -multiplier * (-multiplier).expm1()
        phase = _Phase(
            log_base, multiplier, beta, tail_factor, tail_goal,
            _log_linearizer(anchor, multiplier, beta, tail_factor, tail_goal, self.max_steps)[0],
            _slope_floor(multiplier, beta, self.max_steps),
        )
        if len(self._phases) == 8:
            self._phases.clear()
        self._phases[bits] = phase
        return phase

    def _run(
        self, operation: Callable[[Fraction, Fraction, _Phase, int, type[arb]], tuple[Fraction, Fraction]],
        argument: _RealInput, tolerance: _RealInput,
    ) -> tuple[Fraction, Fraction]:
        value = _input(argument, "argument")
        eps = _input(tolerance, "tolerance")
        if eps <= 0:
            raise ValueError("tolerance must be positive")
        try:
            from flint import arb, ctx
        except ModuleNotFoundError as exc:
            if exc.name != "flint":
                raise
            raise ImportError("RegularTetration requires python-flint") from exc

        requested = max(0, eps.denominator.bit_length() - eps.numerator.bit_length())
        bits = max(128, 64 * ((2 * requested + 111) // 64))
        with _ARB_LOCK:
            while bits <= 16_384:
                with ctx.workprec(bits):
                    try:
                        return operation(value, eps, self._phase(bits, arb), bits, arb)
                    except _InsufficientPrecision:
                        bits *= 2
        raise ArithmeticError("could not certify the requested tolerance within 16384 bits")

    def _slog(
        self, y: Fraction, eps: Fraction, phase: _Phase, _bits: int, arb_type: type[arb],
    ) -> tuple[Fraction, Fraction]:
        for point, height in ((Fraction(0), -1), (Fraction(1), 0), (self.base, 1)):
            if y == point:
                return Fraction(height), Fraction(height)
        gap = phase.multiplier - phase.log_base * _to_arb(y, arb_type)
        if gap < 0:
            raise ValueError("value must be below the attracting fixed point")
        log_gap, _ = _log_linearizer(gap, phase.multiplier, phase.beta, phase.tail_factor,
                                     phase.tail_goal, self.max_steps)
        return _bounds((phase.anchor - log_gap) / phase.beta, eps)

    def _tetrate(
        self, h: Fraction, eps: Fraction, phase: _Phase, bits: int, arb_type: type[arb],
    ) -> tuple[Fraction, Fraction]:
        if h <= -2:
            raise ValueError("height must exceed -2")
        for height, point in ((-1, Fraction(0)), (0, Fraction(1)), (1, self.base)):
            if h == height:
                return point, point

        logarithm = h < -1
        working_height = h + int(logarithm)
        target = phase.anchor - phase.beta * _to_arb(working_height, arb_type)
        fixed = phase.multiplier / phase.log_base
        lo, hi = Fraction(0), Fraction(1)
        # chi(w) <= w and chi(w) >= w * exp(-w/(2(1-lambda))).
        ceiling = (target + phase.multiplier / (2 * (1 - phase.multiplier))).exp() / phase.multiplier
        if not logarithm and ceiling < _to_arb(min(Fraction(1), eps / 12), arb_type):
            hi = min(Fraction(1), eps / 12)
        elif ceiling < 1:
            hi = _binary_fraction(ceiling.upper())

        # At q = 1 the height is -1. A derivative floor can also give a
        # tight starting bracket when the requested height is close to it.
        if working_height < 0:
            distance = phase.beta * _to_arb(working_height + 1, arb_type) / phase.slope_floor
            if distance < 1:
                lo = 1 - _binary_fraction(distance.upper())
        q = (lo + hi) / 2

        for _ in range(bits * 2):
            lower = fixed * _to_arb(1 - hi, arb_type)
            upper = fixed * _to_arb(1 - lo, arb_type)
            if not logarithm or lower > 0:
                if logarithm:
                    lower, upper = lower.log() / phase.log_base, upper.log() / phase.log_base
                try:
                    return _bounds(lower.union(upper), eps)
                except _InsufficientPrecision:
                    pass
            q_ball = _to_arb(q, arb_type)
            level, slope = _log_linearizer(phase.multiplier * q_ball, phase.multiplier,
                                            phase.beta, phase.tail_factor, phase.tail_goal,
                                            self.max_steps, derivative=True)
            residual = level - target
            if residual < 0:
                lo = q
            elif residual > 0:
                hi = q
            radius = abs(residual) / phase.slope_floor
            if radius < _to_arb(hi - lo, arb_type):
                error = _binary_fraction(radius.upper())
                lo, hi = max(lo, q - error), min(hi, q + error)
            elif residual.contains(0):
                # A midpoint may itself be the root. Take a different probe.
                alternate = (lo + q) / 2
                if q != (lo + hi) / 2 or alternate == q:
                    raise _InsufficientPrecision
                q = alternate
                continue

            # Newton only proposes a point. Signs and the derivative floor
            # are the only ways a proposed point can remove part of the bracket.
            candidate = q_ball - residual / (phase.multiplier * slope)
            if candidate.is_finite() and 0 < candidate < 1:
                proposed = _binary_fraction(candidate.mid())
                if lo < proposed < hi and proposed != q:
                    q = proposed
                    continue
            q = (lo + hi) / 2
        raise _InsufficientPrecision

    def tetrate_bounds(
        self, height: _RealInput, *, tolerance: _RealInput = "1e-30",
    ) -> tuple[Fraction, Fraction]:
        """Enclose tetration at any finite real height above -2."""
        return self._run(self._tetrate, height, tolerance)

    def slog_bounds(
        self, value: _RealInput, *, tolerance: _RealInput = "1e-30",
    ) -> tuple[Fraction, Fraction]:
        """Enclose the super-logarithm of a value below the attracting fixed point."""
        return self._run(self._slog, value, tolerance)

    def tetrate(self, height: _RealInput, *, digits: int = 30) -> Decimal:
        return self._decimal(self.tetrate_bounds, height, digits)

    def slog(self, value: _RealInput, *, digits: int = 30) -> Decimal:
        return self._decimal(self.slog_bounds, value, digits)

    @staticmethod
    def _decimal(bounds, argument: _RealInput, digits: int) -> Decimal:
        if type(digits) is not int or not 1 <= digits <= 1000:
            raise ValueError("digits must be an integer from 1 to 1000")
        lo, hi = bounds(argument, tolerance=Fraction(1, 10 ** (digits + 2)))
        midpoint = (lo + hi) / 2
        with localcontext(Context(prec=digits)):
            return Decimal(midpoint.numerator) / Decimal(midpoint.denominator)

    def tabulate(
        self, *, height_tolerance: _RealInput = "0.002",
        value_tolerance: _RealInput = "0.002", max_samples: int = 4096,
    ) -> TetrationSegment | None:
        """Build a fast, certified fundamental segment using inverse samples."""
        h = _input(height_tolerance, "height_tolerance")
        v = _input(value_tolerance, "value_tolerance")
        if h <= 0 or v <= 0:
            raise ValueError("both tolerances must be positive")
        if type(max_samples) is not int or max_samples < 0:
            raise ValueError("max_samples must be a nonnegative integer")
        # Validate the branch even when the endpoints alone suffice.
        self.slog_bounds(1, tolerance=h / 128)
        samples = []
        partitions = 1
        while True:
            bounds = _interval_certificate(self.base, (), samples, h, v)
            # Prefer a polygon on the actual value grid. Each midpoint is
            # separated from its neighbors by the sampled curve's scale,
            # rather than a potentially sub-ulp constraint intersection.
            ordered = sorted(samples)
            xs = (Fraction(0), *((lo + hi) / 2 for _, lo, hi in ordered), Fraction(1))
            if all(a < b for a, b in zip(xs, xs[1:])):
                ys = (Fraction(1), *(y for y, _, _ in ordered), self.base)
                if all(lo <= TetrationSegment._evaluate(xs, ys, x) <= hi
                       for x, (lo, hi) in bounds.items()):
                    return TetrationSegment(xs, ys)
            if 2 * partitions - 1 > max_samples:
                return _polygon(bounds, self.base)
            for i in range(partitions):
                y = 1 + (self.base - 1) * Fraction(2 * i + 1, 2 * partitions)
                lo, hi = self.slog_bounds(y, tolerance=h / 128)
                samples.append((y, lo, hi))
            partitions *= 2

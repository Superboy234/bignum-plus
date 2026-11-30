"""Certified first-passage heights for supercritical real power towers."""

from __future__ import annotations

from decimal import Decimal, InvalidOperation, localcontext
from threading import Lock
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from flint import arb


_RADIUS = Decimal("0.0625")
_MAX_MU = Decimal("0.0001")
_PREFIX_STEPS = 64
_MAX_WORK_PRECISION = 32_768
_ARB_LOCK = Lock()


def _finite_decimal(value: Decimal | int | str, name: str) -> Decimal:
    if isinstance(value, bool) or not isinstance(value, (Decimal, int, str)):
        raise TypeError(f"{name} must be a Decimal, int or decimal string")
    try:
        # Decimal parsing is exact. Keep any conversion flags local.
        with localcontext() as context:
            context.traps[InvalidOperation] = True
            result = Decimal(value)
    except (InvalidOperation, ValueError) as exc:
        raise ValueError(f"{name} must be a finite decimal") from exc
    if not result.is_finite():
        raise ValueError(f"{name} must be a finite decimal")
    return result


def _coordinate(x: arb, mu: arb, scale: arb) -> arb | None:
    quadratic = mu + x * x / 2
    step = mu + (x.expm1() - x)
    # Tiny positive steps can be indistinguishable from zero until enough
    # bits are available for the cancellation in expm1(x) - x.
    if not step > 0 or not quadratic > 0:
        return None
    integral = 2 / scale * (x / scale).atan()
    return integral - (quadratic.log() + mu / quadratic) / 3 + step.log() / 2


def tower_crossing_height_bounds(
    mu: Decimal | int | str, *, threshold: Decimal | int | str = "0.0625",
) -> tuple[int, int]:
    """Enclose the first integer height at which a tower reaches a threshold.

    For a base b, pass the exact decimal offset mu = 1 + ln(ln(b)), with
    0 < mu <= 0.0001. The tower starts at y[0] = 1 and y[n+1] = b**y[n].
    Threshold is in the coordinate x[n] = ln(b)*y[n] + mu - 1 and must be in
    [0, 1/16]. Use decimal inputs when b is too close to exp(1/e) to preserve
    the offset in binary64.

    Both integers are inclusive. Equal endpoints certify the exact height.
    The interval contains at most two adjacent integers. This calculation
    requires python-flint and may raise ArithmeticError if the enclosure
    needs more than 32768 bits to establish that width.
    """
    offset = _finite_decimal(mu, "mu")
    target = _finite_decimal(threshold, "threshold")
    if not 0 < offset <= _MAX_MU:
        raise ValueError("mu must be in (0, 0.0001]")
    if not 0 <= target <= _RADIUS:
        raise ValueError("threshold must be in [0, 0.0625]")

    try:
        from flint import arb, ctx
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        raise ImportError("tower_crossing_height_bounds requires python-flint") from exc

    # The Arb context is shared by Python-FLINT. Serialize precision changes
    # across calls to this function and restore the caller's precision.
    with _ARB_LOCK:
        precision = 128
        while precision <= _MAX_WORK_PRECISION:
            with ctx.workprec(precision):
                m, u = arb(str(offset)), arb(str(target))
                x = (m - 1).exp() + m - 1
                for _ in range(_PREFIX_STEPS):
                    x = x.expm1() + m
                scale = (2 * m).sqrt()
                start = _coordinate(x, m, scale)
                end = _coordinate(u, m, scale)
                if start is not None and end is not None:
                    phase = end - start
                    radius = arb(1) / 16
                    overshoot = m + 15 * radius * radius / 28
                    distance = u - x
                    lower = phase - 5 * (distance + overshoot) / 4
                    upper = phase + 5 * distance / 4
                    # Round the outward endpoints to integer ceilings only
                    # when they are accurate on the scale of a single step.
                    if lower.rad() <= radius and upper.rad() <= radius:
                        first = lower.lower().ceil().unique_fmpz()
                        last = upper.upper().ceil().unique_fmpz()
                        if first is not None and last is not None:
                            lo, hi = max(1, int(first)), int(last)
                            if 0 <= hi - lo <= 1:
                                return _PREFIX_STEPS + lo, _PREFIX_STEPS + hi
            precision *= 2
    raise ArithmeticError("could not enclose the crossing height within 32768 bits")

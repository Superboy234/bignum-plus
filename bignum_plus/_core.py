"""Canonical layered numbers and the Python numeric protocol."""

from __future__ import annotations

import math
import sys
from decimal import Decimal, InvalidOperation, ROUND_FLOOR
from typing import Any

from ._codec import BigNumCodec
from ._constants import (
    BNConfig, BNState, LN10, LOG10_2, MAX_FLOAT_LOG, MAX_SIG, _DIRECT_LIMIT, _DIRECT_MINIMUM,
)
from ._hyper import HyperOperations


_LOG_LAYER_LIMIT = math.log10(MAX_FLOAT_LOG)
_FLOAT_MAX_LOG = math.log10(sys.float_info.max)


class BigNum(BigNumCodec, HyperOperations):
    """A mutable real number with a binary64 magnitude and a base-10 layer count.

    Layer zero stores an unsigned magnitude. In layer one the magnitude is
    10**log. In higher layers a negative top denotes the reciprocal of the
    corresponding positive tower. The numeric sign is stored independently.
    """

    __slots__ = ("log", "layers", "state", "sign")
    __hash__ = None

    def __init__(self, log10_val: float = -math.inf, layers: int = 1):
        self._assign(self.from_layers(log10_val, layers))

    @classmethod
    def _make(cls, log: float, layers: int, sign: int, state: BNState) -> BigNum:
        value = object.__new__(cls)
        value.log = log
        value.layers = layers
        value.sign = sign
        value.state = state
        return value

    @classmethod
    def _nan(cls) -> BigNum:
        return cls._make(math.nan, 0, 0, BNState.NAN)

    @classmethod
    def _zero(cls) -> BigNum:
        return cls._make(-math.inf, 0, 0, BNState.ZERO)

    @classmethod
    def _inf(cls, sign: int = 1) -> BigNum:
        return cls._make(math.inf, 0, -1 if sign < 0 else 1, BNState.INF)

    @classmethod
    def _one(cls) -> BigNum:
        return cls._make(1.0, 0, 1, BNState.NORMAL)

    @classmethod
    def _ten(cls) -> BigNum:
        return cls._make(10.0, 0, 1, BNState.NORMAL)

    @classmethod
    def _norm(cls, top: float, layers: int, sign: int) -> BigNum:
        return cls.from_layers(top, layers, sign)

    @classmethod
    def from_layers(cls, base_log: float, layers: int = 1, sign: int = 1) -> BigNum:
        count = int(layers)
        if count < 0 or (not isinstance(layers, str) and count != layers):
            raise ValueError("layer count must be a nonnegative integer")
        sign = (sign > 0) - (sign < 0)
        try:
            top = float(base_log)
        except (TypeError, ValueError, OverflowError):
            return cls._nan()

        if math.isnan(top):
            return cls._nan()
        if not sign or top == -math.inf or (count == 0 and top == 0):
            return cls._zero()
        if top == math.inf:
            return cls._inf(sign)

        if count == 0:
            if top < 0:
                sign = -sign
                top = -top
            if _DIRECT_MINIMUM <= top <= _DIRECT_LIMIT:
                return cls._make(top, 0, sign, BNState.NORMAL)
            top = math.log10(top)
            count = 1

        while count > 1 and abs(top) <= _LOG_LAYER_LIMIT:
            expanded = 10.0 ** abs(top)
            if expanded >= MAX_FLOAT_LOG:
                break
            top = math.copysign(expanded, top) if top else expanded
            count -= 1

        if count == 1 and -MAX_SIG <= top <= MAX_SIG:
            magnitude = 10.0 ** top
            if top == MAX_SIG:
                magnitude = _DIRECT_LIMIT
            elif top == -MAX_SIG:
                magnitude = _DIRECT_MINIMUM
            return cls._make(magnitude, 0, sign, BNState.NORMAL)

        while abs(top) >= MAX_FLOAT_LOG:
            top = math.copysign(math.log10(abs(top)), top)
            count += 1
        return cls._make(top, count, sign, BNState.NORMAL)

    @classmethod
    def from_float(cls, value: float) -> BigNum:
        try:
            value = float(value)
        except (TypeError, ValueError, OverflowError):
            return cls._nan()
        return cls.from_layers(abs(value), 0, -1 if value < 0 else 1)

    @classmethod
    def from_int(cls, value: int) -> BigNum:
        try:
            value = int(value)
        except (TypeError, ValueError, OverflowError):
            return cls._nan()
        if abs(value) <= _DIRECT_LIMIT:
            return cls.from_float(value)
        return cls.from_layers(math.log10(abs(value)), 1, -1 if value < 0 else 1)

    @classmethod
    def from_any(cls, x: Any, avoid_trigger: str | None = None) -> Any:
        """Convert numbers and recursively convert values in lists, tuples and dicts."""
        if isinstance(x, BigNum):
            return x.copy()
        if isinstance(x, str):
            if avoid_trigger is not None and x.startswith(avoid_trigger):
                return x[len(avoid_trigger):]
            return cls.from_str(x)
        if isinstance(x, (tuple, list)):
            values = [cls.from_any(item, avoid_trigger) for item in x]
            if all(original is converted for original, converted in zip(x, values)):
                return x
            return tuple(values) if isinstance(x, tuple) else values
        if isinstance(x, dict):
            values = {key: cls.from_any(value, avoid_trigger) for key, value in x.items()}
            return x if all(values[key] is x[key] for key in x) else values
        return cls._coerce(x)

    @classmethod
    def _coerce(cls, value: Any) -> BigNum:
        if isinstance(value, BigNum):
            return value
        if isinstance(value, int):
            return cls.from_int(value)
        if isinstance(value, str):
            return cls.from_str(value)
        if isinstance(value, Decimal):
            return cls.from_str(str(value))
        try:
            return cls.from_float(float(value))
        except (TypeError, ValueError, OverflowError):
            return cls.from_str(str(value))

    def _ensure_other(self, other: Any) -> BigNum:
        return self._coerce(other)

    def _assign(self, other: BigNum) -> None:
        self.log, self.layers, self.sign, self.state = (
            other.log, other.layers, other.sign, other.state,
        )

    def copy(self) -> BigNum:
        return self._make(self.log, self.layers, self.sign, self.state)

    def update_self(self) -> BigNum:
        """Normalize manually edited components in place."""
        if self.state == BNState.INVALID and isinstance(self.log, float) and math.isnan(self.log):
            return self
        if isinstance(self.log, BigNum):
            inner = self.log
            if not isinstance(inner.log, (float, int)):
                self._assign(self._nan())
                return self
            value = inner.copy().update_self()
            if self.layers < 0:
                raise ValueError("layer count must be a nonnegative integer")
            for iteration in range(self.layers):
                value = value._pow10()
                if value.isnan() or value.isinf():
                    break
                if value.layers > 1 and value.ispos() and value.log > 0:
                    value.layers += self.layers - iteration - 1
                    break
            self._assign(value if self.sign > 0 else -value if self.sign < 0 else self._zero())
        else:
            self._assign(self.from_layers(self.log, self.layers, self.sign))
        return self

    def __copy__(self) -> BigNum:
        return self.copy()

    def __deepcopy__(self, memo: dict) -> BigNum:
        value = self.copy()
        memo[id(self)] = value
        return value

    def signed_layers(self) -> int:
        return -self.layers if self.log < 0 else self.layers

    def signed_layers_abs(self) -> int:
        layers = self.signed_layers()
        if self.state == BNState.NORMAL:
            self.log = abs(self.log)
        return layers

    def isnan(self) -> bool:
        return self.state in (BNState.NAN, BNState.INVALID)

    def iszero(self) -> bool:
        return self.state == BNState.ZERO

    def isinf(self) -> bool:
        return self.state == BNState.INF

    def isfinite(self) -> bool:
        return self.state in (BNState.NORMAL, BNState.ZERO)

    def isone(self) -> bool:
        return self.sign == 1 and self.layers == 0 and self.log == 1

    def ispos(self) -> bool:
        return self.sign > 0 and not self.isnan()

    def isneg(self) -> bool:
        return self.sign < 0 and not self.isnan()

    def isint(self) -> bool:
        if self.iszero():
            return True
        if not self.isfinite():
            return False
        if self.layers == 0:
            return self.log.is_integer()
        # At this scale a fractional part is below the representation's resolution.
        return self.log > 0

    def isclose(self, other: BigNum, eps: float = 5e-11, abs_tol: float = 1e-12) -> bool:
        """Compare like-signed numbers in the same layer using the top's tolerance."""
        other = self._ensure_other(other)
        return (
            not self.isnan() and not other.isnan()
            and self.sign == other.sign and self.layers == other.layers
            and math.isclose(self.log, other.log, rel_tol=eps, abs_tol=abs_tol)
        )

    def __bool__(self) -> bool:
        return not self.iszero()

    def to_float(self, percision: bool = True) -> float | None:
        """Convert a finite value to float, or return None on overflow.

        The legacy `percision` flag limits conversion to the direct layer by
        default. Disabling it allows representable powers and underflow to zero.
        """
        if self.iszero():
            return 0.0
        if not self.isfinite():
            return None
        if self.layers == 0:
            return self.sign * self.log
        if percision:
            return None
        if self.layers > 2:
            if self.log > 0:
                return None
            return math.copysign(0.0, self.sign)
        exponent = self._first_log(self)
        if exponent == _FLOAT_MAX_LOG or (
            self.layers == 2 and self.log == _LOG_LAYER_LIMIT and exponent > 0
        ):
            return self.sign * sys.float_info.max
        if exponent > MAX_FLOAT_LOG:
            return None
        return self.sign * (10.0 ** exponent)

    def to_decimal(self) -> Decimal | None:
        if not self.isfinite():
            return None
        if self.layers == 0:
            return Decimal(str(self.to_float()))
        if self.layers > 1:
            return None
        exponent = math.floor(self.log)
        mantissa = Decimal(str(10.0 ** (self.log - exponent))).as_tuple()
        try:
            return Decimal((int(self.sign < 0), mantissa.digits, exponent + mantissa.exponent))
        except (InvalidOperation, OverflowError):
            return None

    def to_int(self, percision: bool = False) -> int | None:
        value = self.to_float(percision)
        return None if value is None else math.trunc(value)

    def __float__(self) -> float:
        if not self.isfinite():
            return math.nan if self.isnan() else math.copysign(math.inf, self.sign)
        value = self.to_float(percision=False)
        if value is None:
            raise OverflowError("BigNum magnitude exceeds float range")
        return value

    def __int__(self) -> int:
        return math.trunc(float(self))

    def __index__(self) -> int:
        if not self.isint():
            raise ValueError("BigNum index must be an integer")
        if self.layers != 0:
            raise OverflowError("BigNum index exceeds exact integer range")
        return int(self)

    def __complex__(self) -> complex:
        value = self.to_float()
        if value is None:
            raise TypeError("BigNum cannot be converted to a finite complex number")
        return complex(value)

    def __trunc__(self) -> int:
        return int(self)

    def __floor__(self) -> int:
        if self.signed_layers() < 0:
            return -1 if self.sign < 0 else 0
        return math.floor(float(self))

    def __ceil__(self) -> int:
        if self.signed_layers() < 0:
            return 1 if self.sign > 0 else 0
        return math.ceil(float(self))

    def __round__(self, ndigits: int | None = None) -> int | BigNum:
        if ndigits is None:
            return round(float(self))
        value = self.to_float(percision=False)
        return self.copy() if value is None else self.from_float(round(value, ndigits))

    def trunc(self) -> BigNum:
        if self.isfinite() and self.signed_layers() <= 0:
            return self.from_int(math.trunc(self))
        return self.copy()

    def floor(self) -> BigNum:
        if self.isfinite() and self.signed_layers() <= 0:
            return self.from_int(math.floor(self))
        return self.copy()

    def ceil(self) -> BigNum:
        if self.isfinite() and self.signed_layers() <= 0:
            return self.from_int(math.ceil(self))
        return self.copy()

    def __pos__(self) -> BigNum:
        return self.copy()

    def __neg__(self) -> BigNum:
        return self._make(self.log, self.layers, -self.sign, self.state)

    def __abs__(self) -> BigNum:
        return self._make(self.log, self.layers, abs(self.sign), self.state)

    def _magnitude(self) -> tuple[int, float]:
        return self.signed_layers(), self.log

    def _compare(self, other: Any) -> int | None:
        other = self._ensure_other(other)
        if self.isnan() or other.isnan():
            return None
        if self.sign != other.sign:
            return 1 if self.sign > other.sign else -1
        if self.iszero():
            return 0
        if self.isinf() or other.isinf():
            return self.sign * (int(self.isinf()) - int(other.isinf()))
        a, b = self._magnitude(), other._magnitude()
        return self.sign * ((a > b) - (a < b))

    def __eq__(self, other: Any) -> bool:
        return self._compare(other) == 0

    def __lt__(self, other: Any) -> bool:
        return self._compare(other) == -1

    def __le__(self, other: Any) -> bool:
        return self._compare(other) in (-1, 0)

    def __gt__(self, other: Any) -> bool:
        return self._compare(other) == 1

    def __ge__(self, other: Any) -> bool:
        return self._compare(other) in (0, 1)

    def _log10_magnitude(self) -> BigNum:
        if self.layers == 0:
            return self.from_float(math.log10(self.log))
        if self.layers == 1:
            return self.from_float(self.log)
        return self.from_layers(abs(self.log), self.layers - 1, -1 if self.log < 0 else 1)

    def log10(self) -> BigNum:
        if not self.ispos():
            return self._nan()
        return self.copy() if self.isinf() else self._log10_magnitude()

    _log10 = log10

    def ln(self) -> BigNum:
        if self.ispos() and self.layers == 0 and self.isfinite():
            return self.from_float(math.log(self.log))
        return self.log10() * LN10

    def log2(self) -> BigNum:
        if self.ispos() and self.layers == 0 and self.isfinite():
            return self.from_float(math.log2(self.log))
        return self.log10() / LOG10_2

    def logn(self, base: BigNum | float = math.e) -> BigNum:
        base = self._ensure_other(base)
        if not base.ispos() or base.isone() or base.isinf():
            return self._nan()
        if not self.ispos() or self.isinf():
            return self.ln() / base.ln()
        if self.layers == base.layers == 0:
            return self.from_float(math.log(self.log, base.log))
        if base.layers == 0 and base.log == 10:
            return self.log10()
        return self.log10() / base.log10()

    def _pow10(self) -> BigNum:
        if self.isnan():
            return self._nan()
        if self.isinf():
            return self.copy() if self.sign > 0 else self._zero()
        if self.iszero():
            return self._one()
        if self.layers == 0:
            return self.from_layers(self.sign * self.log, 1)
        if self.log < 0:
            exponent = self.to_float(percision=False)
            return self.from_float(10.0 ** exponent)
        return self.from_layers(self.sign * self.log, self.layers + 1)

    def exp(self) -> BigNum:
        if self.layers == 0 and self.state == BNState.NORMAL and self.log < 35:
            return self.from_float(math.exp(self.sign * self.log))
        return (self / LN10)._pow10()

    def reciprocal(self) -> BigNum:
        if self.isnan():
            return self._nan()
        if self.iszero():
            return self._inf()
        if self.isinf():
            return self._zero()
        if self.layers == 0:
            return self.from_float(self.sign / self.log)
        return self.from_layers(-self.log, self.layers, self.sign)

    recip = reciprocal

    def __add__(self, other: Any) -> BigNum:
        other = self._ensure_other(other)
        if self.isnan() or other.isnan():
            return self._nan()
        if self.isinf() or other.isinf():
            if self.isinf() and other.isinf() and self.sign != other.sign:
                return self._nan()
            return self.copy() if self.isinf() else other.copy()
        if self.iszero() or other.iszero():
            return other.copy() if self.iszero() else self.copy()
        if self.layers == other.layers == 0:
            return self.from_float(self.sign * self.log + other.sign * other.log)

        large, small = (self, other) if self._magnitude() >= other._magnitude() else (other, self)
        same_sign = large.sign == small.sign
        if not same_sign and large._magnitude() == small._magnitude():
            return self._zero()
        if max(large.layers, small.layers) > 2:
            return large.copy()

        # Compute the first logarithms directly: re-encoding them as BigNums
        # would lose low bits just where cancellation is most sensitive.
        a = self._first_log(large)
        b = self._first_log(small)
        delta = (b - a) * LN10
        if delta < -MAX_SIG * LN10:
            return large.copy()
        if same_sign:
            correction = math.log1p(math.exp(delta)) / LN10
        elif delta < 0:
            correction = math.log(-math.expm1(delta)) / LN10
        else:
            return self._zero()
        return self.from_layers(a + correction, 1, large.sign)

    @staticmethod
    def _first_log(value: BigNum) -> float:
        if value.layers == 0:
            return math.log10(value.log)
        if value.layers == 1:
            return value.log
        return math.copysign(10.0 ** abs(value.log), value.log)

    __radd__ = __add__

    def __sub__(self, other: Any) -> BigNum:
        return self + (-self._ensure_other(other))

    def __rsub__(self, other: Any) -> BigNum:
        return self._ensure_other(other) + (-self)

    def __mul__(self, other: Any) -> BigNum:
        other = self._ensure_other(other)
        if self.isnan() or other.isnan():
            return self._nan()
        if self.iszero() or other.iszero():
            return self._nan() if self.isinf() or other.isinf() else self._zero()
        sign = self.sign * other.sign
        if self.isinf() or other.isinf():
            return self._inf(sign)
        if self.layers == other.layers == 0:
            return self.from_float(sign * (self.log * other.log))
        if self.layers <= 1 and other.layers <= 1:
            return self.from_layers(self._first_log(self) + self._first_log(other), 1, sign)
        magnitude = (self._log10_magnitude() + other._log10_magnitude())._pow10()
        return magnitude if sign > 0 else -magnitude

    __rmul__ = __mul__

    def __truediv__(self, other: Any) -> BigNum:
        other = self._ensure_other(other)
        if self.isnan() or other.isnan() or (self.isinf() and other.isinf()):
            return self._nan()
        if other.iszero():
            return self._nan() if self.iszero() or self.isinf() else self._inf(self.sign)
        if self.iszero() or other.isinf():
            return self._zero()
        if self.isinf():
            return self._inf(self.sign * other.sign)
        if self.layers == other.layers == 0:
            return self.from_float((self.sign * other.sign) * (self.log / other.log))
        return self * other.reciprocal()

    def __rtruediv__(self, other: Any) -> BigNum:
        return self._ensure_other(other) / self

    def __divmod__(self, other: Any) -> tuple[BigNum, BigNum]:
        other = self._ensure_other(other)
        if self.isfinite() and other.isfinite() and not other.iszero():
            if self.layers == other.layers == 0:
                q, r = divmod(self.to_float(), other.to_float())
                return self.from_float(q), self.from_float(r)
            if abs(self) == abs(other):
                return self.from_int(self.sign * other.sign), self._zero()
            if abs(self) < abs(other):
                if self.iszero() or self.sign == other.sign:
                    return self._zero(), self.copy()
                return self.from_int(-1), self + other

        q = self / other
        if q.isfinite() and q.layers > 0 and q.log > 0:
            if BNConfig.get(2):
                decimal = q.to_decimal()
                if decimal is not None:
                    q = self.from_int(int(decimal.to_integral_value(rounding=ROUND_FLOOR)))
            elif not BNConfig.get(1):
                value = q.to_int()
                if value is not None:
                    q = self.from_int(value)
            return q, self._nan()
        q = q.floor()
        if not self.isfinite() or not other.isfinite() or other.iszero() or not q.isfinite():
            return q, self._nan()
        r = self - q * other
        if r.iszero() or (r.sign == other.sign and abs(r) < abs(other)):
            return q, r
        return q, self._nan()

    def __rdivmod__(self, other: Any) -> tuple[BigNum, BigNum]:
        return divmod(self._ensure_other(other), self)

    def __floordiv__(self, other: Any) -> BigNum:
        return divmod(self, other)[0]

    def __rfloordiv__(self, other: Any) -> BigNum:
        return divmod(self._ensure_other(other), self)[0]

    def __mod__(self, other: Any) -> BigNum:
        return divmod(self, other)[1]

    def __rmod__(self, other: Any) -> BigNum:
        return divmod(self._ensure_other(other), self)[1]

    @staticmethod
    def fast_parity(e: BigNum) -> int | None:
        if e.layers == 0 and e.isint():
            return int(e) & 1
        return None

    def __pow__(self, exponent: Any, modulo: Any = None) -> BigNum:
        if modulo is not None:
            raise TypeError("BigNum does not support modular exponentiation")
        # A Python int retains parity even when its BigNum approximation does not.
        parity = exponent & 1 if isinstance(exponent, int) else None
        exponent = self._ensure_other(exponent)
        if self.isnan() or exponent.isnan():
            return self._nan()
        if exponent.iszero():
            return self._nan() if self.iszero() else self._one()
        if self.iszero():
            return self._zero() if exponent.sign > 0 else self._inf()
        if self.isone():
            return self._one()

        negative_result = False
        if self.sign < 0:
            if parity is None:
                parity = self.fast_parity(exponent)
            if parity is None:
                return self._nan()
            negative_result = parity == 1

        base = abs(self)
        if exponent.isinf():
            grows = (base > 1) == (exponent.sign > 0)
            return self._inf() if grows else self._zero()
        if base.isinf():
            magnitude = base if exponent.sign > 0 else self._zero()
        elif base.isone():
            magnitude = base
        else:
            direct = None
            if base.layers == exponent.layers == 0:
                try:
                    direct = math.pow(base.log, exponent.sign * exponent.log)
                except OverflowError:
                    pass
            if direct is not None and _DIRECT_MINIMUM <= direct <= _DIRECT_LIMIT:
                magnitude = self.from_float(direct)
            else:
                magnitude = (base.log10() * exponent)._pow10()
        return -magnitude if negative_result else magnitude

    def __rpow__(self, other: Any) -> BigNum:
        return self._ensure_other(other) ** self

    def __matmul__(self, height: BigNum | float) -> BigNum:
        return self.tetrate(height)

    def __rmatmul__(self, base: Any) -> BigNum:
        return self._ensure_other(base).tetrate(self)

    def _decimal_shift(self, places: Any, direction: int) -> BigNum:
        count = self._ensure_other(places)
        if not count.isint() or count.sign < 0:
            raise ValueError("decimal shift count must be a nonnegative integer")
        if count.iszero() or not self.isfinite() or self.iszero():
            return self.copy()
        if self.layers == count.layers == 0 and count.log < 16:
            scale = 10.0 ** count.log
            return self.from_float(self.sign * (self.log * scale if direction > 0 else self.log / scale))
        factor = (count if direction > 0 else -count)._pow10()
        return self * factor

    def __lshift__(self, places: Any) -> BigNum:
        return self._decimal_shift(places, 1)

    def __rshift__(self, places: Any) -> BigNum:
        return self._decimal_shift(places, -1)

    def __invert__(self) -> BigNum:
        if self.iszero():
            raise ZeroDivisionError("cannot take reciprocal of zero")
        return self.reciprocal()

    def __iadd__(self, other: Any) -> BigNum:
        self._assign(self + other)
        return self

    def __isub__(self, other: Any) -> BigNum:
        self._assign(self - other)
        return self

    def __imul__(self, other: Any) -> BigNum:
        self._assign(self * other)
        return self

    def __itruediv__(self, other: Any) -> BigNum:
        self._assign(self / other)
        return self

    def __ifloordiv__(self, other: Any) -> BigNum:
        self._assign(self // other)
        return self

    def __imod__(self, other: Any) -> BigNum:
        self._assign(self % other)
        return self

    def __ipow__(self, other: Any) -> BigNum:
        self._assign(self ** other)
        return self

    def __imatmul__(self, other: Any) -> BigNum:
        self._assign(self @ other)
        return self

    def __ilshift__(self, other: Any) -> BigNum:
        self._assign(self << other)
        return self

    def __irshift__(self, other: Any) -> BigNum:
        self._assign(self >> other)
        return self

    def sqrt(self) -> BigNum:
        if self.sign < 0:
            return self._nan()
        if self.layers == 0 and self.state == BNState.NORMAL:
            return self.from_float(math.sqrt(self.log))
        return self.root(2)

    def cbrt(self) -> BigNum:
        if self.layers == 0 and self.state == BNState.NORMAL:
            return self.from_float(math.cbrt(self.sign * self.log))
        return self.root(3)

    def root(self, n: Any) -> BigNum:
        degree = self._ensure_other(n)
        if self.isnan() or degree.isnan() or degree.iszero():
            return self._nan()
        if self.sign < 0:
            parity = n & 1 if isinstance(n, int) else self.fast_parity(degree)
            if parity != 1:
                return self._nan()
            return -(abs(self) ** degree.reciprocal())
        return self ** degree.reciprocal()

    def iterated_pow(self, exponent: BigNum | float, iter: int) -> BigNum:
        count = int(iter)
        if count < 0 or count != iter:
            raise ValueError("iteration count must be a nonnegative integer")
        result = self.copy()
        for _ in range(count):
            result **= exponent
        return result

    def _float_function(self, function) -> float:
        value = self.to_float(percision=False)
        if value is None:
            if self.isnan():
                return math.nan
            if self.isfinite() and function in (math.asinh, math.acosh):
                if function is math.acosh and self.sign < 0:
                    return math.nan
                # Beyond binary64 range, asinh(x) and acosh(x) differ from
                # ln(2*abs(x)) by much less than one output ulp.
                logarithm = abs(self).ln().to_float(percision=False)
                result = math.inf if logarithm is None else logarithm + math.log(2)
                return math.copysign(result, self.sign) if function is math.asinh else result
            value = math.copysign(math.inf, self.sign)
        try:
            return function(value)
        except ValueError:
            return math.nan
        except OverflowError:
            return math.copysign(math.inf, value) if function is math.sinh else math.inf

    def sin(self) -> float:
        return self._float_function(math.sin)

    def cos(self) -> float:
        return self._float_function(math.cos)

    def tan(self) -> float:
        return self._float_function(math.tan)

    def arcsin(self) -> float:
        return self._float_function(math.asin)

    def arccos(self) -> float:
        return self._float_function(math.acos)

    def arctan(self) -> float:
        return self._float_function(math.atan)

    def sinh(self) -> float:
        return self._float_function(math.sinh)

    def cosh(self) -> float:
        return self._float_function(math.cosh)

    def tanh(self) -> float:
        return self._float_function(math.tanh)

    def asinh(self) -> float:
        return self._float_function(math.asinh)

    def acosh(self) -> float:
        return self._float_function(math.acosh)

    def atanh(self) -> float:
        return self._float_function(math.atanh)

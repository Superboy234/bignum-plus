"""Text, formatting, and serialization for layered numbers."""

from __future__ import annotations

import math
import re
import sys
from decimal import Decimal, InvalidOperation
from typing import TYPE_CHECKING

from ._constants import (
    BNConfig,
    BNState,
    LOG10_UPPER,
    MAX_FLOAT_LOG,
    MODES,
    SIGN_TABLE,
    T11_K,
    T11_U,
    T12,
    T13,
    T2_UNIT,
)

if TYPE_CHECKING:
    from ._core import BigNum


_DIGITS = r"\d(?:_?\d)*"
_INTEGER_RE = re.compile(rf"[+-]?{_DIGITS}")
_NUMBER = rf"(?:{_DIGITS}(?:\.(?:{_DIGITS})?)?|\.{_DIGITS})"
_SCIENTIFIC = rf"{_NUMBER}(?:e[+-]?{_DIGITS})?"
_DECIMAL_RE = re.compile(_SCIENTIFIC)
_EXPONENT_RE = re.compile(rf"[+-]?{_SCIENTIFIC}")
_F_RE = re.compile(rf"(?P<top>{_SCIENTIFIC})?\s*f\s*(?P<layers>[+-]?{_DIGITS})")
_HYPER_E_RE = re.compile(rf"e(?P<top>{_SCIENTIFIC})\s*#\s*(?P<layers>[+-]?{_DIGITS})")
_FORMAT_RE = re.compile(r"([<>^])?([0-9]+)?(.*)", flags=re.DOTALL)
_ALIGN_RE = re.compile(rf"([+-]?{_SCIENTIFIC})(.*)", flags=re.IGNORECASE)
_SUFFIX_EXPONENT_LIMIT = 3 + 1000 * (T2_UNIT[0][1] - 3)


class BigNumCodec:
    """Expose the BigNum text and persistence APIs."""

    __slots__ = ()

    @classmethod
    def from_str(cls, s: str) -> BigNum:
        """Parse a decimal, e-expression, layered form, or special value."""
        if not isinstance(s, str):
            return cls._nan()
        try:
            return cls._parse_text(s.strip().lower())
        except (OverflowError, RecursionError, ValueError):
            return cls._nan()

    @classmethod
    def _parse_text(cls, text: str) -> BigNum:
        if not text:
            return cls._zero()
        sign = -1 if text.startswith("-") else 1
        if text[0] in "+-":
            text = text[1:].lstrip()
        if not text or text[0] in "+-" or text == "nan":
            return cls._nan()
        if text in {"inf", "infinity", "∞"}:
            return cls._inf(sign)

        layer_match = _F_RE.fullmatch(text) or _HYPER_E_RE.fullmatch(text)
        if layer_match:
            layers = int(layer_match["layers"])
            return cls._parse_layered(layer_match["top"] or "1", layers, sign)

        if _DECIMAL_RE.fullmatch(text):
            number = cls._parse_decimal(text, sign)
            if number is not None:
                return number

        for arrow, operation in (("^^^", "pentate"), ("^^", "tetrate")):
            if arrow in text:
                base, _, rest = text.partition(arrow)
                height, separator, payload = rest.partition(";")
                base, height, payload = base.strip(), height.strip(), payload.strip()
                if not base or not height or (separator and not payload):
                    return cls._nan()
                if _INTEGER_RE.fullmatch(height):
                    height_value = int(height)
                else:
                    parsed_height = cls._parse_text(height)
                    height_value = float(parsed_height)
                method = getattr(cls._parse_text(base), operation)
                payload_value = cls._parse_text(payload) if separator else None
                number = method(height_value, payload=payload_value)
                return -number if sign < 0 else number

        f_top, f_separator, f_layers = text.partition("f")
        if text.startswith("10^(") and text.endswith(")"):
            exponent = text[4:-1].strip()
            if not exponent:
                return cls._nan()
            number = cls._parse_text(exponent)._pow10()
        elif text.startswith("e"):
            tail = text.lstrip("e")
            count = len(text) - len(tail)
            tail = tail.lstrip()
            if not tail:
                return cls._nan()
            if count == 1 and _EXPONENT_RE.fullmatch(tail) and math.isfinite(top := float(tail)):
                return cls.from_layers(top, 1, sign)
            number = cls._parse_text(tail)
            for _ in range(count):
                number = number._pow10()
        elif f_separator and (not f_top.strip() or _DECIMAL_RE.fullmatch(f_top.strip())):
            layer_expression = f_layers.strip()
            if not layer_expression:
                return cls._nan()
            layer_count = cls._parse_text(layer_expression)
            if layer_count.isinf():
                number = cls._inf() if layer_count.sign > 0 else cls._zero()
            elif not layer_count.isint():
                return cls._nan()
            else:
                layers = layer_count.to_int()
                if layers is None:
                    return cls._inf(sign) if layer_count.sign > 0 else cls._zero()
                return cls._parse_layered(f_top.strip() or "1", layers, sign)
        elif "e" in text:
            mantissa, _, exponent = text.partition("e")
            if not mantissa.strip() or not exponent.strip():
                return cls._nan()
            mantissa = cls._parse_text(mantissa.strip())
            exponent = cls._parse_text(exponent.strip())
            number = mantissa * exponent._pow10()
        else:
            return cls._nan()
        return -number if sign < 0 else number

    @classmethod
    def _parse_layered(cls, magnitude: str, layers: int, sign: int) -> BigNum:
        top = float(magnitude)
        if math.isfinite(top) and (layers != 0 or top != 0.0):
            return cls.from_layers(-top if layers < 0 else top, abs(layers), sign)
        # An F coefficient may itself exceed the range of a native float.
        inner = cls._parse_text(magnitude)
        if not inner.isfinite() or inner.iszero():
            return inner if sign > 0 else -inner
        top = -inner.log if layers < 0 else inner.log
        return cls.from_layers(top, abs(layers) + inner.layers, sign)

    @classmethod
    def _parse_decimal(cls, text: str, sign: int) -> BigNum | None:
        value = float(text)
        if math.isfinite(value) and value >= sys.float_info.min:
            return cls.from_float(sign * value)
        # Decimal extracts a small coefficient and the full decimal exponent when
        # binary float would overflow or lose significant digits to underflow.
        try:
            decimal = Decimal(text)
        except InvalidOperation:
            return None
        if decimal.is_zero():
            return cls._zero()
        digits = decimal.as_tuple().digits[:17]
        coefficient = int("".join(map(str, digits))) / 10 ** (len(digits) - 1)
        top = decimal.adjusted() + math.log10(coefficient)
        return cls.from_layers(top, 1, sign)

    @staticmethod
    def _fastlog(s: str) -> float | None:
        """Return the logarithm of a positive decimal within float range."""
        if not isinstance(s, str) or not _EXPONENT_RE.fullmatch(text := s.strip().lower()):
            return None
        value = float(text)
        return math.log10(value) if math.isfinite(value) and value > 0 else None

    @classmethod
    def from_json(cls, data: dict) -> BigNum:
        """Read the four-field record, including legacy non-finite floats."""
        if not isinstance(data, dict):
            raise TypeError("BigNum.from_json expects a dict")
        top = float(data.get("log", "-Infinity"))
        raw_layers = data.get("layers", 0)
        layers = int(raw_layers)
        if layers < 0 or (not isinstance(raw_layers, str) and raw_layers != layers):
            raise ValueError("BigNum JSON layers must be a non-negative integer")
        raw_sign = data.get("sign", 1)
        sign = 1 if raw_sign is None else int(raw_sign)
        if math.isnan(top):
            if data.get("state") == "INVALID":
                return cls._make(math.nan, 0, 0, BNState.INVALID)
            return cls._nan()
        if top == -math.inf or sign == 0:
            return cls._zero()
        if top == math.inf:
            return cls._inf(sign)
        return cls.from_layers(top, layers, sign)

    def to_json(self) -> dict:
        """Serialize the four fields with JSON-safe non-finite sentinels."""
        number = self.copy().update_self()
        top = number.log
        if math.isnan(top):
            top = "NaN"
        elif top == math.inf:
            top = "Infinity"
        elif top == -math.inf:
            top = "-Infinity"
        return {
            "log": top,
            "layers": number.layers,
            "sign": number.sign,
            "state": number.state.name,
        }

    def __getstate__(self) -> dict:
        return self.to_json()

    def __setstate__(self, state: dict) -> None:
        self._assign(type(self).from_json(state))

    def __reduce__(self):
        return type(self).from_json, (self.to_json(),)

    def __repr__(self) -> str:
        sign = SIGN_TABLE.get(self.sign, "?")
        return f"BigNum(layers={self.layers}, log={self.log}, state={self.state.name}, sign={sign})"

    def __str__(self) -> str:
        """Return a round-trippable representation of the stored value."""
        if BNConfig.get(3):
            return repr(self)
        special = self._special_text()
        if special is not None:
            return special
        sign = "-" if self.sign < 0 else ""
        if self.layers == 0:
            return f"{sign}{self.log!r}"
        if self.layers == 1:
            return f"{sign}e{self.log!r}"
        return self.f_notation().lstrip("+")

    def __format__(self, spec: str) -> str:
        """Format using [alignment][width][mode], or r for the repr."""
        if not spec:
            return str(self)
        if spec == "r":
            return repr(self)
        alignment, width, mode = _FORMAT_RE.fullmatch(spec).groups()
        return self.format(
            mode or "standard",
            align=width is not None,
            num_width=int(width) if width is not None else 5,
            align_mode=alignment or "<",
        )

    def _special_text(self) -> str | None:
        if self.isnan():
            return "NaN"
        if self.iszero():
            return "0"
        if self.isinf():
            return "-Infinity" if self.sign < 0 else "Infinity"
        return None

    def format(
        self,
        mode: str | int = "standard",
        *,
        align: bool = False,
        num_width: int = 5,
        align_mode: str = "<",
    ) -> str:
        """Display a rounded normal, scientific, suffix, Hyper-E, or F form."""
        value = self._special_text()
        if value is None:
            value = self._format_mode(mode).lstrip("+")
            if self.sign < 0 and not value.startswith("-") and value != "N/A":
                value = "-" + value
        if not align:
            return value
        numeric = _ALIGN_RE.fullmatch(value)
        if numeric:
            number, suffix = numeric.groups()
            return f"{number:{align_mode}{num_width}}{suffix}"
        return f"{value:{align_mode}{num_width}}"

    @staticmethod
    def _normalize_mode(mode: str | int) -> int:
        if isinstance(mode, int):
            return min(6, max(0, mode))
        if isinstance(mode, str):
            return MODES.get(mode.strip().lower().replace(" ", "_"), 3)
        return 0

    def _format_mode(self, mode: str | int) -> str:
        mode = self._normalize_mode(mode)
        if mode == 0:
            return "N/A"
        if mode == 1:
            if self.layers == 0 and self.log >= 0.00005:
                return f"{self.log:.4f}"
            if self.layers == 1 and -2 < self.log < MAX_FLOAT_LOG:
                return f"{10.0 ** self.log:.2f}"
            return self.scientific_notation()
        if mode == 2:
            return self.scientific_notation()
        if mode == 5:
            return self.hyperE_notation() if self.layers > 1 else self.scientific_notation()
        if mode == 6:
            return self.f_notation() if self.layers > 1 else self.scientific_notation()
        if self.layers == 0 and 0.00005 <= self.log < 1000:
            fixed = f"{self.log:.4f}"
            if fixed != "1000.0000":
                return fixed
        if self.layers <= 1 or self.layers == 2 and abs(self.log) < LOG10_UPPER:
            return self._format_tiered_suffix()
        return self._format_shorthand_exponent()

    def scientific_notation(self) -> str:
        """Display a normalized decimal mantissa and exponent where practical."""
        special = self._special_text()
        if special is not None:
            return special
        exponent = self._display_log10(limit=6.0)
        if exponent is None:
            return self.f_notation().lstrip("+")
        power = math.floor(exponent)
        mantissa = f"{10.0 ** (exponent - power):.2f}"
        if mantissa == "10.00":
            mantissa = "1.00"
            power += 1
        sign = "-" if self.sign < 0 else ""
        return f"{sign}{mantissa}e{power}"

    def f_notation(self) -> str:
        """Encode sign, top magnitude, and signed layer count in F notation."""
        special = self._special_text()
        if special is not None:
            return special
        value_sign = SIGN_TABLE[self.sign]
        layer_sign = "-" if self.log < 0 else "+"
        return f"{value_sign}{abs(self.log)!r}F{layer_sign}{self.layers}"

    def hyperE_notation(self) -> str:
        """Encode sign, top magnitude, and signed layer count in Hyper-E form."""
        special = self._special_text()
        if special is not None:
            return special
        value_sign = SIGN_TABLE[self.sign]
        layer_sign = "-" if self.log < 0 else "+"
        return f"{value_sign}E{abs(self.log)!r}#{layer_sign}{self.layers}"

    def _display_log10(self, *, limit: float) -> float | None:
        if self.layers == 0:
            return math.log10(self.log)
        if self.layers == 1:
            return self.log
        if self.layers == 2 and abs(self.log) < limit:
            return math.copysign(10.0 ** abs(self.log), self.log)
        return None

    @staticmethod
    def _t1_suffix(exponent: int, pure: bool, *, context: str = "final") -> str:
        if exponent < 3 or exponent >= 3003:
            return ""
        group = exponent // 3 if context == "t2" else (exponent - 3) // 3
        if group == 1 and context == "t2":
            return ""
        hundreds, remainder = divmod(group, 100)
        tens, ones = divmod(remainder, 10)
        table = T11_U if context == "t2" or pure or group >= 10 else T11_K
        return f"{table[ones]}{T12[tens]}{T13[hundreds]}"

    def _t2_suffix(self, exponent: int) -> str:
        if exponent < 3:
            return ""
        remainder = (exponent - 3) // 3
        parts = []
        for suffix, limit in T2_UNIT:
            amount, remainder = divmod(remainder, (limit - 3) // 3)
            if amount:
                parts.append(f"{self._t1_suffix(amount * 3, pure=True, context='t2')}{suffix}")
        parts.append(self._t1_suffix(remainder * 3 + 3, pure=bool(parts)))
        return "".join(parts)

    def _format_tiered_suffix(self) -> str:
        exponent = self._display_log10(limit=LOG10_UPPER)
        if exponent is None or exponent < 0:
            return self.scientific_notation()
        if exponent >= _SUFFIX_EXPONENT_LIMIT:
            return self._format_shorthand_exponent()
        power = 3 * (math.floor(exponent) // 3)
        mantissa = f"{10.0 ** (exponent - power):.3g}"
        if float(mantissa) >= 1000:
            mantissa = "1"
            power += 3
        if power >= _SUFFIX_EXPONENT_LIMIT:
            return self._format_shorthand_exponent()
        suffix = self._t2_suffix(power)
        return f"{mantissa} {suffix}" if suffix else mantissa

    def _format_shorthand_exponent(self) -> str:
        return self.f_notation().lstrip("+")

"""Numeric input validation shared by local tabular-data skills."""

import math


def finite_float(value: str | float | int | None, column: str, *, minimum: float | None = None) -> float:
    """Parse a finite measurement, optionally enforcing a field-specific minimum."""
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"Column {column} must be numeric") from exc
    if not math.isfinite(number):
        raise ValueError(f"Column {column} must be finite")
    # A negative decimal can underflow to -0.0 during float conversion.
    below_minimum = minimum is not None and number < minimum
    if minimum == 0 and number == 0 and math.copysign(1, number) < 0:
        mantissa = str(value).lower().split("e", 1)[0]
        below_minimum = any(int(digit) != 0 for digit in mantissa if digit.isdecimal())
    if below_minimum:
        raise ValueError(f"Column {column} must be >= {minimum:g}")
    return number

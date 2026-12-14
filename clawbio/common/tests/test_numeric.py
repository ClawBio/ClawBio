"""Issue #1162: finite measurements; an optional lower bound for count fields."""

import math

import pytest
from hypothesis import example, given, strategies as st


@given(value=st.floats(allow_nan=True, allow_infinity=True), bounded=st.booleans())
@example(value=float("nan"), bounded=False)
@example(value=float("inf"), bounded=True)
@example(value=-0.5, bounded=True)
def test_finite_float_preserves_only_valid_values(value, bounded):
    from clawbio.common.numeric import finite_float

    minimum = 0.0 if bounded else None
    if not math.isfinite(value) or (bounded and value < 0):
        with pytest.raises(ValueError, match="Column measurement"):
            finite_float(str(value), "measurement", minimum=minimum)
    else:
        assert finite_float(str(value), "measurement", minimum=minimum) == value


@pytest.mark.parametrize("value", ["", "nope", None])
def test_finite_float_preserves_numeric_error_contract(value):
    from clawbio.common.numeric import finite_float

    with pytest.raises(ValueError, match="Column measurement must be numeric"):
        finite_float(value, "measurement")


@pytest.mark.parametrize("value", ["-1e-400", "-0.0001e-999", "-1e-999999999999999999999"])
def test_negative_underflow_is_not_a_nonnegative_count(value):
    from clawbio.common.numeric import finite_float

    with pytest.raises(ValueError, match="must be >= 0"):
        finite_float(value, "count", minimum=0)


def test_signed_zero_is_a_valid_count():
    from clawbio.common.numeric import finite_float

    assert finite_float("-0.0", "count", minimum=0) == 0


@pytest.mark.parametrize("value", ["1e-999999999999999999999", "-0e-999999999999999999999"])
def test_extreme_exponents_do_not_break_zero_parsing(value):
    from clawbio.common.numeric import finite_float

    assert finite_float(value, "count", minimum=0) == 0

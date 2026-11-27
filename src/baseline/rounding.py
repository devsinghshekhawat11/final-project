"""Exact rounding of percentages from integer counts (no floating-point ties)."""
from __future__ import annotations


def pct_half_up(num: int, den: int):
    """round-half-up of 100*num/den to an integer, computed exactly. None if den == 0 (undefined)."""
    if den == 0:
        return None
    return (200 * int(num) + int(den)) // (2 * int(den))


def pct_half_even(num: int, den: int):
    """round-half-even (banker's rounding) of 100*num/den, computed exactly."""
    if den == 0:
        return None
    q, r = divmod(100 * int(num), int(den))
    if 2 * r > den or (2 * r == den and q % 2 == 1):
        return q + 1
    return q


def is_tie(num: int, den: int) -> bool:
    """True if 100*num/den is exactly x.5, the only case where the two rules can differ."""
    return den != 0 and (200 * int(num)) % (2 * int(den)) == int(den)


def fmt_rate(v) -> str:
    """Display rule for undefined rates."""
    return "–" if v is None else str(v)

"""Exact cover values for a path of three residue-class families."""
from math import gcd

__all__ = ["minimum_holes", "maximum_coverage"]


def _deficit_classes(length: int, width: int, quota: int) -> list[tuple[int, int]]:
    full, partial = divmod(quota, width)
    empty = length - full - bool(partial)
    classes = []
    if empty:
        classes.append((width, empty))
    if partial:
        classes.append((width - partial, 1))
    return classes


def _evaluate(
    l: int, r: int, A: int, B: int, C: int, a: int, b: int, c: int, periods: int
) -> tuple[int, int]:
    if any(type(value) is not int for value in (l, r, A, B, C, a, b, c, periods)):
        raise TypeError("factors, quotas, and periods must be integers")
    if min(l, r, A, B, C) < 1:
        raise ValueError("all five factors must be positive")
    if periods < 0:
        raise ValueError("periods must be nonnegative")
    if (
        gcd(l, r) != 1
        or gcd(A, B) != 1
        or gcd(A, C) != 1
        or gcd(B, C) != 1
        or gcd(l * r, A * B * C) != 1
    ):
        raise ValueError("the five factors must be pairwise coprime")
    if not (0 <= a <= l * A and 0 <= b <= l * r * B and 0 <= c <= r * C):
        raise ValueError("each quota must fit its modulus")

    period = l * r * A * B * C
    if periods == 0:
        return 0, 0

    atoms_by_weight: dict[int, int] = {}
    for left, left_count in _deficit_classes(l, A, a):
        for right, right_count in _deficit_classes(r, C, c):
            weight = left * right
            multiplicity = B * left_count * right_count
            atoms_by_weight[weight] = atoms_by_weight.get(weight, 0) + multiplicity

    # At each positive weight, charge the layers since the preceding weight.
    active = sum(atoms_by_weight.values())
    previous = holes = 0
    for weight, multiplicity in sorted(atoms_by_weight.items()):
        holes += (weight - previous) * max(0, active - b)
        active -= multiplicity
        previous = weight

    return periods * period, periods * holes


def minimum_holes(
    l: int, r: int, A: int, B: int, C: int, a: int, b: int, c: int,
    *, periods: int = 1,
) -> int:
    """Return the attainable minimum uncovered count.

    The moduli are l*A, l*r*B, and r*C, and their exact phase quotas
    are a, b, and c. The positive factors l, r, A, B, C must be pairwise
    coprime. The result counts holes across the specified number of
    complete common periods. This function returns a value, not phases.
    """
    return _evaluate(l, r, A, B, C, a, b, c, periods)[1]


def maximum_coverage(
    l: int, r: int, A: int, B: int, C: int, a: int, b: int, c: int,
    *, periods: int = 1,
) -> int:
    """Return the attainable maximum covered count for the same input."""
    size, holes = _evaluate(l, r, A, B, C, a, b, c, periods)
    return size - holes

"""Proven coefficient row spaces and operation-count rounding certificates."""

from fractions import Fraction
from functools import lru_cache

import numpy as np


def gamma(operations):
    """Upward bound for k roundings, unit roundoff 2**-53."""
    k = np.asarray(operations, float)
    if np.any(k < 0) or np.any(k * 2.0**-53 >= 1):
        raise ValueError("BAD_INPUT: rounding operation count")
    return np.nextafter(k * 2.0**-53 / (1 - k * 2.0**-53), np.inf)


def positive_dot(a, b):
    """Upper bound for a nonnegative dot, including gradual underflow.

    A q-term dot needs at most 2*q-1 scalar roundings (FMA needs fewer).
    Hence exact_dot <= (computed_dot + k*tiny_round)/(1-gamma(k)). Apply outward
    rounding also to this bound. This replaces per-product Python loops;
    it does not change the proved coefficient space or statistical weights.
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    if (a.ndim != 2 or b.ndim != 2 or a.shape[1] != b.shape[1] or
            np.any(a < 0) or np.any(b < 0) or
            not np.isfinite(a).all() or not np.isfinite(b).all()):
        raise ValueError("BAD_INPUT: nonnegative dot")
    if a.shape[1] == 0:
        return np.zeros((len(a), len(b)))
    k = 2*a.shape[1]-1
    with np.errstate(over="ignore", invalid="ignore"):
        result = a @ b.T
    if not np.isfinite(result).all():
        raise ValueError("BAD_INPUT: dot overflow")
    numerator = np.nextafter(result+k*np.nextafter(0., 1.), np.inf)
    denominator = np.nextafter(1-gamma(k), -np.inf)
    return np.nextafter(numerator/denominator, np.inf)


def certify(n, d, proof, *, return_bounds=False):
    """Validate both moment arrays before zero filtering or quotienting.

    Supplied primitive floats are exact inputs to this certificate. Their
    construction errors, when needed, must be explicit in error_N/error_D.
    Counts describe the actual arithmetic that formed each output channel.
    The independent dot uses at most 2*q-1 operations per channel. Bounds also
    include subnormal rounding and the final verification subtraction.
    """
    c = np.asarray(proof["coefficients"], float)
    if c.ndim != 2 or not np.isfinite(c).all():
        raise ValueError("BAD_INPUT: coefficients")
    reports = []
    arrays = []
    for name, observed in (("N", n), ("D", d)):
        raw = np.asarray(proof["raw_" + name], float)
        error = np.asarray(proof.get("error_" + name, np.zeros_like(raw)), float)
        counts = np.asarray(proof["operations_" + name], int)
        observed = np.asarray(observed, float)
        if (raw.ndim != 2 or raw.shape[1] != c.shape[1] or
                error.shape != raw.shape or np.any(error < 0) or
                observed.shape != (len(raw), len(c)) or counts.shape != (len(c),) or
                not np.isfinite(raw).all() or not np.isfinite(error).all() or
                not np.isfinite(observed).all()):
            raise ValueError("BAD_INPUT: coefficient certificate")
        predicted = raw @ c.T
        absolute_sum = positive_dot(abs(raw), abs(c))
        reference_count = max(0, 2 * c.shape[1] - 1)
        magnitude = np.asarray(proof.get("magnitude_" + name, absolute_sum), float)
        if magnitude.shape != observed.shape or not np.isfinite(magnitude).all() or np.any(magnitude < 0):
            raise ValueError("BAD_INPUT: expression magnitude")
        bound = np.nextafter(magnitude * gamma(counts), np.inf)
        bound = np.nextafter(bound + absolute_sum * gamma(reference_count), np.inf)
        bound = np.nextafter(bound + positive_dot(error, abs(c)), np.inf)
        bound = np.nextafter(bound + gamma(1) * (abs(observed) + abs(predicted)), np.inf)
        subnormal = (counts + reference_count + c.shape[1] + 1) * np.nextafter(0., 1.)
        bound = np.nextafter(bound + subnormal, np.inf)
        residual = abs(observed - predicted)
        if not np.isfinite(predicted).all() or not np.isfinite(bound).all():
            raise ValueError("BAD_INPUT: certificate overflow")
        if np.any(residual > bound):
            row, column = np.argwhere(residual > bound)[0]
            raise ValueError("MOMENT_IDENTITY_VIOLATION: " + name +
                             " row=" + str(row) + " column=" + str(column))
        reports.append(dict(moment=name, max_absolute_residual=float(residual.max(initial=0)),
                            max_rounding_bound=float(bound.max(initial=0))))
        arrays.append(bound)
    return (reports, tuple(arrays)) if return_bounds else reports


@lru_cache(maxsize=128)
def _basis(rows):
    """Exact rational elimination; no empirical covariance or tolerance."""
    rational = [[Fraction(x) for x in row] for row in rows]
    keys = []
    for row in rational:
        first = next((x for x in row if x), None)
        keys.append(tuple(x / first for x in row) if first else tuple(row))
    order = sorted(range(len(rows)), key=lambda i: (keys[i], tuple(rational[i])))
    echelon, selected = [], []
    for i in order:
        row = rational[i].copy()
        for pivot, base in echelon:
            factor = row[pivot]
            if factor:
                row = [a - factor*b for a, b in zip(row, base)]
        pivot = next((j for j, value in enumerate(row) if value), None)
        if pivot is not None:
            factor = row[pivot]
            echelon.append((pivot, [x/factor for x in row]))
            selected.append(i)
    return tuple(selected)


def exact_basis(coefficients):
    """Canonical ordering of a subset spanning every proven coefficient row."""
    c = np.asarray(coefficients, float)
    if c.ndim != 2 or not np.isfinite(c).all():
        raise ValueError("BAD_INPUT: coefficients")
    return np.asarray(_basis(tuple(tuple(row) for row in c)), dtype=int)

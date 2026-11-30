from fractions import Fraction
from operator import index


UNIT_ROUNDOFF = Fraction(1, 1 << 53)
ARITHMETIC_ALLOWANCE = 8


def shape_depth(terms_per_frame, frames_per_chain, chains):
    values = tuple(index(value) for value in (terms_per_frame, frames_per_chain, chains))
    if min(values) < 1 or sum(values)+ARITHMETIC_ALLOWANCE >= 1 << 53:
        raise ValueError('COMPATIBILITY_UNRESOLVED: invalid summation shape')
    return sum(values)+ARITHMETIC_ALLOWANCE


def resolution(mean_n, denominator_scale, theta, operations):
    mu = index(operations)*UNIT_ROUNDOFF
    if not 0 < mu < 1:
        raise ValueError('COMPATIBILITY_UNRESOLVED: invalid summation depth')
    scale_d = Fraction(float(denominator_scale))
    if scale_d < 0:
        raise ValueError('COMPATIBILITY_UNRESOLVED: negative D scale')
    scale = abs(Fraction(float(mean_n))) + abs(Fraction(float(theta)))*scale_d
    return mu*scale/(1-mu)


def score_squared(numerator, variance_upper, tau):
    denominator = max(variance_upper, tau*tau)
    if not denominator and numerator:
        raise ValueError('COMPATIBILITY_UNRESOLVED: nonzero residual with zero resolution')
    return numerator*numerator/denominator if denominator else Fraction(0)

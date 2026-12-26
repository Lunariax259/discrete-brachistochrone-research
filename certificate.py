"""Rational enclosure of the angular boundary problem at release from rest.

Generate a trial sequence by a floating-point iteration. Verify it from
scratch using fractions and directed integer rounding. No external packages.
"""
from fractions import Fraction as Q
from math import isqrt

A, C = Q(1, 96), Q(1, 1152)
GRID, SCALE = 10**13, 10**24


def propose(count, alpha=Q(0)):
    """A candidate only. Convergence of this iteration is not assumed."""
    d = [1.0] * count
    for _ in range(40):
        mids, x = [], float(alpha)
        for h in d:
            mids.append(x + h / 2)
            x += h
        tail = 0.0
        for i in reversed(range(count)):
            h, m = d[i], mids[i]
            grad = 3*(h*h-1) + (5*h**4/m**2 - h**5/m**3 - tail)/12
            tail += 2*h**5/m**3
            d[i] -= 0.13*grad
    return [Q(round(h*GRID), GRID) for h in d]


def floor_scaled(x):
    return x.numerator*SCALE // x.denominator


def enclose(trial, alpha=Q(0)):
    """All arithmetic here and in the reported bounds is exact."""
    if not trial or any(type(d) != Q or d < Q(1, 2) for d in trial):
        raise ValueError("Expected positive rational trial gaps >= 1/2")
    if type(alpha) != Q or alpha < 0:
        raise ValueError('Need rational alpha >= 0')
    s, value, parts = alpha, 0, []
    for d in trial:
        m = s + d/2
        s += d
        value += floor_scaled(A*(d-1)**2*(d+2) + C*d**5/m**2)
        own = 3*A*(d*d-1) + C*(5*d**4/m**2 - d**5/m**3)
        parts.append((floor_scaled(own), floor_scaled(2*C*d**5/m**3)))
    if s < 1:
        raise ValueError("Need total prefix length >= 1")
    # Prefix gradient component = own contribution - sum of later terms.
    # The exact later sum lies between running and running + k in SCALE units.
    running, squares = 0, 0
    missing = -floor_scaled(-C/s**2)
    for k, (own, later) in enumerate(reversed(parts)):
        bound = max(abs(own-running-k), abs(own+1-running)) + missing
        squares += bound**2
        running += later
    radius2 = Q(squares, SCALE**2) + 25*C*C/(3*s**3)
    lo = Q(value, SCALE) + C/s - C/(9*s**3) - radius2/(4*A)
    hi = Q(value+len(trial), SCALE) + C/s
    r = radius2 / A**2 * SCALE**2
    delta = Q(isqrt(r.numerator // r.denominator)+1, SCALE)
    return lo, hi, trial[0]-delta, trial[0]+delta


def outward(q, digits, upper):
    scale = 10**digits
    v = -((-q*scale)//1) if upper else ((q*scale)//1)
    return f"{v//scale}.{v%scale:0{digits}d}"


def report(n=4096, alpha=Q(0)):
    lo, hi, dl, dh = enclose(propose(n, alpha), alpha)
    return (f"Prefix length {n}\n"
            f"{outward(lo, 15, False)} <= K({alpha}) <= {outward(hi, 15, True)}\n"
            f"{outward(dl, 8, False)} <= d_1({alpha}) <= {outward(dh, 8, True)}")


if __name__ == "__main__":
    print(report())
    print(report(alpha=Q(1)))

"""World-space lateral control, with a smooth distribution over a rigid chain.
cm, left/up/forward. Offsets are in rest WORLD axes; rotations are global
deltas from rest. This is a character animation constraint, not a clinical limit.
"""
from math import cos, degrees, isfinite, radians, sin, tau

from .geometry import matvec, mul, rotation


def target(w, t):
    # Pelvis to head-centre excursion. Preserve the gait character and phase.
    a = tau*t
    if w.double < 0:
        return -.134*w.sway*sin(a - .21) + .032*w.sway*cos(a - .27)
    return (-.173*w.sway - .019*w.side)*sin(a - .17) + .064*w.sway*cos(a - .27)


def solve(rotations, offsets, weights, x, limit=7.):
    """One bounded roll correction, excluding the root and the head.
    Derivative is in cm/radian, so the same controller works on longer spines.
    """
    if not (len(rotations) == len(offsets) == len(weights) and len(weights) >= 3):
        raise ValueError('Link count mismatch')
    terms = [(*matvec(r, d)[:2], w) for r, d, w in zip(rotations, offsets, weights)]
    if not all(isfinite(i) for row in terms for i in row) or not isfinite(x):
        raise ValueError('Non-finite link')
    a = 0.
    for _ in range(3):
        dx = dy = 0.
        for u, v, f in terms:
            c, s = cos(a*f), sin(a*f)
            dx += u*c - v*s
            dy += f*(u*s + v*c)
        if dy < 1e-4:
            raise ValueError('Spine must rise from the pelvis')
        a = min(radians(limit), max(-radians(limit), a + (dx - x)/dy))
    return degrees(a)


def distribute(mats, weights, deg):
    return [mul(rotation(z=deg*f), r) if f else r for r, f in zip(mats, weights)]


def transfer(w, t, world, names, offsets, weights):
    """Modify rotations only. Accept actual character bone offsets and head centre."""
    mats = [world[n] for n in names]
    tilt = solve(mats, offsets, weights, target(w, t))
    out = dict(world)
    out.update(zip(names, distribute(mats, weights, tilt)))
    return out

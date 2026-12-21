"""Independent support and free-flight checks on unrounded vertices, SI forces."""
from math import cos, hypot, radians, sin

from .mechanics import G
from .motion import SIDES, timing


def margin(P, w, k, s, x, z):
    # Convex hull of the active transverse contact strips (cm), in foot coordinates.
    # Test the resulting force application point, regardless of interpolation weights.
    a = radians(s*w.toeout + w.foot_bias)
    f = w.height/168

    def relative(name):
        X, Y, Z = P[name]
        dx, dz = 100*x - X, 100*z - Z
        return s*(dx*cos(a) - dz*sin(a))/f, (dx*sin(a) + dz*cos(a))/f, Y
    nodes = []
    heel, ball, hallux = map(relative, ('heel' + k, 'toe' + k, 'toe' + k + '_end'))
    for (u, v, h), r in [(heel, 1.9), (ball, 3.45)]:
        if abs(h) < 1e-5:
            nodes.extend([(u - r, v), (u + r, v)])
    if abs(hallux[2]) < 1e-5:
        u, v, _ = hallux
        nodes.append((u + 3.48, v))
        if abs(ball[2]) < 1e-5:
            nodes.append((u + 1.74, v + .26))
    assert nodes

    def cross(a, b):
        return a[0]*b[1] - b[0]*a[1]

    def edge(a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0, min(1, -(dx*a[0] + dy*a[1])/(dx*dx + dy*dy)))
        return hypot(a[0] + t*dx, a[1] + t*dy)
    from itertools import combinations
    for a, b, c in combinations(nodes, 3):
        side = [cross(a, b), cross(b, c), cross(c, a)]
        if max(side) <= 0 or min(side) >= 0:
            return 0.
    gap = min((edge(a, b) for a, b in combinations(nodes, 2)), default=hypot(*nodes[0]))
    return gap*10*f


def audit(w, frames, dyn):
    checks = []
    flight = []
    body = []
    interior = []
    for i, ((R, P), r) in enumerate(zip(frames, dyn)):
        for s, k in SIDES:
            prefix = k[1] + '_'
            if r[prefix + 'Fy'] > 0:
                checks.append(margin(P, w, k, s, r[prefix + 'cop_x'], r[prefix + 'cop_z']))
        # At 60 Hz test second differences on a complete stencil of unloaded frames.
        trio = (dyn[i - 1], r, dyn[(i + 1)%w.n])
        if not any(v['Fy'] for v in trio):
            for key, vals in [('ref_y', flight), ('body_y', body)]:
                a, b, c = [v[key] for v in trio]
                vals.append(1000*abs(b - (a + c)/2 - G/(2*60**2)))
            if all(timing(w, j/w.n, s)[0] > .5 + w.double + 1e-9 for j in (i - 1, i, i + 1) for s, k in SIDES):
                interior.append(body[-1])
    assert max(checks) < 1e-5, (w.code, max(checks))
    assert max(flight, default=0) < 1e-6
    return dict(loadedSamples=len(checks), copOutsideMM=max(checks),
        flightStencils=len(flight), projectileRefMM=max(flight, default=0),
        projectileBodyMM=max(body, default=0), interiorSamples=len(interior), interiorBodyMM=max(interior, default=0))

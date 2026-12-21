"""Matrix and BVH utilities adapted from Gait Motion 0.1.0 (see LICENSE)."""
from math import asin, atan2, cos, degrees, radians, sin


SPINE = ('L5', 'L4', 'L3', 'L2', 'L1', 'lower_chest', 'mid_chest', 'chest')
# Direction at each level relative to the pelvis-to-chest rotation difference.
SHARE = (.09, .16, .235, .31, .39, .55, .775, 1.)


def mix(a, b, w):
    return a + (b - a)*w


def sample(rows, t):
    """Piecewise cubic interpolation; flat tangent at a change of direction."""
    t %= 1
    i = next(j for j in range(len(rows) - 1) if rows[j + 1][0] >= t)
    a, b = rows[i], rows[i + 1]
    h = b[0] - a[0]
    s = (t - a[0])/h

    def tangent(j, k):
        j %= len(rows) - 1
        p, q, r = rows[j - 1] if j else rows[-2], rows[j], rows[j + 1]
        u = (q[k] - p[k])/(q[0] - p[0] + (j == 0))
        v = (r[k] - q[k])/(r[0] - q[0])
        return 2*u*v/(u + v) if u*v > 0 else 0.

    def cubic(k):
        return (mix(a[k], b[k], s*s*(3 - 2*s)) +
                h*s*(1 - s)*((1 - s)*tangent(i, k) - s*tangent(i + 1, k)))
    return tuple(cubic(k) for k in range(1, len(a)))

# Column-vector rotations. The exported relative angles are Z, Y, X.


def transpose(m):
    return tuple(zip(*m))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def matvec(m, v):
    return tuple(dot(r, v) for r in m)


def mul(m, n):
    return tuple(matvec(transpose(n), r) for r in m)


def rotation(x=0., y=0., z=0.):
    x, y, z = map(radians, (x, y, z))
    a, b, c, d, e, f = cos(x), sin(x), cos(y), sin(y), cos(z), sin(z)
    return ((e*c, e*d*b - f*a, e*d*a + f*b),
            (f*c, f*d*b + e*a, f*d*a - e*b), (-d, c*b, c*a))


def euler(m):
    return tuple(map(degrees, (atan2(m[1][0], m[0][0]),
           asin(max(-1., min(1., -m[2][0]))), atan2(m[2][1], m[2][2]))))


def hierarchy(tree):
    lines = ['HIERARCHY']
    order = []

    def emit(name, depth):
        parent, offset, tip = tree[name]
        prefix = '  '*depth
        order.append(name)
        def append(line):
            lines.append(prefix + line)
        append(('JOINT ' if parent else 'ROOT ') + name)
        append('{')
        append('  OFFSET ' + ' '.join(map(str, offset)))
        channels = '3 ' if parent else '6 Xposition Yposition Zposition '
        append('  CHANNELS ' + channels + 'Zrotation Yrotation Xrotation')
        for child, (p, _, _) in tree.items():
            if p == name:
                emit(child, depth + 1)
        if tip:
            append('  End Site')
            append('  {')
            append('    OFFSET ' + ' '.join(map(str, tip)))
            append('  }')
        append('}')
    emit('hips', 0)
    return lines, order

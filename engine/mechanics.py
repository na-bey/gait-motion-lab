"""Offline, periodic reduced-order mechanics. X left, Y up, Z forward. SI units here."""
from functools import lru_cache
from math import cos, dist, exp, hypot, pi, sin, sqrt

from .motion import SIDES, add, ease, mix, slow_wide, timing

G = 9.80665
EARLY = 1.23
FOOT = 1.02


def slowload(w):
    return ease((1.15 - 1.2*w.step/w.n/sqrt(w.height/175))/.31)*(.52 + .48*ease((w.width/w.leg - .155)/.056))


def weighted(points, weights):
    return tuple(sum(v*w for v, w in zip(axis, weights)) for axis in zip(*points))


def lerp(p, q, x):
    return weighted((p, q), (1 - x, x))


def masses(P):
    def part(m, a, b, r):
        return m, tuple(x*.01 for x in lerp(P[a], P[b], r))
    yield part(.081, 'neck', 'head_end', .51)
    if 'sacrum' in P:
        yield part(.144, 'hips', 'L5', .53)
        yield part(.143, 'L5', 'lower_chest', .49)
        yield part(.210, 'lower_chest', 'neck', .42)
    else:
        yield part(.497, 'hips', 'neck', .49)
    for s, k in SIDES:
        for m, a, b, r in [(.028, 'upper_arm', 'forearm', .436), (.016, 'forearm', 'hand', .43), (.1, 'thigh', 'shin', .433), (.0465, 'shin', 'foot', .433)]:
            yield part(m, a + k, b + k, r)
        yield part(.006, 'hand' + k, 'hand' + k + '_end', .5)
        if 'sacrum' in P:
            yield part(.006, 'calc' + k, 'mid' + k, .29)
            yield part(.006, 'mid' + k, 'toe' + k, .53)
            yield part(.0025, 'MTP2' + k, 'tip2' + k, .47)
        else:
            yield part(.0145, 'foot' + k, 'toe' + k + '_end', .42)


def smooth(v, sigma):
    # Zero-phase, cyclic Gaussian. Uniform forward travel cancels from accelerations.
    r = round(4*sigma)
    kernel = [exp(-.5*(i/sigma)**2) for i in range(-r, r + 1)]
    norm = sum(kernel)
    return [sum(a*v[(i + j - r)%len(v)] for j, a in enumerate(kernel))/norm for i in range(len(v))]


def d2(v):
    return [(v[(i + 1)%len(v)] + v[i - 1] - 2*x)*3600 for i, x in enumerate(v)]


def solve(a, b):
    # Positive definite periodic system: (diag(a) - D2) x = b. Conjugate gradients.
    def dot(x, y):
        return sum(i*j for i, j in zip(x, y))
    n = len(a)
    x = [0.]*n
    r = b[:]
    p = b[:]
    rr = dot(r, r)
    for _ in range(n*3):
        if rr < 1e-21:
            return x
        Ap = [ai*pi - di for ai, pi, di in zip(a, p, d2(p))]
        alpha = rr/dot(p, Ap)
        x = [u + alpha*v for u, v in zip(x, p)]
        r = [u - alpha*v for u, v in zip(r, Ap)]
        nr = dot(r, r)
        p = [u + nr/rr*v for u, v in zip(r, p)]
        rr = nr
    raise ValueError('periodic solve did not converge')


def pressure(w, t, P, s, k):
    # ONLY on lowest, grounded points. Within a foot, CoP interpolation is an assumption.
    u, step, end = timing(w, t, s)
    frac = float(1e-9 < u < end - 1e-9) if w.double < 0 else ease(u/w.double)*ease((end - u)/w.double)
    flat, start, off = (.165*end, .344*end, .683*end) if w.double < 0 else (.092, .675*step, step*.79)
    if frac < 1e-10:
        return 0, None
    a, b, c = [P[n] for n in ['heel' + k, 'toe' + k, 'toe' + k + '_end']]
    # Contact patches fixed to each support anchor. Positive is lateral for
    # each foot. Include the centre of the big toe at the final rocker.
    factor = w.height/168
    az = (s*w.toeout + w.foot_bias)*pi/180
    velocity = 1.2*w.step/w.n/sqrt(w.height/175.)
    # Piecewise saturation. Limit the lateral pad-transfer slope so a wider
    # stance does not abruptly reverse COM excursion in the slow walk.
    span = min(1., max(0., (w.width/w.leg - .142)/.114))
    cap = .575 + .425*ease((1.01 - velocity)/.29) + .082*ease((velocity - 1.02)/.24)
    wide = min(span, cap)*(1 - .765*ease((velocity - 1.22)/.4))
    heel, ball, tip = (0., 0., -3.48)
    if w.double >= 0:
        heel = .52 - 2.38*wide
        ball = 2.16 - 5.5*wide
        # At low speed keep the load nearer the heel-to-forefoot
        # axis, with a small medial bias and later toe transfer.
        slow = ease((1.04 - velocity)/.32)
        heel += ( -.94 - .32*wide - heel)*slow
        ball += ( -.79 - .38*wide - ball)*slow
        # Lateral heel to medial forefoot progression, scaled with slow stance.
        heel = min(1.82, heel + (FOOT + .71*(1 - slow_wide(w)))*slowload(w))
        ball = max(-3.36, ball - FOOT*slowload(w))
        # Shape heel and forefoot separately. In slow walk do not let the
        # wide-step pressure term push the entire forefoot path medially.
        heel = mix(heel, -.96 - .125*wide, slow)
        ball = mix(ball, -.785 - .55*wide, slow)
        heel -= .30*slow_wide(w)
        ball -= .39*slow_wide(w)
        # In the more upright gait, test a small medial heel/ball offset
        # while keeping the pressure point inside each support polygon.
        correction = .65 + .23*slow + .79*ease((velocity - 1.02)/.31)
        heel = max(-1.86, heel - .68*correction)
        ball = max(-3.36, ball - 1.18*correction)
        extra = (1 - ease((w.width/w.leg - .142)/.061))
        heel = max(-1.86, heel - .22*extra)
        ball = max(-3.36, ball - .53*extra)
        flat -= .020*slow
        start += .272*step*slow
        off += .26*step*slow

    def pad(anchor, offset):
        x = s*factor*offset
        return add(anchor, (x*cos(az), 0, -x*sin(az)))
    if w.double >= 0 and u < .999*step and abs(c[1]) < 1e-6 and abs(b[1]) < 1e-6:
        # Transfer from second toe to hallux while both are flat.
        blend = (1 - span)*(1 - ease((u/step - .81)/.16))
        tip += 1.74*blend
        c = add(c, (-.26*factor*blend*sin(az), 0, -.26*factor*blend*cos(az)))
    a, b, c = pad(a, heel), pad(b, ball), pad(c, tip)
    if b[1] > 1e-5 and c[1] < 1e-5:
        p = c
    elif b[1] > 1e-5:
        p = a
    elif c[1] > 1e-5:
        p = b
    elif a[1] < 1e-5 and u < start:
        r = (u - flat)/((start if w.double < 0 else (.50 + .113*slow)*step) - flat)
        p = lerp(a, b, ease(r)**(1.45 if w.double < 0 else 1.782 - 1.04*slow))
    else:
        p = lerp(b, c, ease((u - start)/(off - start)))
    if abs(p[1]) > 1e-4:
        raise ValueError('CoP above floor')
    return frac, (p[0]/100, p[2]/100)


@lru_cache(maxsize=128)
def envelopes(w):
    """Unnormalised design curves, evaluated directly at 60 Hz.

    Walking uses a smooth double-support crossfade and two broad lobes.
    Running has a shorter single pulse with optional early loading. Both
    shapes vanish at contact boundaries. vertical() balances the total
    impulse of the sampled stride so the speed does not drift.
    """
    speed = 1.2 * w.step / w.n
    rows = []
    for i in range(w.n):
        pair = []
        for side, _ in SIDES:
            u, _, end = timing(w, i/w.n, side)
            if not 1e-9 < u < end - 1e-9:
                pair.append(0.)
                continue
            q = u/end
            if w.double < 0:
                # An earlier peak for faster movement. Soft leading edge.
                drive = ease((speed - 2.0)/1.8)
                p = q + (.025 + .024*drive)*sin(pi*q)
                active = sin(pi*p)**(1.08 + .2*drive)
                loading = .15 * exp(-((q - .125)/.073)**2) * ease(q/.12)
                value = active + loading
            else:
                transfer = ease(u/w.double)*ease((end - u)/w.double)
                depth = min(.30, max(.06, .21*(speed/1.25)**1.35))
                value = transfer*(1 - depth*cos(4*pi*(q - .48)))
            pair.append(value)
        rows.append(pair)
    return rows


def vertical(w, measured):
    n = w.n
    target = [sum(row) for row in envelopes(w)]
    if w.double >= 0:
        # Scale total force fluctuations with dimensionless walking speed.
        # End speeds (0.7 and 1.6 m/s) were calibration anchors.
        v = (1.2*w.step/n)/sqrt(w.height/175.)
        gain = max(.32, min(1.16, .40 + .80*(v - .70)))
        gain *= 1 - (.026 - .014*ease((v - .71)/.53))*ease((1.54 - v)/.30)
        gain *= 1 + .17*ease((1.01 - v)/.295)*ease((98 - n/sqrt(w.height/175.))/14)
        # Preserve vertical excursion as the step period shortens at slow speed.
        gain *= 1 + .19*slowload(w)*ease((89 - n/sqrt(w.height/175))/13)
        gain *= 1.103 - .025*ease((1.23 - v)/.24) + .024*ease((1.54 - v)/.34)*ease((v - .99)/.22)
        # Move the peak of pelvic rise earlier without changing the
        # integrated impulse. Interpolate periodically, not across feet.
        phase = (.033 + (.018 + .012*ease((98 - n/sqrt(w.height/175.))/14))*ease((1.11 - v)/.39))*n
        i = int(phase)
        target = [(1 - phase%1)*target[(k + i)%n] + (phase%1)*target[(k + i + 1)%n] for k in range(n)]
        avg = sum(target)/n
        target = [avg + gain*(value - avg) for value in target]
        # Smooth transfer between feet. The second harmonic redistributes
        # impulse away from toe-off while preserving the support integral.
        # Scale by relative speed and the cadence of the contact cycle.
        s = min(1., max(0., (v - .75)/.72))
        early = .035 + .142*s
        late = .005 + .021*s
        blend = .025 + .90*ease((7200/n*sqrt(w.height/175) - 90)/17)
        def support_shape(t):
            t = t%.5
            def lobe(mid, width):
                return exp(-(((t - mid + .25)%.5 - .25)/width)**2)
            return early*lobe(.121, .085) + late*lobe(.412, .071) - (.154 + .26*s)*lobe(.272, .096)
        # Keep broad, slow transfers from becoming a narrow second spike.
        blend = max(blend, .67*ease((.173 - w.width/w.leg)/.018)*ease((1.02 - v)/.24))
        # Adapt the force peak and centre to leg-normalized speed.
        drive = ease((v - 1.065)/.56)*(.50 + .50*ease((w.leg - 68)/14))
        period = 7200/n*sqrt(w.height/175.)
        amplitude = 1 + drive*(.055 + .295*ease((period - 109)/25))
        advance = drive*(.002 + .009*ease((period - 109)/25))
        shape = [amplitude*support_shape(i/n + advance) for i in range(n)]

        mean = sum(shape)/n
        target = [avg + (1 - blend)*(x - avg) + blend*avg*(shape[i] - mean) for i, x in enumerate(target)]
    # A child's shorter step period changes the phase of the loading peaks.
    if 0 < w.age <= 13 and w.double >= 0:
        s = ease((1.2*w.step/n - 1.27)/.39)
        phase = (.001 + .002*s)*n
        i = int(phase)
        avg = sum(target)/n
        target = [avg + (1.12 + .63*s)*((1 - phase%1)*target[(k + i)%n] + (phase%1)*target[(k + i + 1)%n] - avg) for k in range(n)]
    # Integrate a periodic, impulse-balanced acceleration twice. Remove constant velocity drift.
    def accumulate(x):
        a = sum(x)/len(x)
        y = [0.]
        for v in x[:-1]:
            y.append(y[-1] + (v - a)/60)
        return y
    avg = sum(target)/n
    speed = accumulate([G*f/avg for f in target])
    h = accumulate(speed[1:] + speed[:1])
    offset = (sum(measured) - sum(h))/n
    return [q + offset for q in h]


def dynamics(w, frames):
    n = w.n
    mass = w.mass
    samples = [list(masses(P)) for R, P in frames]
    weights = [x[0] for x in samples[0]]
    assert abs(sum(weights) - 1) < 1e-10
    xyz = [[smooth([r[j][1][k] for r in samples], .048*n) for k in range(3)] for j in range(len(weights))]
    c = [weighted([seg[k] for seg in xyz], weights) for k in range(3)]
    # Change of angular momentum per kg, point masses only. Omit segment spin.
    h = [[0.]*n for _ in range(2)]
    for m, seg in zip(weights, xyz):
        ay = d2(seg[1])
        for axis, k in enumerate([0, 2]):
            ak = d2(seg[k])
            for i in range(n):
                h[axis][i] += m*((seg[k][i] - c[k][i])*ay[i] - (seg[1][i] - c[1][i])*ak[i])
    split = []
    cop = []
    for i, (R, P) in enumerate(frames):
        both = [pressure(w, i/n, P, s, k) for s, k in SIDES]
        raw = envelopes(w)[i]
        if sum(raw) > 0:
            if w.double >= 0 and min(raw) > 0:
                # Reduce steep transfer in prolonged double support.
                # Symmetric, nonnegative, with the same resultant.
                gain = slow_wide(w)
                a, b = raw
                u = a/(a + b)
                k = u**.48/(u**.48 + (1 - u)**.48)
                u = mix(u, k, .76*gain)
                # Transfer load continuously to the incoming foot. Preserve
                # total force, positivity and exact zero on unloaded feet.
                arrival = timing(w, i/n, 1)[0] < w.double
                odds = exp((1 if arrival else -1)*EARLY*slowload(w)*(1 - .28*slow_wide(w)))
                v = u*odds/(1 - u + u*odds)
                raw = [v, 1 - v]
            both = [(value/sum(raw), p) for value, (_, p) in zip(raw, both)]
            assert all(f == 0 or p for f, p in both)
        assert w.double < 0 or abs(sum(z[0] for z in both) - 1) < 1e-8
        split.append(both)
        cop.append(weighted([p or (0, 0) for f, p in both], [f for f, p in both]))
    y = vertical(w, c[1])
    fy = [G + ay for ay in d2(y)]
    if w.double < 0:
        for i in range(n):
            if not any(f for f, p in split[i]):
                assert abs(fy[i]) < 1e-8
                fy[i] = 0.
                cop[i] = (None, None)
            for m in h:
                m[i] *= min(1., fy[i]/G)
    else:
        assert min(fy) > 0
    a = [q/z for q, z in zip(fy, y)]
    # Solve for horizontal reference coordinates with fixed vertical and support constraints.
    ref = [solve(a, [q*(p[axis] or 0) - mom/z for q, p, mom, z in zip(a, cop, h[axis], y)]) for axis in range(2)]
    fx, fz = map(d2, ref)
    for i, (R, P) in enumerate(frames):
        raw = weighted([v for _, v in samples[i]], weights)
        x, z = ref[0][i], ref[1][i]
        F = [mass*b for b in (fx[i], fy[i], fz[i])]
        if fy[i] == 0:
            F = [0., 0., 0.]
        body = [x, y[i], z]
        row = dict(frame0=i, mass_kg=mass, gravity_N=-mass*G,
                 body_x=raw[0], body_y=raw[1], body_z=raw[2],
                 smooth_x=c[0][i], smooth_y=c[1][i], smooth_z=c[2][i],
                 ref_x=x, ref_y=y[i], ref_z=z,
                 fit_mm=1000*hypot(x - c[0][i], y[i] - c[1][i], z - c[2][i]),
                 cop_x=cop[i][0], cop_z=cop[i][1], Fx=F[0], Fy=F[1], Fz=F[2],
                 vertical_BW=fy[i]/G, Mxy_Nm=mass*h[0][i], Mzy_Nm=mass*h[1][i])
        total = [0, 0, 0]
        moment = [0, 0]
        for name, (f, p) in zip(('L', 'R'), split[i]):
            # Use a force line toward the reference CoM plus a common horizontal correction.
            foot = [0., f*F[1], 0.]
            if p:
                for axis, k in enumerate((0, 2)):
                    foot[k] = f*mass*((body[k] - p[axis])*fy[i] + h[axis][i])/y[i]
                    moment[axis] += (p[axis] - body[k])*foot[1] + y[i]*foot[k]
            total = add(total, foot)
            for label, value in zip(['share', 'cop_x', 'cop_z', 'Fx', 'Fy', 'Fz'], [f, *(p or (None, None)), *foot]):
                row[name + '_' + label] = value
        row['force_error_N'] = dist(F, total)
        row['moment_error_Nm'] = dist([mass*v[i] for v in h], moment)
        assert row['force_error_N'] < 1e-5 and row['moment_error_Nm'] < 1e-6
        yield row

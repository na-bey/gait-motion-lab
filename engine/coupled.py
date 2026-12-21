"""Project soft centre-of-mass and knee goals onto two legs and shared pelvis.
Use the already integrated reference, never rescale or substitute the segment-based COM.
"""
from math import acos, cos, degrees, hypot, pi, radians, sin, sqrt
from types import SimpleNamespace as NS

from .geometry import mix
from .mechanics import dynamics, smooth
from .motion import SIDES, add, ease, height_at, quick, size, sub, timing


def clamp(x, lo, hi):
    return min(hi, max(x, lo))


def solve(w, seq, targets, iteration):
    n = w.n
    run = w.double < 0
    d = size(w)
    v = w.step*1.2/n
    kid = 0 < w.age <= 13
    race = ease((v - 4.4)/.95) if kid and run else 0.
    jog = (1 - ease((v - 3.05)/1.5)) if kid and run else 0.
    prior = targets is not None
    dyn = list(dynamics(w, [row[:2] for row in seq]))
    delta = [[100*(r['ref_' + k] - r['body_' + k]) for r in dyn] for k in 'xyz']
    sx, sy, sz = [smooth(x, .92 if run else 1.26) for x in delta]
    want = []
    bounds = []
    legs = []
    for i, (R, P, L) in enumerate(seq):
        dx = clamp(sx[i]*(.32 if run else .28), -.25, .25)
        dy = clamp(sy[i]*(.65 if prior else .73), -1.10, 1.10)
        dz = clamp(sz[i]*.70, -.85, .85)
        if race:
            phase = i/n%.5
            dy *= 1 - .98*race*(1 - ease(min(phase, .5 - phase)/.207))
            dy -= .37*race*ease((phase - .16)/.086)*ease((.395 - phase)/.115)
        if jog:
            # Partial extension scales with contact fraction. Avoid forcing
            # a short stride or the run-walk transition to match a faster run.
            strength = .61 + .39*ease((v - 1.81)/.54)
            strength *= .66 + .34*ease((.5 + w.double - .301)/.036)
            dy += jog*strength*(.475 if not iteration else .249)*min(1., w.leg/65.)
        if not run and prior:
            dy *= .94
        if kid and not run:
            dy -= (.17 + .39*quick(w))*(1 - ease(min(i/n%.5, .5 - i/n%.5)/.09))
        if run:
            dz *= .85
        pairs = []
        cap = 90.
        prefs = []
        for s, k in SIDES:
            u, step, end = timing(w, i/n, s)
            gap = max(0, min(u - end, 1 - u))
            t = ease(gap/.065)
            start = add(P['thigh' + k], (dx, 0, dz))
            foot = P['foot' + k]
            clearance = min(P['heel' + k][1], P['toe' + k][1], P['toe' + k + '_end'][1])
            move = (dx*t, 0, dz*t)
            foot = add(foot, move)
            leg = NS(hip=start, ankle=foot)
            knee = L['shin' + k][2]
            floor = min(knee, 10.8 if run else max(4.55, knee - (1.95 if prior else 1.38)))
            legcap = height_at(w, leg, floor)
            if not run:
                legcap = mix(legcap, height_at(w, leg, 4.55), t)
            cap = min(cap, legcap + 1.12*t)
            if prior:
                h = u*len(targets)
                j = int(h)
                target = mix(targets[j%len(targets)], targets[(j + 1)%len(targets)], h - j)
                strength = (1 - t)*(.48 + .72*ease((20. - knee)/14.))*(1 if u < .386 else .34)
                prefs.append((strength, clamp(height_at(w, leg, max(floor, target)), -.62, .62)))
            else:
                target = knee
            pairs.append((k, u, end, start, foot, move, gap, clearance, knee, target, t, floor, legcap))
        if prefs:
            w1 = sum(a for a, b in prefs)
            dy = (dy + sum(a*b for a, b in prefs))/(1 + w1)
        want.append((dx, dy, dz))
        bounds.append(cap)
        legs.append(pairs)
    # A constant shift in pelvis height does not change the vertical impulse.
    # Preserve extension at the two support transitions by reserving reach.
    drop = clamp(max(row[1] - cap for row, cap in zip(want, bounds)), 0, .48)
    if run:
        drop = 0.0
    else:
        drop *= .4
    y = [min(b, r[1] - .64*drop) for b, r in zip(bounds, want)]
    for _ in range(4):
        y = [min(cap, dy) for cap, dy in zip(bounds, smooth(y, .67))]
    Q = {}

    def knee(D):
        return degrees(acos(clamp((D*D - d.l1*d.l1 - d.l2*d.l2)/(2*d.l1*d.l2), -1., 1.)))

    def distance(a):
        return sqrt(d.l1**2 + d.l2**2 + 2*d.l1*d.l2*cos(radians(a)))
    for j, (s, k) in enumerate(SIDES):
        aims = []
        lim = []
        raw = []
        for i, pair in enumerate(legs):
            _, u, end, start, foot, move, gap, clear, old, target, t, floor, legcap = pair[j]
            vec = sub(foot, add(start, (0, y[i], 0)))
            D = hypot(*vec)
            now = knee(D)
            aim = now
            if gap > 0:
                near = clamp((u - end)/(1 - end), 0., 1.)
                aim = mix(now, old, t*.92)
                floor = min(floor, 10.8 if run else 4.55)
                if prior:
                    f = ease(near/.14)*ease((1 - near)/.18)
                    aim += clamp(target - aim, -9., 9.)*f*.61
                if jog:
                    aim += jog*(.67 + .33*ease((v - 1.83)/.50))*((6.06 if not iteration else 5.67)*ease(near/.104)*ease((.82 - near)/.105) - 1.55*ease((near - .8)/.09)*ease((1 - near)/.13))
                if jog:
                    late = ease((near - .70)/.117)*ease((1. - near)/.115)
                    early = ease((near - .06)/.135)*ease((.45 - near)/.138)
                    aim += jog*(1.96*late - 1.49*early)
                if race:
                    aim += .85*race*ease(near/.21)*ease((1 - near)/.15)
                hi = distance(floor)
                hi = min(hi, D + .68*max(0, clear)*D/max(.1, -vec[1]))
                lo = min(D - (1.85 + 1.8*jog)*t, distance(floor))
                lim.append((knee(hi), knee(lo)))
            else:
                lim.append((now, now))
            aims.append(clamp(aim, *lim[-1]))
            raw.append((vec, D, move))
        # Periodic third-difference penalty, including the last two swing frames.
        q = aims.copy()
        for _ in range(38):
            for i, (lo, hi) in enumerate(lim):
                if hi == lo:
                    continue
                g = sum(a*q[(i + b)%n] for a, b in zip([-1, 6, -15, 20, -15, 6, -1], range(-3, 4)))
                q[i] = clamp(q[i] - (g + .53*(q[i] - aims[i]))/18., lo, hi)
        Q[k] = [add(m, tuple(x*(distance(q[i])/D - 1.) for x in ray)) if legs[i][j][6] > 0 else (0., 0., 0.) for i, (ray, D, m) in enumerate(raw)]
    return [((want[i][0], y[i], want[i][2]), {k:Q[k][i] for s, k in SIDES}) for i in range(n)]


def polish_legs(w, seq):
    # Local linearization of knee angle. Preserve stance feet exactly.
    n = w.n
    run = w.double < 0
    vals = []
    limits = []
    delta = []
    stiff = []
    for j, (s, k) in enumerate(SIDES):
        q = []
        allow = []
        slope = []
        load = []
        for i, (R, P, L) in enumerate(seq):
            u, _, end = timing(w, i/n, s)
            gap = max(0, min(u - end, 1. - u))
            t = ease(gap/.06)
            a = L['shin' + k][2]
            q.append(a)
            leg = NS(hip=P['thigh' + k], ankle=P['foot' + k])
            lo = max(min(4.5 if not run else 10.6, a), a - 5.2)
            allow.append((height_at(w, leg, a + 4.6), height_at(w, leg, lo)))
            slope.append(max(.018, height_at(w, leg, a - .5) - height_at(w, leg, a + .5)))
            load.append(1. - t)
        vals.append(q)
        limits.append(allow)
        delta.append(slope)
        stiff.append(load)
    rise = [0.]*n
    for _ in range(7 if run else 15):
        dH = []
        for j in (0, 1):
            q = [vals[j][i] - rise[i]*stiff[j][i]/delta[j][i] for i in range(n)]
            v = smooth(q, 1.07)
            dH.append([delta[j][i]*(2*a - b - c) for i, (a, b, c) in enumerate(zip(v, smooth(v, 1.07), q))])
        for i in range(n):
            a, b = [stiff[j][i]**2/delta[j][i]**2 for j in [0, 1]]
            lo = max(limits[j][i][0] - .55*(1 - stiff[j][i]) for j in (0, 1))
            hi = min(limits[j][i][1] + .55*(1 - stiff[j][i]) for j in (0, 1))
            h = rise[i] - .68*(a*dH[0][i] + b*dH[1][i])/(a + b + .1)
            rise[i] = clamp(h*(.82 if run else .96), lo, hi)
    result = []
    for i, (R, P, L) in enumerate(seq):
        shifts = {}
        for j, (s, k) in enumerate(SIDES):
            clearance = min(P['heel' + k][1], P['toe' + k][1], P['toe' + k + '_end'][1])
            shifts[k] = (0., max(-.48*max(0, clearance), rise[i]*(1 - stiff[j][i]), rise[i] - limits[j][i][1]), 0.)
        result.append(((0., rise[i], 0.), shifts))
    return result


def refine_joint(w, seq):
    # Predicted joint gradient at the shared root and along each swing foot.
    n = w.n
    run = w.double < 0
    sim = list(dynamics(w, [row[:2] for row in seq]))
    err = [[100*(r['ref_' + k] - r['body_' + k]) for r in sim] for k in 'yz']
    uy, uz = [smooth(v, .8) for v in err]
    rate = .72 if run else .52
    if run and 0 < w.age <= 13:
        rate += .17*(1 - ease((1.2*w.step/n - 3.1)/1.2))
    sprint = ease((1.2*w.step/n - 4.55)/1.03) if run and 0 < w.age <= 13 else 0.
    rise = []
    deltas = []
    data = []
    for i, (R, P, L) in enumerate(seq):
        shift = (0., 0., clamp(uz[i]*.67, -.48, .48))
        legs = []
        for s, k in SIDES:
            u, step, end = timing(w, i/n, s)
            gap = max(0, min(u - end, 1 - u))
            t = ease(gap/.055)
            hip = add(P['thigh' + k], shift)
            foot = add(P['foot' + k], (0., 0., shift[2]*t))
            free = min(P['heel' + k][1], P['toe' + k][1], P['toe' + k + '_end'][1])
            angle = L['shin' + k][2]
            leg = NS(hip=hip, ankle=foot)
            min_angle = min(10.3 if run else 4.4, angle)
            low = height_at(w, leg, angle + 3.5)
            high = height_at(w, leg, max(min_angle, angle - 3.9))
            slope = max(.018, height_at(w, leg, angle - .5) - height_at(w, leg, angle + .5))
            at = height_at(w, leg, angle)
            legs.append((angle, slope, low, high, at, t, free, u, gap, k))
        deltas.append(shift)
        data.append(legs)
        rise.append(clamp((uy[i] + (.68 if run and rate > .72 else 0.)*(err[0][i] - uy[i]))*rate, -.72, .72))
        if run and 0 < w.age <= 13 and not sprint:
            v0 = w.step*1.2/n
            j = ease((v0 - 1.80)/.51)*ease((3.35 - v0)/.65)
            u = i/n%.5
            rise[-1] += j*(.28*ease(u/.05)*ease((.182 - u)/.092) + .23*ease((u - .217)/.067)*ease((.36 - u)/.06))
        if sprint:
            # Two-link vertical clearance for a soft stance flexion target.
            # One continuous pelvis trajectory, including toe-off and the approach.
            contact = .5 + w.double
            u = i/n%.5
            angle, slope, lo, hi, at, t, free, _, gap, k = min(legs, key=lambda p:p[8])
            if u <= contact:
                aim = 33. + 4.*ease((contact - .268)/.021)*(1 - ease(u/.095)) - 4.*u/contact + 9.8*sin(pi*u/contact)**1.52
                want = at + slope*(angle - aim)
                rise[-1] = mix(rise[-1], clamp(want, -1.0, 1.3), sprint*(.69 - .26*ease((contact - .268)/.021)))
    if sprint:
        rise = smooth(rise, .71)
    mins = []
    maxs = []
    q0 = []
    for i, legs in enumerate(data):
        mins.append(max(l[2] - 2.5*l[5] for l in legs))
        maxs.append(min(l[3] + 2.5*l[5] for l in legs))
        rise[i] = clamp(rise[i], mins[i], maxs[i])
        for j, leg in enumerate(legs):
            a, h, lo, hi, b, t, free, u, gap, k = leg
            if not j:
                q0.append([])
            q0[i].append(a + (b - rise[i])/h)
    # Blocks of one or two unknowns. An unloaded leg need not move the pelvis.
    ang = [[row[j] for row in q0] for j in (0, 1)]
    base = rise.copy()

    def grad(j, i):
        v = ang[j]
        return sum(c*v[(i + x)%n] for c, x in zip([-1., 6., -15., 20., -15., 6., -1.], range(-3, 4)))
    for z in range(55):
        for i in range(n):
            both = data[i]
            weight = 135. if run else 14.
            g = weight*(rise[i] - base[i])
            cur = weight
            for j, (a, h, lo, hi, b, t, free, u, gap, k) in enumerate(both):
                if gap:
                    continue
                v = (grad(j, i) + .28*(ang[j][i] - a))/h
                g -= v
                cur += 18.6/(h*h)
            # Require enough separation from the floor when the swing knee extends.
            v = clamp(rise[i] - g/cur, mins[i], maxs[i])
            rise[i] = v
            for j, (a, h, lo, hi, b, t, free, u, gap, k) in enumerate(both):
                if not gap:
                    ang[j][i] = a + (b - v)/h
                    continue
                goal = ang[j][i] - (grad(j, i) + .26*(ang[j][i] - a))/18.4
                m = max(lo, v - 2.5*t)
                M = min(hi, v + min(.60*max(0, free), 2.5*t))
                ang[j][i] = a + (b - clamp(b + (a - goal)*h, m, M))/h
    result = []
    for i, legs in enumerate(data):
        foot = {}
        y = rise[i]
        for j, (a, h, lo, hi, b, t, free, u, gap, k) in enumerate(legs):
            dv = 0.
            if gap:
                # Bound reach again after the other side's update.
                dv = max(-.6*max(free, 0), y - hi, y - clamp(b + (a - ang[j][i])*h, lo, hi))
            foot[k] = (0., dv, deltas[i][2]*t)
        result.append(((0., y, deltas[i][2]), foot))
    return result

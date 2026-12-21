"""Periodic constrained adjustment in cm. Never edit angles independently of the links."""
from math import acos, cos, degrees, exp, hypot, pi, radians, sin, sqrt
from types import SimpleNamespace as NS

from .geometry import euler, mix
from .coupled import polish_legs, refine_joint, solve
from .linked import knee_chain, offset, rel
from .mechanics import dynamics, smooth
from .motion import SIDES, add, ease, height_at, inverse, quick, relative, size, sub, timing


def bound(a, b, c):
    return min(c, max(b, a))


def slope(w):
    """Optional soft knee goal for the short-limbed walking example.

    Invented periodic pulses in degrees. A broad loading response and
    a larger swing peak are recomputed from the pose controls. Neither
    target is imposed if it conflicts with support or leg length.
    """
    if not (0 < w.age <= 13 and w.double >= 0):
        return None
    speed = ease((1.2*w.step/w.n - .85)/.75)
    start = .5 + w.double

    def curve(t):
        def pulse(center, span):
            return exp(-(((t - center + .5)%1 - .5)/span)**2)
        load = (w.load - 5 + 6*speed)*pulse(.13, .108)
        swing = (w.flex - w.bend + 3*speed)*pulse(start + .11, .144)
        return w.bend + 1.8 + load + swing
    return [curve(i/w.n) for i in range(w.n)]


def value(line, u):
    j = u*len(line)
    return mix(line[int(j)%len(line)], line[(int(j) + 1)%len(line)], j%1)


def changes(w, seq):
    d = size(w)
    n = w.n
    line = slope(w)
    velocity = w.step*1.2/w.n
    run = w.double < 0
    sprint = ease((velocity - 4.6)/.96) if 0 < w.age <= 13 and run else 0.
    # Attenuate rapid pelvis translation with a smooth, symmetric gain.
    x0 = sum(p['hips'][0] for _, p, _ in seq)/n
    x = [p['hips'][0] - x0 for _, p, _ in seq]
    gain = .094 if run else .074
    # Broad steps demand greater lateral transfer. Retain that transfer.
    gain *= 1 - ease((w.width/w.leg - .151)/.064)
    if run:
        gain *= .69
    xx = smooth(x, .73)
    xs = [(b - a)*.47 - gain*b for a, b in zip(x, xx)]
    cap = []
    pairs = []
    yy = []
    for i, (R, P, L) in enumerate(seq):
        above = []
        rows = []
        shift = []
        for s, k in SIDES:
            u, step, end = timing(w, i/n, s)
            ankle = P['foot' + k]
            hip = add(P['thigh' + k], (xs[i], 0, 0))
            gap = max(0., min(u - end, 1. - u))
            leg = NS(hip=hip, ankle=ankle)
            floor = 11.1 if run else 4.35 + 3.1*(1 - ease(min(u, 1 - u)/.10)) if line else 4.2
            above.append(height_at(w, leg, floor))
            target = None
            if line:
                target = value(line, u)
                weight = (1 - ease(gap/.06))*(1 - .98*ease((u - .39)/.135)*ease((.86 - u)/.15))
                if u > .76:
                    weight *= .65
                shift.append((weight, bound(height_at(w, leg, max(floor, target)), -1.4, 1.8)))
            if sprint:
                adj = 2.60*sprint*(1 - ease(min(u, 1. - u)/.133))
                if u < end:
                    adj += 3.27*sprint*sin(pi*u/end)**2
                shift.append((1., 2*adj))
            rows.append((gap, k, u, ankle, hip, end, target))
        cap.append(min(above))
        yy.append((.74 - .31*(quick(w) if line else 0.))*sum(a*b for a, b in shift)/max(.56, sum(a for a, b in shift)))
        pairs.append(rows)
    sy = smooth(yy, 1.30 if not run else .60)
    y = [min(a, b) for a, b in zip(sy, cap)]
    # Limit the third difference of the actual knee angles, not just root height.
    if line:
        for iteration in range(10):
            stiffness = []
            gapHeight = []
            for j in [0, 1]:
                q = []
                for i, r in enumerate(pairs):
                    gap, k, u, ankle, hip, end, target = r[j]
                    D = hypot(*sub(ankle, add(hip, (0, y[i], 0))))
                    q.append(degrees(acos(bound((D*D - d.l1*d.l1 - d.l2*d.l2)/(2*d.l1*d.l2), -1., 1.))))
                soft = smooth(q, .76)
                gapHeight.append([height_at(w, NS(hip=p[j][4], ankle=p[j][3]), soft[i]) if p[j][0] < .05 else 0 for i, p in enumerate(pairs)])
                stiffness.append([(1 - ease(p[j][0]/.05))/(max(q[i], 5.)**2) for i, p in enumerate(pairs)])
            for i in range(n):
                d0, d1 = (stiffness[j][i] for j in [0, 1])
                if d0 + d1 > 1e-7:
                    wanted = (d0*gapHeight[0][i] + d1*gapHeight[1][i])/(d0 + d1)
                    y[i] = min(cap[i], .64*wanted + .24*y[i] + .12*sy[i])
    for _ in range(2):
        y = [min(a, b) for a, b in zip(smooth(y, .60), cap)]
    feet = {k:[] for s, k in SIDES}
    for i, rows in enumerate(pairs):
        for gap, k, u, ankle, hip, end, target in rows:
            vec = sub(ankle, add(hip, (0, y[i], 0)))
            D = hypot(*vec)
            off = 0.
            if gap and line:
                now = degrees(acos(bound((D**2 - d.l1**2 - d.l2**2)/(2*d.l1*d.l2), -1, 1)))
                f = (u - end)/(1 - end)
                influence = ease(f/.158)*ease((1 - f)/.217)
                aim = now + influence*.77*bound(target - now, -12, 12)
                length = sqrt(d.l1**2 + d.l2**2 + 2*d.l1*d.l2*cos(radians(max(5., aim))))
                off = length - D
            if run and gap:
                off += ease(gap/.084)*y[i]*(-vec[1]/D)
            feet[k].append(off)
    for k in feet:
        feet[k] = smooth(feet[k], 1.14 if line else .79)
    if line:
        # Project residual flexion acceleration onto swing ankle distance only.
        for j, (_, k) in enumerate(SIDES):
            origin = []
            limits = []
            lengths = []
            def angle(D):
                return degrees(acos(bound((D*D - d.l1**2 - d.l2**2)/(2*d.l1*d.l2), -1., 1.)))
            for i, row in enumerate(pairs):
                gap, k, u, ankle, hip, end, target = row[j]
                ray = sub(ankle, add(hip, (0, y[i], 0)))
                D = hypot(*ray)
                free = min(seq[i][1][name][1] for name in ('heel' + k, 'toe' + k, 'toe' + k + '_end'))
                gain = ease(gap/.052)
                limit = min(.67*max(0, free)*D/max(.1, -ray[1]), w.leg - D - .045)
                now = angle(D + min(limit, feet[k][i])*gain)
                origin.append(now)
                lengths.append(D)
                limits.append((max(now - 5*gain, angle(D + max(0, limit)*gain)), now + 5*gain) if gap else (now, now))
            v = origin.copy()
            for _ in range(50):
                for i, (lo, hi) in enumerate(limits):
                    if lo == hi:
                        continue
                    g = sum(a*v[(i + b)%n] for a, b in zip([-1, 6, -15, 20, -15, 6, -1], range(-3, 4)))
                    v[i] = bound(v[i] - (g + .25*(v[i] - origin[i]))/17., lo, hi)
            for i, t in enumerate(v):
                f = ease(pairs[i][j][0]/.052)
                if f > 0:
                    feet[k][i] = (sqrt(d.l1**2 + d.l2**2 + 2*d.l1*d.l2*cos(radians(t))) - lengths[i])/f
    out = []
    for i, rows in enumerate(pairs):
        P = seq[i][1]
        deltas = {}
        for gap, k, u, ankle, hip, end, target in rows:
            move = (0, 0, 0)
            if gap:
                free = min(P[p + k][1] for p in ('heel', 'toe'))
                free = min(free, P['toe' + k + '_end'][1])
                ray = sub(ankle, add(hip, (0, y[i], 0)))
                D = hypot(*ray)
                q = min(.69*free/max(.1, -ray[1]), (w.leg - D - .045)/D, feet[k][i]/D)*ease(gap/.052)
                move = tuple(a*q for a in ray)
            deltas[k] = move
        out.append(((xs[i], y[i], 0.), deltas))
    return out


def polish(w, seq, loads):
    """Alternate projection of root and foot offsets on the detailed chain."""
    ops = changes(w, seq)

    def apply(i, row, t):
        R, P, L = [a.copy() for a in row]
        move, feet = ops[i]
        for name in P:
            if name == 'residual':
                continue
            below = name.startswith(('foot.', 'heel.', 'sole.', 'toe.', 'mid.', 'calc.', 'fore.', 'nav.', 'met', 'MTP', 'PIP', 'DIP', 'IP', 'tip'))
            P[name] = add(P[name], feet['.R' if '.R' in name else '.L'] if below else move)
        for s, k in SIDES:
            leg = NS(s=s, u=timing(w, t, s)[0], yaw=s*w.toeout + w.foot_bias, ankle=P['foot' + k], hip=P['thigh' + k])
            R['thigh' + k], R['shin' + k] = inverse(w, leg)
            P['shin' + k] = offset(leg.hip, R['thigh' + k], (0, -size(w).l1, 0))
            knee_chain(w, R, P, s, k, loads[i][s])
        L = relative(w, R)
        for _, k in SIDES:
            L['thigh' + k] = euler(rel(R['ilium' + k], R['thigh' + k]))
        return R, P, L

    out = [apply(i, row, i/w.n) for i, row in enumerate(seq)]
    knee_goal = slope(w)
    for j in range(5):
        if j < 2:
            shifts = solve(w, out, knee_goal, j)
        elif j == 2:
            shifts = polish_legs(w, out)
        else:
            shifts = refine_joint(w, out)
        ops = [(add(x, y), {k: add(f[k], g[k]) for k in f})
               for (x, f), (y, g) in zip(ops, shifts)]
        out = [apply(i, row, i/w.n) for i, row in enumerate(seq)]
    if w.double < 0:
        # Preserve contact frames. Match the interior vertical acceleration
        # in flight while retaining the original offsets at both endpoints.
        sim = list(dynamics(w, [r[:2] for r in out]))
        h = [100*(q['body_y'] - q['ref_y']) for q in sim]
        for s, k in SIDES:
            air = [i for i in range(w.n) if .5 + w.double < timing(w, i/w.n, s)[0] < .5]
            if len(air) < 3:
                continue
            a, b = air[0], air[-1]
            for i in air[1:-1]:
                dy = mix(h[a], h[b], (i - a)/(b - a)) - h[i]
                R, P, L = out[i]
                out[i] = R, {name:(a[0], a[1] + dy, a[2]) if name != 'residual' else a for name, a in P.items()}, L
    return out, apply

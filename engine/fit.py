"""Fit whole body to reduced dynamics, keeping the two foot trajectories unchanged."""
from math import acos, cos, degrees, dist, hypot, radians, sin, sqrt, tanh
from types import SimpleNamespace as NS

from .geometry import euler, mix, mul, rotation
from .mechanics import dynamics, smooth
from .motion import (
    SIDES, add, arc, ease, forward, height_at, inverse, quick, recovery, relative, size,
    sub, timing,
)


def refine(w, seq):
    # Two damped corrections, using cyclic neighbours. Anchor both ankle centres
    # (including the swing trajectory), then re-solve both knees at fixed link length.
    minimum = 12 if w.double < 0 else 5
    for it in range(2):
        ref = list(dynamics(w, [x[:2] for x in seq]))
        corrections = [smooth([(d['ref_' + j] - d['body_' + j])*100 for d in ref], 1.05) for j in 'xyz']
        out = []
        for i, (R, P, L) in enumerate(seq):
            a, b, c = [x[i] for x in corrections]
            dr = (.82*a, 0, .83*c)
            rise = .77*b
            legs = []
            for s, k in SIDES:
                l = NS(s=s, u=timing(w, i/w.n, s)[0], yaw=s*w.toeout + w.foot_bias, ankle=P['foot' + k], hip=add(P['thigh' + k], dr))
                angle = L['shin' + k][2]
                cap = height_at(w, l, max(minimum, min(45, angle - 5)))
                low = height_at(w, l, angle + 5) if angle < 30 else -50
                rise = min(rise, cap)
                legs.append((k, l, low))
            # Smoothly constrain drop when the knee is near extension.
            floor = max(x[2] for x in legs)
            high = min(height_at(w, l, max(minimum, min(45, L["shin" + k][2] - 5))) for k, l, _ in legs)
            rise = min(high, max(rise, floor))
            W = R.copy()
            for k, l, _ in legs:
                l.hip = add(l.hip, (0, rise, 0))
                W['thigh' + k], W['shin' + k] = inverse(w, l)
            local = relative(w, W)
            root = add(P['hips'], (dr[0], rise, dr[2]))
            r, p = forward(w, root, local)
            out.append((r, p, local))
        seq = out
    return fair(w, seq)


def fair(w, seq):
    # Fair flexion around support transfer using a periodic Gaussian.
    # Translate the pelvis in stance. In swing adjust the ankle along
    # the hip-ankle ray within the available foot clearance.
    sm = {k:smooth([L['shin' + k][2] for _, _, L in seq], 1.32 if w.double < 0 else 1.51) for _, k in SIDES}
    output = []
    for i, (R, P, L) in enumerate(seq):
        legs = []
        for s, k in SIDES:
            u, length, end = timing(w, i/w.n, s)
            l = NS(s=s, u=u, yaw=s*w.toeout + w.foot_bias, ankle=P['foot' + k], hip=P['thigh' + k])
            gap = max(0, min(u - end, 1 - u))
            active = (1 - ease(gap/.096))*(1 if w.double < 0 else min(36, (35/max(6, L["shin" + k][2]))**2))
            goal = sm[k][i]
            delta = height_at(w, l, goal) if active and goal < 65 else 0
            legs.append((k, l, gap, active, goal, delta))
        total = sum(row[3] for row in legs)
        rise = sum(row[3]*row[-1] for row in legs)/max(1., total)
        rise = max(-1.25, min(1.25, rise))
        for k, l, gap, active, goal, delta in legs:
            rise = min(rise, height_at(w, l, 11 if w.double < 0 else 4.5))
        W = R.copy()
        for k, l, gap, active, goal, delta in legs:
            l.hip = add(l.hip, (0, rise, 0))
            if gap > 0:
                clear = min(P['heel' + k][1], P['toe' + k][1], P['toe' + k + '_end'][1])
                d = size(w)
                a = sub(l.ankle, l.hip)
                scale = sqrt(d.l1**2 + d.l2**2 + 2*d.l1*d.l2*cos(radians(goal)))/hypot(*a)
                delta = (scale - 1)*ease(gap/.083)
                if a[1]*delta < -clear*.44:
                    delta = -clear*.44/a[1]
                l.ankle = add(l.ankle, tuple(x*delta for x in a))
            W['thigh' + k], W['shin' + k] = inverse(w, l)
        local = relative(w, W)
        r, p = forward(w, add(P['hips'], (0, rise, 0)), local)
        output.append((r, p, local))
    return output


def finish(w, seq, loads):
    """Project cyclic high-frequency flexion errors onto allowed translations.
    s-curve regulariser on *both* legs; the pelvis is shared, foot pads locked in stance.
    All offsets in cm. Finite differences include the last-to-first sample.
    """
    from .linked import offset, knee_chain, rel
    n = w.n
    d = size(w)
    run = w.double < 0
    estimate = list(dynamics(w, [row[:2] for row in seq]))
    # Use the vertical discrepancy as a soft target, never teleport the body to
    # the force-based solution or violate leg reach to fit it.
    target = smooth([100*(d['ref_y'] - d['body_y']) for d in estimate], .42)
    target = [max(-1.25, min(1.25, (1.11 if run else 1.12)*x)) for x in target]
    if not run:
        # Soft knee-flexion prior in early support. Keep late stance free.
        for i, (R, P, L) in enumerate(seq):
            for s, k in SIDES:
                u, step, end = timing(w, i/n, s)
                if u >= step and u < .93:
                    continue
                q = u/end if u < step else (u - 1)/end
                goal = arc([(0, max(5, w.bend + 1)), (.2, w.load + 4), (.34, w.load + 2), (.57, w.bend + 5), (.8, w.bend + 7), (1, 42)], max(0, q))
                want = height_at(w, NS(hip=P['thigh' + k], ankle=P['foot' + k]), goal)
                target[i] += min(.18, max(0, .23*(want - target[i])))*ease((q + .112)/.15)*ease((.49 - q)/.21)
    if not run:
        brisk = quick(w)
        for i, (R, P, L) in enumerate(seq):
            for s, k in SIDES:
                u, step, end = timing(w, i/n, s)
                if u >= step:
                    continue
                goal = arc([(0, w.bend + 2), (.11, w.load + 2), (.224, w.load + 3 + 11*brisk), (.36, w.load + 1 + 6*brisk), (.53, w.bend + 6), (.70, w.bend + 1), (.85, w.bend + 1), (1, 20)], u/step)
                up = height_at(w, NS(hip=P['thigh' + k], ankle=P['foot' + k]), goal)
                weight = .50 + .15*brisk
                target[i] += weight*ease(u/.091)*ease((step - u)/.119)*max(-.25, min(1.9, up - target[i]))
    # Remove the slow horizontal component of the segmented COM residual.
    # Keep both ankles fixed. Limit travel near full extension and re-solve
    # the two hip-to-ankle constraints before smoothing knee flexion.
    horiz = [smooth([100*(d['ref_' + q] - d['body_' + q]) for d in estimate], 1.04) for q in 'xz']
    shifts = []
    for i, (R, P, L) in enumerate(seq):
        dx, dz = [max(-.45, min(.45, .94*z[i])) for z in horiz]
        for _ in range(15):
            if all(height_at(w, NS(hip=add(P['thigh' + k], (dx, 0, dz)), ankle=P['foot' + k]), 9 if run else 3.9) >= 0 for _, k in SIDES):
                break
            dx *= .6
            dz *= .6
        shifts.append((dx, 0, dz))
    root = [0.]*n
    lift = [[0.]*n for _ in SIDES]
    # Precompute geometry, the admissible change in vertical hip-ankle
    # separation, and a clearance reserve at every sample.
    lim = []
    gaps = []
    legY = []
    angles = []
    for j, (s, k) in enumerate(SIDES):
        ceilings = []
        reserve = []
        heights = []
        flex = []
        for i, (R, P, L) in enumerate(seq):
            leg = NS(ankle=P['foot' + k], hip=add(P['thigh' + k], shifts[i]))
            ceilings.append(max(0., height_at(w, leg, 11 if run else 4.2)))
            clearance = min(P[n + k + tail][1] for n, tail in [('heel', ''), ('toe', ''), ('toe', '_end')])
            reserve.append(max(0., clearance) if clearance > 1e-7 else 0.)
            heights.append(leg.hip[1] - leg.ankle[1])
            flex.append(degrees(acos(max(-1, min(1, (dist(leg.hip, leg.ankle)**2 - d.l1**2 - d.l2**2)/(2*d.l1*d.l2))))))
        lim.append(ceilings)
        gaps.append(reserve)
        legY.append(heights)
        angles.append(flex)

    def residual(a, i):
        return 20*a[i] - 15*(a[i - 1] + a[(i + 1)%n]) + 6*(a[i - 2] + a[(i + 2)%n]) - a[i - 3] - a[(i + 3)%n]

    def bend(a, i):
        return 6*a[i] - 4*(a[i - 1] + a[(i + 1)%n]) + a[i - 2] + a[(i + 2)%n]

    def move(i, ls, vec, lo, hi, stay, curvature, direction):
        cur = vec[i]
        grad = stay*(cur - (target[i] if direction == 1 else 0)) + curvature*bend(vec, i)
        den = stay + 6*curvature
        ds = []
        for j in ls:
            h = legY[j][i] + root[i] - lift[j][i]
            a = angles[j][i]
            jac = -direction*degrees(h/(d.l1*d.l2*sin(radians(a))))
            grad += residual(angles[j], i)*jac
            den += 20*jac*jac
            ds.append((j, h, a))
        step = min(hi, max(lo, cur - 1.28*grad/den)) - cur
        vec[i] += step
        for j, h, a in ds:
            cosnew = cos(radians(a)) + (2*h*direction*step + step*step)/(2*d.l1*d.l2)
            angles[j][i] = degrees(acos(max(-1, min(1, cosnew))))
    initial = target[:]
    for it in range(570 if run else 440):
        if it%8 == 0:
            previous = target
            target = [v - .070*(a + b) for v, a, b in zip(initial, *lift)]
            if run:
                # Raise the weight of large landing errors gradually. Keep
                # the flexion regularizer active to avoid abrupt knee motion.
                for t in range(n):
                    e = 100*(estimate[t]['ref_y'] - estimate[t]['body_y']) - .86*root[t] - .07*(lift[0][t] + lift[1][t])
                    target[t] += max(-1.26, min(1.26, 5.4*(e - max(-.218, min(.218, e)))))
                    target[t] = previous[t]*.73 + .27*target[t]
        for i in (range(n) if it%2 else reversed(range(n))):
            move(i, (0, 1), root, -1.58, min(1.58, lim[0][i] + lift[0][i], lim[1][i] + lift[1][i]), 8.2 if run else (6.1 - 1.3*recovery(w)[0]), 2. if run else 2.8, 1.)
            for j in (0, 1):
                if gaps[j][i]:
                    move(i, (j,), lift[j], max(-.76*gaps[j][i], -4.3 if run else -2.85, root[i] - lim[j][i]), min(4.3 if run else 3.15, .26 + gaps[j][i]), .003 if run else .013, .055 if run else .11, -1.)
    adjusted = {}

    def apply(i, row, t):
        R, P, L = [a.copy() for a in row]
        for name in P:
            if name == 'residual':
                continue
            below = name.startswith(('foot.', 'heel.', 'sole.', 'toe.', 'mid.', 'calc.', 'fore.', 'nav.', 'met', 'MTP', 'PIP', 'DIP', 'IP', 'tip'))
            z = lift[int('.R' in name)][i] if below else root[i]
            P[name] = add(P[name], (0, z, 0) if below else add(shifts[i], (0, z, 0)))
        for j, (s, k) in enumerate(SIDES):
            l = NS(s=s, u=timing(w, t, s)[0], yaw=s*w.toeout + w.foot_bias, ankle=P['foot' + k], hip=P['thigh' + k])
            R['thigh' + k], R['shin' + k] = inverse(w, l)
            P['shin' + k] = offset(l.hip, R['thigh' + k], (0, -d.l1, 0))
            knee_chain(w, R, P, s, k, loads[i][s])
            if k in adjusted:
                R['foot' + k] = mul(R['foot' + k], rotation(adjusted[k][i]))
            assert abs(hypot(*sub(P['shin' + k], l.ankle)) - d.l2) < 1e-7
        L = relative(w, R)
        for s, k in SIDES:
            L['thigh' + k] = euler(rel(R['ilium' + k], R['thigh' + k]))
        return R, P, L
    out = [apply(i, row, i/n) for i, row in enumerate(seq)]
    if run:
        # Re-evaluate the mean horizontal mismatch from the updated segment
        # accelerations. Keep the stance anchors, recompute both leg chains.
        trial = list(dynamics(w, [x[:2] for x in out]))
        shift = [max(-.3, min(.3, 109*sum(v['ref_' + q] - v['body_' + q] for v in trial)/n)) for q in 'xz']
        for i, (R, P, L) in enumerate(out):
            # A small constant offset cannot shorten either link.
            dr = (shift[0], 0, shift[1])
            room = min(height_at(w, NS(hip=add(P['thigh' + k], dr), ankle=P['foot' + k]), 11) for _, k in SIDES)
            root[i] += min(0., room)
            shifts[i] = add(shifts[i], dr)
        out = [apply(i, row, i/n) for i, row in enumerate(seq)]
        # With both feet free, the same vertical shift for every segment
        # preserves joint angles. Limit downward motion by actual clearance.
        refined = list(dynamics(w, [x[:2] for x in out]))
        for i, dyn in enumerate(refined):
            if not gaps[0][i] or not gaps[1][i]:
                continue
            low = min(gaps[j][i] + lift[j][i] for j in (0, 1))
            shift = max(-.86*low, min(.85, 100*(dyn['ref_y'] - dyn['body_y'])))
            root[i] += shift
            for j in (0, 1):
                lift[j][i] += shift
            out[i] = apply(i, seq[i], i/n)
    if not run:
        # Advance recovery by changing ankle distance along the existing ray.
        # Re-solve both links, never change the displayed channels directly.
        small, _ = recovery(w)
        quickstep = quick(w)
        energy = max(small*.47, quickstep*(.26 + .74*ease((82 - w.leg)/13)))
        for j, (s, k) in enumerate(SIDES):
            current = [L['shin' + k][2] for R, P, L in out]
            if not energy:
                continue
            target = []
            limits = []
            for i, (_, P, L) in enumerate(out):
                u, step, end = timing(w, i/n, s)
                v = (u - end)/(1 - end)
                wgt = energy*ease(v/.22)*ease((1 - v)/.59)
                pos = i + wgt*n*.043
                goal = mix(current[int(pos)%n], current[(int(pos) + 1)%n], pos%1)
                goal += wgt*(1.2 + 1.8*ease((w.leg - 63)/6))*ease((v - .08)/.16)*ease((.52 - v)/.19)
                target.append(goal)
                clear = min(P['heel' + k][1], P['toe' + k][1], P['toe' + k + '_end'][1])
                ray = sub(P['foot' + k], P['thigh' + k])
                long = hypot(*ray)*(1 - .56*clear/ray[1])
                lower = degrees(acos(min(1, max(-1, (long*long - d.l1*d.l1 - d.l2*d.l2)/(2*d.l1*d.l2)))))
                freedom = energy*ease(v/.16)*ease((1 - v)/.36)
                limits.append((max(lower, current[i] - 14*freedom), current[i] + 14*freedom) if v > 0. else (current[i], current[i]))
            # Minimum third difference within the available swing clearance.
            curved = current.copy()
            for it in range(110):
                for i, (lo, hi) in enumerate(limits):
                    if hi <= lo:
                        continue
                    gradient = residual(curved, i) + .58*(curved[i] - target[i])
                    curved[i] = max(lo, min(hi, curved[i] - 1.28*gradient/20.58))
            offsets = []
            for i, (_, P, L) in enumerate(out):
                scale = sqrt(d.l1**2 + d.l2**2 + 2*d.l1*d.l2*cos(radians(curved[i])))/hypot(*sub(P['foot' + k], P['thigh' + k]))
                offsets.append(scale - 1 if limits[i][1] > limits[i][0] else 0.)
            for i, (R, P, L) in enumerate(out):
                if not offsets[i] or gaps[j][i] < 1e-7:
                    continue
                u, step, end = timing(w, i/n, s)

                clear = min(P['heel' + k][1], P['toe' + k][1], P['toe' + k + '_end'][1])
                ray = sub(P['foot' + k], P['thigh' + k])
                factor = min(offsets[i], -.55*clear/ray[1])
                delta = tuple(a*factor for a in ray)
                for name in P:
                    if k in name and name.startswith(('foot.', 'heel.', 'sole.', 'toe.', 'mid.', 'calc.', 'fore.', 'nav.', 'met', 'MTP', 'PIP', 'DIP', 'IP', 'tip')):
                        P[name] = add(P[name], delta)
                leg = NS(s=s, u=timing(w, i/n, s)[0], yaw=s*w.toeout + w.foot_bias, ankle=P['foot' + k], hip=P['thigh' + k])
                R['thigh' + k], R['shin' + k] = inverse(w, leg)
                P['shin' + k] = offset(leg.hip, R['thigh' + k], (0, -d.l1, 0))
                knee_chain(w, R, P, s, k, loads[i][s])
                L.update(relative(w, R))
                for _, side in SIDES:
                    L['thigh' + side] = euler(rel(R['ilium' + side], R['thigh' + side]))
    # Redistribute rapid changes of sagittal rotation between talocrural
    # and subtalar frames about the existing ankle centre. No pad moves.
    for _, k in SIDES:
        current = [L['foot' + k][2] for R, P, L in out]
        slow = smooth(current, 1.22)
        filtered = smooth(slow, 1.22)
        adjusted[k] = [1.8*tanh((2*y - z - x)/1.8) for x, y, z in zip(current, slow, filtered)]
        for i, (R, P, L) in enumerate(out):
            R['foot' + k] = mul(R['foot' + k], rotation(adjusted[k][i]))
            L['foot' + k] = euler(rel(R['shin' + k], R['foot' + k]))
    from .tune import polish
    final, again = polish(w, out, loads)
    return final, lambda i, row, t: again(i, apply(i, row, t), t)


def balance(w, seq, loads):
    """Iterated 20-segment COM fit with a shared translation, fixed support
    points and fresh IK each pass. Translation in cm, accelerations in SI.
    A constant change of mean COM height leaves vertical force unchanged.
    """
    from .linked import offset, knee_chain, rel, clamp
    n = w.n
    d = size(w)
    floor = 11 if w.double < 0 else 4.2

    def support(name):
        return name.startswith(('foot.', 'heel.', 'sole.', 'toe.', 'mid.', 'calc.', 'fore.', 'nav.', 'met', 'MTP', 'PIP', 'DIP', 'IP', 'tip'))
    ops = []
    for iteration in range(4):
        sim = list(dynamics(w, [r[:2] for r in seq]))
        gain = (.83, .82, .74, .6)[iteration]
        err = [smooth([100*(r['ref_' + a] - r['body_' + a]) for r in sim], .79) for a in 'xyz']
        plans = []
        for i, (R, P, L) in enumerate(seq):
            dx, dy, dz = [clamp(gain*v[i], -1.65, 1.65) for v in err]
            cap = 10.
            swing = {}
            for s, k in SIDES:
                u, _, end = timing(w, i/n, s)
                free = max(0, min(u - end, 1 - u))
                # Move the free ankle only in mid-swing, leave both endpoints fixed.
                frac = .62*ease(free/.116)
                clearance = min(P['heel' + k][1], P['toe' + k][1], P['toe' + k + '_end'][1])
                move = (dx*frac, max(-.18*max(0, clearance), dy*frac), dz*frac)
                swing[k] = move
                l = NS(hip=add(P['thigh' + k], (dx, 0, dz)), ankle=add(P['foot' + k], move))
                cap = min(cap, height_at(w, l, floor))
            plans.append((dx, dy, dz, cap, swing))
        # Choose a near-extension reserve at each landing. Re-centre the
        # whole periodic height trajectory without changing the vertical impulse.
        reserve = 1.32 if w.double >= 0 else 1.25
        if iteration == 3:
            for i, (R, P, L) in enumerate(seq):
                dx, dy, dz, cap, swing = plans[i]
                for s, k in SIDES:
                    u, step, end = timing(w, i/n, s)
                    gap = max(0, min(u - end, 1 - u))
                    if gap > 0:
                        continue
                    limit = (18.2 if w.double < 0 else max(4.8, w.bend + 1.)) if u < .03 or u > .97 else floor
                    leg = NS(hip=add(P['thigh' + k], (dx, 0, dz)), ankle=add(P['foot' + k], swing[k]))
                    reserve = min(reserve, height_at(w, leg, limit) - dy)
        # No requirement that the person stand at a predetermined mean height.
        # Leave more room at near-extension instead of clipping just one frame.
        offset_y = clamp(max(y - cap for _, y, _, cap, _ in plans)*.80, 0, .94)
        if iteration == 3 and reserve > 0:
            offset_y = -.95*reserve
            for i, (R, P, L) in enumerate(seq):
                dx, dy, dz, cap, swing = plans[i]
                for s, k in SIDES:
                    u, step, end = timing(w, i/n, s)
                    gap = max(0, min(u - end, 1 - u))
                    move = (0, -offset_y*ease(gap/(.066 if w.double < 0 else .067)), 0)
                    swing[k] = add(swing[k], move)
                cap = min(height_at(w, NS(hip=add(P['thigh' + k], (dx, 0, dz)), ankle=add(P['foot' + k], swing[k])), floor) for s, k in SIDES)
                plans[i] = (dx, dy, dz, cap, swing)
        desired = [min(cap, y - offset_y) for _, y, _, cap, _ in plans]
        for _ in range(2):
            soft = smooth(desired, .84)
            desired = [min(y, z) for y, z in zip(desired, soft)]
        motion = [((x, desired[i], z), swing) for i, (x, y, z, cap, swing) in enumerate(plans)]
        def shift(i, row, t, motion=motion):
            R, P, L = [q.copy() for q in row]
            move, foot = motion[i]
            for name in P:
                if name == 'residual':
                    continue
                P[name] = add(P[name], foot['.R' if '.R' in name else '.L'] if support(name) else move)
            for s, k in SIDES:
                l = NS(s=s, u=timing(w, t, s)[0], yaw=s*w.toeout + w.foot_bias, ankle=P['foot' + k], hip=P['thigh' + k])
                R['thigh' + k], R['shin' + k] = inverse(w, l)
                P['shin' + k] = offset(l.hip, R['thigh' + k], (0, -d.l1, 0))
                knee_chain(w, R, P, s, k, loads[i][s])
            return R, P, L
        ops.append(shift)
        seq = [shift(i, row, i/n) for i, row in enumerate(seq)]

    def again(row):
        for fun in ops:
            row = fun(0, row, 1.)
        return row
    return seq, again

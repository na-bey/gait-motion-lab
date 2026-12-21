"""Motion of the smaller segments. Angles in degrees, distances in cm.
Each pose is a constrained expansion of a coarse virtual stride, not measured motion.
"""
from functools import lru_cache
from math import acos, atan2, cos, degrees, dist, exp, hypot, pi, radians, sin, sqrt, tau
from types import SimpleNamespace as NS

from . import posture
from .arms import active, look
from .geometry import SPINE, euler, matvec, mix, mul, rotation, transpose
from .mechanics import lerp
from .motion import SIDES, add, height_at, inverse, relative, size, sub, timing, tree


def offset(p, r, d):
    return add(p, matvec(r, d))


def rel(A, B):
    return mul(transpose(A), B)


def scale(v, k):
    return tuple(x*k for x in v)


def clamp(x, a, b):
    return max(a, min(b, x))



LEVELS = ['L' + str(i) for i in range(5, 0, -1)] + ['T' + str(i) for i in range(12, 0, -1)] + ['C' + str(i) for i in range(7, 0, -1)]
# Constructed spinal guide in cm. These are static design coordinates at each
# vertebral level, not samples from a gait recording.
HEIGHT = [10, 14, 18, 22, 26] + [28.35 + i*2.03 for i in range(12)] + [51.94 + i*1.25 for i in range(7)]
BACK = [-5, -3.4, -2.7, -3.1, -4.3, -5.11, -5.68, -6.22, -6.7, -7.13, -7.42, -7.53, -7.52, -7.31, -7.05, -6.67, -6.03, -5.5, -4.78, -3.96, -3.14, -2.34, -1.68, -1.25]


def digits(i):
    return ['MTP' + str(i)] + (['IP1'] if i == 1 else ['PIP' + str(i), 'DIP' + str(i)])


def pelvis(w, t, R, P, forces):
    a = t*tau
    f = w.height/168
    # SI micromotion in a constrained pelvic ring. The large rotation is that of the whole pelvis.
    pelvis = R['hips']
    root = P['hips']
    overall = sum(forces.values())
    differential = forces[1] - forces[-1]
    sac = mul(pelvis, rotation(.098*sin(2*a - .83) + .029*(overall - 1), .023*sin(a) + .014*differential, .037*cos(a - .26) + .011*differential))
    R['sacrum'] = sac
    P['sacrum'] = offset(root, pelvis, (0, (8 - .012*cos(2*a - .29))*f, -5.7*f))
    for s, k in SIDES:
        u = timing(w, t, s)[0]*tau
        load = forces[s]
        ipsi = load - forces[-s]
        si = offset(P['sacrum'], sac, (s*w.asis*.148, (-2 + .0047*ipsi)*f, (-.2 + .0038*load)*f))
        r = mul(sac, rotation(.072*sin(u + .67) - .048*sin(2*a - .83) + .037*ipsi, s*(.035*cos(u) + .011*load), s*(.044*sin(u - .38) + .012*ipsi)))
        R['ilium' + k] = r
        P['ilium' + k] = si
        P['thigh' + k] = offset(si, r, (s*(w.hip/2 - w.asis*.148), -6*f, 5.9*f))
        P['asis' + k] = offset(si, r, (s*w.asis*.352, 2*f, 12.9*f))
        P['pub' + k] = offset(si, r, (-s*w.asis*.148, -8.7*f, 13.8*f))


def axis(w, t, R, P):
    f = w.height/168
    b = (w.height - 1.102*w.leg)/79
    a = t*tau
    gain = 1.38 if w.double < 0 else .9
    p = P['sacrum']
    r = R['sacrum']
    lastY, lastZ = 8*f, -5.7*f
    lean = w.lean + (.65*cos(2*a - .92) if w.double >= 0 else -3.25*cos(2*a + .88))
    turn = w.twist*cos(a - tau*w.lag)
    lateral = -w.side*sin(a - .22)
    Z, Y, X = euler(r)
    # Determine the lateral response on the actual 24-level spine.
    from .steady import solve, distribute, target
    spine = []
    vectors = []
    weights = []
    style = []
    # Different phase, curvature and rotation sharing by region.
    guide = []
    offsets, nod = posture.angles(w, t)
    if w.posture:
        tilt, turnhead = posture.offaxis(w, t, 24)
        R["head"] = mul(R["head"], rotation(nod, turnhead, tilt))
    for i, (name, h, z) in enumerate(zip(LEVELS, HEIGHT, BACK)):
        n = 'v' + name
        if i < 17:
            m = (i + 1)/17
            # Small transverse-plane share at the lumbar levels; thoracic counter-rotation.
            mixY = .19*(i + 1)/5 if i < 5 else .19 + .81*(i - 4)/12
            x = mix(X, lean, m) - w.curve*sin(pi*m) + gain*sin(m*pi)*1.18*sin(2*a - .83 - 2.4*m)
            y = mix(Y, turn, mixY) + gain*1.02*sin(m*pi)*sin(a - 2*m)
            zz = mix(Z, lateral, m) + gain*1.05*sin(m*pi)*sin(a - .21 - 1.87*m)

        else:
            j = (i - 16)/7
            x = mix(lean, w.gaze, j) + (.91*w.curve + 1.1)*sin(j*pi) + .68*j*sin(2*a - .5*j)
            y = mix(turn, .21*turn + look(w, a), [.09, .17, .26, .36, .45, .54, .96][i - 17]) + .53*sin(j*pi)*cos(a - j)
            zz = mix(lateral, .32*lateral, j) + .75*sin(j*pi)*sin(a - .44*j)
        # Neutral orientation excludes intentional left lean / turn. Restore
        # these *after* the solve so the requested posture is not cancelled.
        vectors.append((0, h*b - lastY, z*f - lastZ))
        spine.append(rotation(x + offsets[i], y, zz))
        style.append(posture.offaxis(w, t, i))
        weights.append(sin(pi*min(1., (i + 1)/18)) if i < 17 else 0.)
        lastY = h*b
        lastZ = z*f
    vectors.append((0, 60*b - lastY, -lastZ))
    start = sub(P['sacrum'], P['hips'])[0]
    target_x = target(w, t) - start - matvec(R['head'], (0, 9.5*b, 0))[0]
    roll = solve([r] + spine, vectors, [0] + weights, target_x)
    for i, (name, h, z) in enumerate(zip(LEVELS, HEIGHT, BACK)):
        n = 'v' + name
        p = offset(p, r, vectors[i])
        dr, dy = style[i]
        r = spine[i]
        if dr or dy:
            zz, y, x = euler(r)
            r = rotation(x, y + dy, zz + dr)
        r = mul(rotation(z=weights[i]*roll), r)
        R[n] = r
        P[n] = p
        guide.append((h, offset(p, r, (0, 0, -z*f)), r))
    P['head'] = offset(p, r, (0, 60*b - lastY, -lastZ))
    for name, h in zip([*SPINE, 'neck'], [10, 14, 18, 22, 26, 31, 39, 47, 54]):
        j = next(j for j, g in enumerate(guide) if g[0] >= h)
        if h == guide[j][0]:
            P[name] = guide[j][1]
        else:
            P[name] = lerp(guide[j - 1][1], guide[j][1], (h - guide[j - 1][0])/(guide[j][0] - guide[j - 1][0]))
        R[name] = guide[j][2]
    P['head_end'] = offset(P['head'], R['head'], (0, 19*b, 0))


def shoulder(w, t, R, P, s, k):
    f = w.height/168
    b = (w.height - 1.102*w.leg)/79
    u = timing(w, t, s)[0]*tau
    swing = (w.arm + s*w.arm_bias)/20
    # Clavicle with a fixed length from SC to AC, plus independent elevation and retraction.
    clav = rotation(1.33*swing*sin(u - .16), s*3.3*swing*cos(u - .2), s*(.63 + 1.48*swing*sin(u + .57)))
    if w.posture:
        clav = mul(clav, rotation(0, -s*posture.gain(w)*posture.style(w)[-1]))
    raised = active(w, s)
    if raised:
        swing = .34
        elev, advance = (5.1, -4.8) if w.gesture == 2 else (2.2, -8.1)
        clav = rotation(.8*sin(u), s*(advance + 1.3*cos(u)), s*(elev + .91*sin(u + .47)))
    sc = (1.7*s*f, 1.4*b, 6*f)
    rod = ((w.shoulders/2 - 3*f)*s, 2.4*b, -6.7*f)
    ac = offset(sc, clav, rod)
    # Solve the internal/external rotation of the blade so one representative
    # medial contact point stays on a thorax ellipsoid. Preserve the whole blade.
    ref = (-s*6.7*w.shoulders/34, -7.25*b, -6.96*f)
    rest = add(add(sc, rod), ref)
    rx = .568*w.shoulders
    ry = 18*b
    centerY = -6*b
    rz = -rest[2]/sqrt(1 - (rest[0]/rx)**2 - ((rest[1] - centerY)/ry)**2)
    up = -2.66*swing*cos(u - .15) + .46*sin(2*u - .53)
    tilt = 1.13*swing*sin(u - .25) + .63*cos(2*u)
    if raised:
        up += 9.4 if w.gesture == 2 else 5.8
        tilt -= 3.4 if w.gesture == 2 else 1.9

    def blade(angle):
        return rotation(tilt, s*angle, s*up)

    def error(angle):
        x, y, z = offset(ac, blade(angle), ref)
        return (x/rx)**2 + ((y - centerY)/ry)**2 + (z/rz)**2 - 1
    lo = -36
    hi = 36
    assert error(lo) > 0 and error(hi) < 0, (w.code, t, k, error(lo), error(hi))
    for _ in range(24):
        m = (hi + lo)/2
        if error(m) > 0:
            lo = m
        else:
            hi = m
    yaw = (hi + lo)/2
    A = R['chest']
    o = P['chest']
    P['clavicle' + k] = offset(o, A, sc)
    R['clavicle' + k] = mul(A, clav)
    P['scapula' + k] = offset(o, A, ac)
    R['scapula' + k] = mul(A, blade(yaw))
    for n in ('upper_arm', 'forearm', 'hand'):
        parent, off, _ = tree(w)[n + k]
        P[n + k] = offset(P[parent], R[parent], off)
    P['hand' + k + '_end'] = offset(P['hand' + k], R['hand' + k], (0, -14*f, 0))
    return abs(error(yaw))


def foot_chain(w, t, R, P, s, k, forces):
    d = size(w)
    f = w.height/168
    u, step, end = timing(w, t, s)
    p = u/end
    free = max(0, (u - end)/(1 - end))
    # Soft early stance loading, then recoil. Increase reserve in flight.
    timing_load = sin(pi*min(1, p))**2
    load = .57*timing_load + .43*min(1.65, forces[s])
    recover = sin(pi*free)**2
    late = sin(pi*clamp((p - .48)/.52, 0, 1))**2
    running = w.double < 0
    ev = -1.36*cos(tau*u) + load*(4.36 if running else 3.73) - 4.81*late + .64*sin(tau*u)
    # Heel, ball and terminal pad retain the primary support trajectory.
    foot = 'foot' + k
    h = P['heel' + k]
    B = P['toe' + k]
    R['sole' + k] = soleR = R[foot]
    P['sole' + k] = P[foot]
    # Separate calcaneus orientation and talar block. The sagittal rotation
    # previously attributed wholly to the ankle is shared between the links.
    calc = mul(soleR, rotation(1.34*load - 2.18*late + .91*recover, s*(-.32*ev + .36*recover), s*ev))
    st = offset(h, calc, (0, d.a - 2.24*f, d.heel - .92*f))
    P['calc' + k] = st
    R['calc' + k] = calc
    x = euler(rel(soleR, R['shin' + k]))[2]
    tal = mul(soleR, rotation(clamp(.235*x, -4, 6.9), s*.14*ev, s*.31*ev))
    R[foot] = tal
    P[foot] = offset(st, tal, (0, 2.24*f, .92*f))
    # Transverse tarsal region, navicular and TMT. The forefoot points
    # back towards the fixed metatarsal pad, closing the arch.
    chopart = offset(st, calc, (0, 3.59*f - (d.a - 2.24*f), 4.61*f))
    R['mid' + k] = mid = mul(calc, rotation(2.24*load - 2.09*late, s*.41*ev, -s*.57*ev))
    P['mid' + k] = chopart
    tmt = offset(chopart, mid, (0, -.91*f, 3.61*f))
    line = matvec(transpose(soleR), sub(B, tmt))
    pitch = degrees(atan2(-line[1], line[2])) - degrees(atan2(2.68, 6.12))
    yaw = degrees(atan2(line[0], line[2]))
    P['fore' + k] = tmt
    R['fore' + k] = mul(soleR, rotation(pitch, yaw, -s*.31*ev))
    P['nav' + k] = offset(chopart, mid, (-1.48*s*f, .34*f, 1.01*f))
    # Five digital chains; flexion in swing, extension under the toe rocker.
    # The hallux is the longest ray. A terminal central soft pad keeps the pivot flat.
    for i in range(1, 6):
        x = (i - 3)*1.74*s*f
        L = [6.8, 6.54, 5.94, 5.17, 4.24][i - 1]*f
        v = (1.37 - .089*i)*f
        # Each ray spans its own TMT and MTP. Hold the distal pad, spread
        # the transverse arch slightly and project the base onto a sphere
        # around the head, keeping the metatarsal length constant.
        j = i - 1
        dx = (i - 3)*1.74
        a = dx*.77
        b = [-.02, .23, .19, -.01, -.27][j]
        c = [.33, -.47, -.3, -.45, -.59][j]
        drop = (.16*load - .12*late)*[.15, 1, .96, .78, .15][j]
        arc = [0, .31, .34, .21, 0][j]
        z0 = [-.08, .05, -.12, -.42, -.79][j]
        ray = offset(B, R['toe' + k], (x*(1 + .036*load - .018*late), v + f*(arc - drop), z0*f))
        guide = offset(tmt, R['fore' + k], (a*s*f, (b + .032*(i - 3)*load)*f, c*f))
        length = f*hypot(dx - a, v/f + arc - 2.68 - b, 5.9 + z0 - c)
        direct = sub(ray, guide)
        base = sub(ray, scale(direct, length/hypot(*direct)))
        name = 'met' + str(i) + k
        P[name] = base
        dx, dy, dz = matvec(transpose(soleR), direct)
        R[name] = mul(soleR, rotation(degrees(atan2(-dy, hypot(dx, dz))), degrees(atan2(dx, dz))))
        assert abs(dist(base, ray) - length) < 1e-7
        q = R['toe' + k]
        for j, n in enumerate(digits(i)):
            ext = -(.73*i + .54)*late - (1.29 + .87*i)*load
            curl = (1.2*i + 3.8)*recover*(.77 + .21*w.step/w.leg)
            angle = (ext - .53*curl) if j == 0 else .71*curl - (.18*i)*late
            q = mul(q, rotation(angle, 0, 0))
            R[n + k] = q
            P[n + k] = ray
            ray = offset(ray, q, (0, 0, L*([.573, .427] if i == 1 else [.46, .30, .24])[j]))
        P['tip' + str(i) + k] = ray


def knee_chain(w, R, P, s, k, load):
    # Long-axis rotation never changes either endpoint of the tibia.
    f = w.height/168
    femur = R['thigh' + k]
    flex = euler(rel(femur, R['shin' + k]))[2]
    spin = s*(3.25 - 6.65*(1 - exp(-flex/32)) - .46*load)
    R['shin' + k] = mul(R['shin' + k], rotation(y=spin))
    # In the femoral frame, the patellar apex follows a circular guide.
    # Intersect it with a fixed tendon-length sphere at the tibial tuberosity.
    x, y, z = matvec(rel(femur, R['shin' + k]), (0, -4.65, 3.3))
    off = s*(.06 + .24*exp(-flex/24) - .06*sin(radians(flex)))
    radius = 4.48
    d = hypot(y, z)
    theta = atan2(y, z) + acos((radius**2 + d*d + (off - x)**2 - 4.2**2)/(2*radius*d))
    apex = (off, radius*sin(theta), radius*cos(theta))
    assert abs(dist(apex, (x, y, z)) - 4.2) < 1.e-7
    pat = 'patella' + k
    R[pat] = mul(femur, rotation(.64*flex + 3, .49*spin, s*1.7*sin(radians(flex))))
    P[pat] = offset(offset(P['shin' + k], femur, scale(apex, f)), R[pat], (0, 1.86*f, 0))


def expand(w, t, frame, forces=None):
    # Solve the complete pose from the coarse stride without altering the input.
    R, P, L = [dict(x) for x in frame]
    if forces is None:
        forces = {1:0., -1:0.}
    pelvis(w, t, R, P, forces)
    for s, k in SIDES:
        foot_chain(w, t, R, P, s, k, forces)
    legs = []
    rise = 0.
    for s, k in SIDES:
        l = NS(u=timing(w, t, s)[0], ankle=P['foot' + k], hip=P['thigh' + k], yaw=s*w.toeout + w.foot_bias, s=s)
        legs.append((l, k))
        rise = min(rise, height_at(w, l, 11 if w.double < 0 else 4.2))
    for n in ['hips', 'sacrum'] + [n + k for _, k in SIDES for n in ['ilium', 'pub', 'asis', 'thigh']]:
        P[n] = add(P[n], (0, rise, 0))
    axis(w, t, R, P)
    err = 0
    for l, k in legs:
        l.hip = P['thigh' + k]
        R['thigh' + k], R['shin' + k] = inverse(w, l)
        P['shin' + k] = offset(l.hip, R['thigh' + k], (0, -size(w).l1, 0))
        knee_chain(w, R, P, l.s, k, forces[l.s])
        assert dist(offset(P['shin' + k], R['shin' + k], (0, -size(w).l2, 0)), l.ankle) < 1e-6
        err = max(err, shoulder(w, t, R, P, l.s, k))
    L = relative(w, R)
    for s, k in SIDES:
        L['thigh' + k] = euler(rel(R['ilium' + k], R['thigh' + k]))
    P['residual'] = err
    return R, P, L


@lru_cache(None)
def channels():
    rows = [('仙骨／骨盤', 'hips', 'sacrum')]
    parent = 'sacrum'
    for n in LEVELS + ['head']:
        name = '後頭部' if n == 'head' else n
        child = 'head' if n == 'head' else 'v' + n
        rows.append((name + '／' + ('仙骨' if parent == 'sacrum' else parent[1:]), parent, child))
        parent = child
    for s, k in SIDES:
        sign = '左 ' if s == 1 else '右 '
        def link(n, p, c):
            rows.append((sign + n, p if p in ('sacrum', 'chest') else p + k, c + k))
        link('寛骨／仙骨', 'sacrum', 'ilium')
        link('胸鎖関節', 'chest', 'clavicle')
        link('肩鎖関節', 'clavicle', 'scapula')
        link('肩甲骨／胸郭', 'chest', 'scapula')
        link('肩甲上腕関節', 'scapula', 'upper_arm')
        link('肘', 'upper_arm', 'forearm')
        link('手首', 'forearm', 'hand')
        link('股関節', 'ilium', 'thigh')
        link('膝', 'thigh', 'shin')
        link('距腿関節', 'shin', 'foot')
        link('距骨下関節', 'foot', 'calc')
        link('中足部／後足部', 'calc', 'mid')
        link('前足部／中足部', 'mid', 'fore')
        for i in range(1, 6):
            prev = 'met' + str(i)
            for j, n in enumerate(digits(i)):
                link('第' + str(i) + '趾 ' + n[:-1], prev, n)
                prev = n
    for s, k in SIDES:
        sign = '左 ' if s == 1 else '右 '
        rows.append((sign + '膝蓋骨／大腿骨', 'thigh' + k, 'patella' + k))
        for i in range(1, 6):
            rows.append((sign + '第' + str(i) + '中足骨／前足部', 'fore' + k, 'met' + str(i) + k))
    return rows


def observations(R):
    return [euler(rel(R[a], R[b]))[::-1] for _, a, b in channels()]

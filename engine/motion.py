"""Three-dimensional procedural walking. cm, X left, Y up, Z forward."""
from functools import lru_cache
from math import acos, atan2, cos, degrees, hypot, pi, radians, sin, sqrt, tau
from types import SimpleNamespace as NS

from .arms import look, pose_arm
from .geometry import SHARE, SPINE, euler, matvec, mix, mul, rotation, sample, transpose


SIDES = ((1, '.L'), (-1, '.R'))


def ease(x):
    x = min(1, max(0, x))
    return x*x*(3 - 2*x)


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def sub(a, b):
    return tuple(i - j for i, j in zip(a, b))


def softmax(a, b, r=.32):
    return max(a, b) + max(r - abs(a - b), 0)**2/(4*r)


def arc(rows, x):
    # non-looping cubic, zero tangent at endpoints
    return sample([(0, rows[0][1])] + [(.1 + .8*t, y) for t, y in rows] + [(.96, rows[-1][1]), (1, rows[0][1])], .1 + .8*min(1, max(0, x)))[0]


@lru_cache(None)
def size(w):
    f = w.height/168
    a = w.leg*.102
    return NS(a=a, heel=5.6*f, ball=13.2*f, tip=6.8*f, l1=w.leg*w.upper, l2=w.leg*(1 - w.upper))


@lru_cache(None)
def tree(w):
    d = size(w)
    f = w.height/168
    body = (w.height - w.leg - d.a)/79.
    tr = {'hips':(None, (0, 0, 0), None)}
    prev = 'hips'
    for j, h in zip(SPINE, (10, 4, 4, 4, 4, 5, 8, 8)):
        tr[j] = (prev, (0, h*body, 0), None)
        prev = j
    tr['neck'] = ('chest', (0, 7*body, 0), None)
    tr['head'] = ('neck', (0, 6*body, 0), (0, 19*body, 0))
    for s, k in SIDES:
        tr['clavicle' + k] = ('chest', (1.7*s*f, 1.4*body, 6*f), None)
        tr['scapula' + k] = ('clavicle' + k, ((w.shoulders/2 - 3*f)*s, 2.4*body, -6.7*f), None)
        tr['upper_arm' + k] = ('scapula' + k, (1.3*f*s, -2.3*body, .7*f), None)
        tr['forearm' + k] = ('upper_arm' + k, (0, -30*f, 0), None)
        tr['hand' + k] = ('forearm' + k, (0, -25*f, 0), (0, -14*f, 0))
        tr['thigh' + k] = ('hips', (s*w.hip/2, 0, 0), None)
        tr['shin' + k] = ('thigh' + k, (0, -d.l1, 0), None)
        tr['foot' + k] = ('shin' + k, (0, -d.l2, 0), None)
        tr['toe' + k] = ('foot' + k, (0, -d.a, d.ball), (0, 0, d.tip))
    return tr


def sole(w, pitch, free):
    d = size(w)
    # Heel rocker then forefoot rocker. Toes remain horizontal in late stance.
    p = radians(pitch)
    pivot = d.ball if p >= 0 else -d.heel
    shift = pivot*(1 - cos(p)) + d.a*sin(p)
    toe = pitch if pitch < 0 else mix((35*ease((pitch - 14)/67) if w.double < 0 else 27*ease((pitch - 20)/50)), pitch, ease(free/.43))
    if pitch > 0:
        shift += d.tip*(1 - cos(radians(toe)))
    depth = d.a*cos(p) + pivot*sin(p) + d.tip*max(0, sin(radians(toe)))
    return shift, depth, toe


def timing(w, t, s):
    right = .5 + w.time_bias
    length = right if s > 0 else 1 - right
    phase = (t - (0 if s > 0 else right))%1
    end = length + w.double
    return phase, length, end


def recovery(w):
    # Small frames have shorter swing time. Low lift and limited heel rocker
    # otherwise compound into an excessively shallow recovery.
    small = 1 - ease((w.leg - 66)/12)
    short = ease((58 - w.flex)/10)
    return small, short


def quick(w):
    return ease((w.step/w.leg - .77)/.27)*ease((1.2*w.step/w.n/sqrt(w.height/175) - 1.08)/.45)


def foot(w, t, s, shoe):
    u, length, end = timing(w, t, s)
    f = max(0, (u - end)/(1 - end))
    # Pitch rate tapers off at contact, toe-off and flat foot.
    reach = ease((w.step/w.leg - .67)/.21)
    slow = ease((1.04 - 1.2*w.step/w.n/sqrt(w.height/175.))/.32)
    flat = .092 - .020*slow
    roll = (.50 + .113*slow)*length
    if u < flat:
        pitch = -(w.landing + 4.25*reach)*(1 - u/flat)**1.83
    elif u < roll:
        pitch = 0.
    else:
        # Carry angular velocity through toe-off, crest in early swing.
        start = roll
        m = length - start
        duration = 1 - start
        def at(idx):
            return (m + w.double + idx*(1 - end))/duration
        pitch = arc([(0, 0), (.30*m/duration, .014*w.push), (.63*m/duration, .033*w.push), (.83*m/duration, .098*w.push), (m/duration, (.278 - .08*slow + .060*reach)*w.push),
                   ((m + .57*w.double)/duration, (.78 - .15*slow + .017*reach)*w.push), (at(0), 1.22*w.push),
                   (at(.112), w.push*1.315), (at(.265), w.push*1.04), (at(.41), .56*w.push),
                   (at(.55), .21*w.push), (at(.71), -.53*w.landing), (at(.92), -1.17*(w.landing + 4.25*reach)), (1, -(w.landing + 4.25*reach))],
                   (u - start)/duration)
    small, short = recovery(w)
    pitch += (1.5*small + 6*short)*ease((u - .47)/.12)*ease((1 - u)/.24)
    if f:
        pitch += (4*small + 6*short)*ease(f/.092)*ease((.64 - f)/.40)
        pitch -= 6.75*small*ease(f/.13)*ease((.48 - f)/.22)
    if small and u > roll:
        # Smooth the forefoot rocker continuously through toe-off for short legs.
        crest = ease((u - .38)/.264)*ease((.885 - u)/.246)
        pitch = mix(pitch, crest*(w.push + 10), 0.32*small*ease((1 - u)/.17))
    if 0 < w.age <= 13:
        pitch *= 1 - (.14 + .28*quick(w))*ease((u - .30)/.105)*ease((.565 - u)/.083)
    shift, depth, toe = shoe(w, pitch, f)
    yaw = s*w.toeout + w.foot_bias
    az = radians(yaw)
    # Keep foot placement fixed on the ground, including when the step time changes.
    bias = (w.length_bias - 2*w.step*w.time_bias)
    z = (.435 + .016*reach + min(.034, max(-.012, .126*(w.step/w.leg - .63) + .00115*(w.lean - 4))))*w.step - .5*s*bias - 2*w.step*u
    z += 2*w.step*arc([(0, 0), (.12, .043), (.28, .228), (.49, .535), (.69, .805), (.85, .951), (1, 1)], f)
    if 0 < w.age <= 13:
        z += w.step*(.034 + .038*quick(w))*ease(f/.17)*ease((.41 - f)/.21)
    z += .015*w.step*quick(w)*ease(f/.25)*ease((.80 - f)/.42)
    z += w.step*(0.05*small + .044*short)*ease(f/.24)*ease((.62 - f)/.32)
    x = s*(w.width*.5 + w.sweep*sin(pi*f)**2)
    return NS(s=s, u=u, length=length, end=end, free=f, pitch=pitch, yaw=yaw, toe=toe,
              ankle=(x + shift*sin(az), depth, z + shift*cos(az)))


def height_at(w, leg, angle):
    d = size(w)
    x, y, z = sub(leg.ankle, leg.hip)
    delta = d.l1**2 + d.l2**2 + 2*d.l1*d.l2*cos(radians(angle)) - x*x - z*z
    if delta <= 0:
        raise ValueError(f'{w.code}: step exceeds leg reach')
    return y + sqrt(delta)


def slow_wide(w):
    """Continuous blend by scaled speed, stance width and step duration."""
    scale = sqrt(w.height/175)
    return ease((1.0 - 1.2*w.step/w.n/scale)/.26)*ease((w.width/w.leg - .154)/.096)*ease((w.n/scale - 76)/20)


def pelvic_frame(w, t):
    a = t*tau
    yaw = -w.yaw*(.96*cos(a + .52) + .31*cos(3*a + .91)) if w.double < 0 else -w.yaw*.99*cos(a + .17)
    if w.double >= 0:
        yaw -= 2.9*quick(w)*cos(a + .21)
    if w.double < 0:
        roll = (1.85*cos(a + .06) + .67*sin(3*a - .32))*w.roll/2.46
    else:
        roll = (2.46*sin(a + .43) + .55*sin(3*a - .64) + .04*sin(5*a - .61))*w.roll/3.
    tilt = w.tilt + (1.29*cos(2*a + .15) + .35*cos(4*a + .04) if w.double >= 0 else (3.7*cos(2*a + 1.48) + 1.26*cos(4*a - .39)))
    base = (w.offset + w.sway*(.76 if w.double < 0 else .68)*(sin(a - .20) + .019*sin(3*a - .4)), 0, -.43*cos(2*a - .56))
    return base, rotation(tilt, yaw, roll), (yaw, roll, tilt)


def strike_height(w, s, k, shoe):
    at = 0 if s > 0 else .5 + w.time_bias
    leg = foot(w, at, s, shoe)
    base, R, _ = pelvic_frame(w, at)
    leg.hip = add(base, matvec(R, (s*w.hip/2, 0, 0)))
    return height_at(w, leg, k)


def plan(w, t, shoe=sole):
    t = t%1
    base, hips, angles = pelvic_frame(w, t)
    legs = [foot(w, t, s, shoe) for s, k in SIDES]
    for l in legs:
        l.hip = add(base, matvec(hips, (l.s*w.hip/2, 0, 0)))
        l.ic = min(10, w.bend + 1)
        q = min(1, l.u/l.length)
        k = arc([(0, l.ic), (.23, w.load), (.32, .96*w.load), (.56, w.bend + 2), (.705, w.bend), (.85, w.bend + 2), (1, w.bend + 8)], q)
        l.goal = height_at(w, l, k)
    lead = min(legs, key=lambda l:l.u)
    # Fit the approach to the next heel strike using the position at impact.
    y = lead.goal
    if lead.u > .815*lead.length:
        # Extend the endpoint along the last part of stance; do not treat
        # the moving swing foot as a fixed support.
        c = lead.length - lead.u
        contact = strike_height(w, -lead.s, lead.ic, shoe)
        y = mix(y, contact + 7*c, ease(1 - c/(.185*lead.length)))
    if lead.u < .042:
        contact = strike_height(w, lead.s, lead.ic, shoe)
        y = mix(min(y, contact - 7*lead.u), y, ease(lead.u/.042))
    # Prevent overextension of the trailing limb without allowing sliding.
    for l in legs:
        if l.u > l.length*.82 and l.free < .17:
            ramp = ease((l.u/l.length - .82)/.13)*(1 - ease(l.free/.17))
            cap = height_at(w, l, 4 + 9*ease((l.u/l.length - .87)/.21) + 13*ease((l.u - l.length)/w.double))
            y = mix(y, -softmax(-y, -cap, .4), ramp)
    # A blended approach to strike can still exceed the supporting leg's reach.
    # Bound the shared pelvis before setting swing clearance, not the link length.
    y = min([y] + [height_at(w, l, 4.) for l in legs if not l.free])
    for l in legs:
        if l.free:
            f = l.free
            # Clear both heel and toe. Endpoints meet the stance at zero vertical speed.
            small, short = recovery(w)
            k = w.flex + small*6.65 + short*6.55 - 3.2*quick(w)
            phase = f + (.021 + .027*quick(w))*max(small, quick(w))*ease(f/.18)*ease((1 - f)/.55)
            earlier = max(short, small)
            reserve = arc([(0, 31), (.095, k*(.81 + .088*earlier)), (.26 - .044*earlier, k), (.40, k*(.90 - .063*earlier)), (.62, k*.55), (.86, 10), (.96, 5), (1, l.ic)], phase)
            want = y - height_at(w, l, reserve)
            floor = (1.55 + (w.lift - 1.55)*ease((f - .24)/.22)*ease((.77 - f)/.23))*arc([(0, 0), (.2, 1.28), (.48, 1), (.63, 1.03), (.82, .56), (1, 0)], f)
            lift = softmax(floor, want, .45*ease(f*10)*ease((1 - f)*10) + .00001)
            l.ankle = add(l.ankle, (0, lift, 0))
        l.hip = add(l.hip, (0, y, 0))
    return add(base, (0, y, 0)), hips, legs, angles


def inverse(w, l):
    d = size(w)
    # Swing plane direction is separate from foot progression.
    turn = l.yaw*.62 - l.s*1.7*sin(l.u*tau - .46)
    x, y, z = matvec(rotation(y=-turn), sub(l.ankle, l.hip))
    h = hypot(x, y)
    D = hypot(h, z)
    if D > w.leg + 1e-6:
        raise ValueError(f'{w.code}: leg overextended by {D - w.leg:.3f} cm')
    axis = mul(rotation(y=turn), rotation(z=degrees(atan2(x, -y))))

    def ang(j, k):
        return degrees(acos(min(1, (j*j + D*D - k*k)/(2*j*D))))
    line = -degrees(atan2(z, h))
    return mul(axis, rotation(line - ang(d.l1, d.l2))), mul(axis, rotation(line + ang(d.l2, d.l1)))


def upper_body(w, t, hips, angles):
    a = t*tau
    yaw, roll, tilt = angles
    chest = w.twist*cos(a - tau*w.lag)
    lean = w.lean + (.65*cos(2*a - .92) if w.double >= 0 else -3.25*cos(2*a + .88))
    side = -w.side*sin(a - .22)
    world = {'hips':hips}
    for n, b in zip(SPINE, SHARE):
        arc0 = sin(pi*b)
        world[n] = rotation(mix(tilt, lean, b) - w.curve*arc0,
                          mix(yaw, chest, b) + .85*arc0*sin(a - .3),
                          mix(roll, side, b) + .6*arc0*sin(a - .5))
    world['neck'] = rotation(.6*lean + .55*w.gaze + .84*w.curve, .6*chest, .4*side)
    world['head'] = rotation(w.gaze + .68*sin(2*a - .56), .21*chest + look(w, a), .3*side)
    for s, k in SIDES:
        b = tau*timing(w, t, s)[0]
        amp = w.arm + s*w.arm_bias
        arm = 4 + .08*w.elbow + amp*cos(b - .22) + .066*amp*sin(2*b - .65)
        elbow = w.elbow - min(.43*w.elbow, .59*amp)*cos(b - .55) - 1.1*sin(2*b - .6)
        if w.double < 0:
            arm = 19 + amp*cos(b + .14) + 2.4*sin(2*b - .25)
            elbow = w.elbow - 14*cos(b - .16) - 4*sin(2*b)
        sweep = cos(b - .11)
        elevate = .85 + .07*amp*sin(b + .48)
        world['clavicle' + k] = rotation(lean, chest + .145*w.arm*cos(a - .16), side + s*elevate)
        world['scapula' + k] = rotation(lean + 2*sin(b), chest + .265*w.arm*cos(a - .30), side + s*(elevate - .13*amp*sweep))
        world['upper_arm' + k] = rotation(arm, chest*.63, s*(w.spread - 1.4*cos(2*b)))
        world['forearm' + k] = rotation(arm - elbow, chest*.52 - s*(11 if w.double < 0 else 3), s*(w.spread*.5 + 1.6*cos(b)))
        world['hand' + k] = rotation(arm - elbow + 3 + 3*sin(b - .7), chest*.5, s*3)
        pose_arm(w, world, s, k, b, world["chest"], amp)
    # 29-joint path also used by programs which do not run linked.expand.
    from .steady import transfer
    names = ['hips', *SPINE, 'neck', 'head']
    chain = tree(w)
    offsets = [chain[n][1] for n in names[1:]] + [(0, chain['head'][2][1]*.5, 0)]
    return transfer(w, t, world, names, offsets, [0, .53, .82, .96, 1, .97, .84, .47, .14, .05, 0])


def pose(w, t):
    if w.double < 0:
        from .running import runplan
        root, hips, legs, angles = runplan(w, t%1)
    else:
        root, hips, legs, angles = plan(w, t)
    world = upper_body(w, t, hips, angles)
    for l, (s, k) in zip(legs, SIDES):
        world['thigh' + k], world['shin' + k] = inverse(w, l)
        world['foot' + k] = rotation(l.pitch, l.yaw)
        world['toe' + k] = rotation(l.toe, l.yaw)
    return root, world


def relative(w, world):
    return {n:euler(mul(transpose(world[p]), world[n])) if p else euler(world[n])
            for n, (p, _, _) in tree(w).items()}


def forward(w, root, local):
    """Read positions back from rotations in BVH order."""
    R, P = {}, {}
    for n, (p, off, tip) in tree(w).items():
        parent = R.get(p, rotation())
        R[n] = mul(parent, rotation(*reversed(local[n])))
        P[n] = add(P.get(p, root), matvec(parent, off))
        if tip:
            P[n + '_end'] = add(P[n], matvec(R[n], tip))
    for s, k in SIDES:
        d = size(w)
        P['heel' + k] = add(P['foot' + k], matvec(R['foot' + k], (0, -d.a, -d.heel)))
        P['asis' + k] = add(root, matvec(R['hips'], (s*w.asis/2, 8*w.height/168, 7*w.height/168)))
    return R, P

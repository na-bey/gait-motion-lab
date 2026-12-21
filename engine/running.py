"""Running stance, flight and swing with contact-constrained two-link legs, cm."""
from dataclasses import replace
from math import cos, pi, radians, sin
from types import SimpleNamespace as NS

from .geometry import euler, matvec, mix
from .motion import (
    SIDES, add, arc, ease, height_at, inverse, pelvic_frame, softmax, sole, timing,
)


def runner(w, i=2):
    """Pick one of three illustrative cadences and set contact and swing."""
    if i not in (1, 2, 3):
        raise ValueError("Run setting must be 1, 2 or 3")
    j = i - 1
    speedbias = min(1, max(-1, (w.step/w.leg - .74)*4))
    n = [48, 43, 40][j] + round((w.n - 64)*.14 + (w.height - 168)*.058)
    n = 2*round(n/2)
    end = [.40, .354, .307][j] - .011*speedbias
    span = w.leg*([.796, .857, .888][j] + .02*speedbias)
    r = replace(w, n=n, double=end - .5, step=span/(2*end), time_bias=0, length_bias=0,
        toeout=.72*w.toeout, foot_bias=.6*w.foot_bias, width=max(w.height*.04, w.width*.75),
        arm=[23, 31, 39][j] + .31*(w.arm - 16), elbow=[68, 79, 85][j] + .18*(w.elbow - 20),
        lean=[6, 10, 14][j] + (w.lean - 4)*.46, tilt=5 + .49*w.tilt, spread=8 + .21*w.spread,
        curve=w.curve*.7, gaze=w.gaze*.48 + 1, landing=max(1, w.landing*.68 - 3.6*j),
        flex=[85, 102, 117][j] + .38*(w.flex - 60), sway=.62*w.sway, roll=w.roll*.82,
        twist=w.twist*.65 + 2.2 + 1.4*j, yaw=w.yaw*.7 + 1.6 + 1.2*j, push=47 + 3*j)
    return r


def running_foot(w, t, s):
    u, length, end = timing(w, t, s)
    f = max(0, (u - end)/(1 - end))
    landing = w.landing + 8.55 - 5.2*ease((w.flex - 80)/27)
    # At sprint speed the heel rises sooner, and the recovery foot
    # starts accelerating earlier. Limit the extrapolation to this speed band.
    sprint = ease((w.step*1.2/w.n - 4.6)/.92)
    youth = ease((14 - w.age)/2)*(1 - ease((w.step*1.2/w.n - 3.12)/1.33)) if 0 < w.age <= 13 else 0.
    landing += 5.35*youth
    race = sprint if 0 < w.age <= 13 else 0.
    long = ease((end - .268)/.021)
    landing -= race*max(0., landing + 7.)*.82
    pitch = arc([(0, -landing), (.165*end, 0), ((.50 - .135*sprint)*end, 0), ((.63 - .135*sprint)*end, 4. + 4*sprint), ((.81 - .045*sprint)*end, 26. + 3*sprint), (.915*end, 44.),
              (end, w.push + 7 + .65*youth + (6 + 6*long)*race), (end + .139*(1 - end), w.push + 24), (end + .30*(1 - end), w.push + 13),
              (end + .50*(1 - end), 30), (end + .72*(1 - end), 4), (end + .92*(1 - end), -landing - 3), (1, -landing)], u)
    # Delay the toe rocker through midstance. This lowers the ankle while
    # the centre of mass descends, without moving the stance foot.
    pitch -= race*(.5 + 1.9*long)*ease((u/end - .32)/.39)*ease((1. - u/end)/.24)
    shift, depth, toe = sole(w, pitch, f)
    yaw = s*w.toeout + w.foot_bias
    az = radians(yaw)
    z = 2*w.step*((.327 + race*(.012 + .010*long) + .042*ease((1.2*w.step/w.n - 3.25)/.53) + .010*sprint)*end - u + arc([(0, 0), (.12, .014 + .039*sprint), (.28, .115 - .010*sprint), (.48, .457), (.70, .793), (.88, .955), (1, 1)], f))
    # Let the heel recover forward under the thigh before maximal knee flexion.
    z += w.step*(.063 + .0013*(w.flex - 85))*ease(f/.284)*ease((.62 - f)/.30)
    x = s*(w.width*.5 + w.sweep*sin(pi*f)**2)
    return NS(s=s, u=u, length=length, end=end, free=f, pitch=pitch, yaw=yaw, toe=toe,
              ankle=(x + shift*sin(az), depth, z + shift*cos(az)))


def runplan(w, t):
    base, hips, angles = pelvic_frame(w, t)
    legs = [running_foot(w, t, s) for s, k in SIDES]
    T = w.n/60
    tc = T*(.5 + w.double)
    air = -w.double*T
    dt = (t%.5)*T
    g = 980.665
    strike = running_foot(w, 0, 1)
    base0, h0, _ = pelvic_frame(w, 0)
    strike.hip = add(base0, matvec(h0, (w.hip/2, 0, 0)))
    y = height_at(w, strike, 18.2)
    if dt <= tc:
        y += .67*g*(-air*dt/2 - dt*dt/2 + T/4*(dt - tc/pi*sin(pi*dt/tc)))
    else:
        y += .67*g*.5*(dt - tc)*(T*.5 - dt)
    for l in legs:
        l.hip = add(base, matvec(hips, (l.s*w.hip/2, 0, 0)))
        if l.free:
            f = l.free
            # Peak flexion is delayed into midswing. Taper the
            # approach to terminal swing before the next impact.
            reserve = arc([(0, 15), (.12, 30), (.33, .64*w.flex), (.50, .88*w.flex), (.66, .78*w.flex), (.83, 40), (.927, 14), (1, 19)], f)
            if 0 < w.age <= 13:
                reserve += max(0., 155 - w.flex)*.93*ease((w.step*1.2/w.n - 4.55)/1.04)*ease(f/.48)*ease((.90 - f)/.38)
            floor = w.leg*.050*ease(f/.10)*ease((1 - f)/.13)
            lift = softmax(floor, y - height_at(w, l, reserve), .78)
            l.ankle = add(l.ankle, (0, lift, 0))
        l.hip = add(l.hip, (0, y, 0))
        if l.free:
            # Aim for modest plantarflexion in swing without letting the toes penetrate.
            shin = inverse(w, l)[1]
            want = euler(shin)[2] + arc([(0, 6), (.33, 9), (.7, 1), (1, 0)], f)
            blend = ease(f/.19)*ease((1 - f)/.26)
            l.pitch = mix(l.pitch, want, blend)
            _, lower, l.toe = sole(w, l.pitch, f)
            l.ankle = (l.ankle[0], max(lower + floor, l.ankle[1]), l.ankle[2])
    return add(base, (0, y, 0)), hips, legs, angles

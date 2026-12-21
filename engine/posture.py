"""Small fictional habitual offsets, independent of sex, age, and step pattern.
All parameters are sagittal increments in degrees. Internal segment
rotations are accumulated by the serial spine in linked.axis.
"""
from dataclasses import replace
from math import cos, pi, sin, tau

# pelvis, lumbar, mid thoracic, T1, lower cervical, head, shoulder advance
STYLES = [
    ('頭が少し前へ',     0.,  -1.,  1.,  4.,  14.,  1.8, 1.2),
    ('足もとに目を向ける', .8, .4,  2.8, 5.5,  8., 14.5, 1.4),
    ('胸を丸めて腰をゆるめる', -3.2, 5.,  6., 11.,  3.,  4., 3.8),
    ('腰の反りを少し強める', 3.6, -6., -2.4, 2., 4.5, 1.,  .9),
    ('股関節から少し前傾', 4., 6., 6., 6.5, 0., 1., 1.),
    ('あごを軽く引く', 0., .1, -.8, -1.4, -6., 4.5, -.5),
    ('左肩を少し下げる', .3, .6, .3, 1.1, 2., .8, .4),
    ('右を気にかける', 0., .4, .6, 1.4, 2., 1., .8)]


def style(w):
    return STYLES[w.posture - 1][1:] if w.posture else (0.,)*7


def gain(w):
    return .74 if w.double < 0 else 1.


def make(w, i):
    if not 1 <= i <= len(STYLES):
        raise ValueError("Undefined posture")
    name, pelvis, *_ = STYLES[i - 1]
    return replace(w, code=f"{w.code}_pose{i}", posture=i, title=name,
                   tilt=w.tilt + gain(w)*pelvis)


def angles(w, t):
    """Locations sampled along the spinal guide, not diagnostic curvature angles."""
    if not w.posture:
        return [0.]*24, 0.
    a = t*tau
    pelvic, lumbar, thorax, upper, cervical, head, _ = style(w)
    g = gain(w)
    # Gently phase-lag the small oscillations between regions. Do not
    # rotate the skull by the entire lower-neck angle.
    slow = .46*sin(a - .6) + .16*cos(2*a + .56)
    scale = (1. - .7*int(w.double < 0))

    def blend(a, b, t):
        return a + (b - a)*(.5 - .5*cos(pi*t))
    out = []
    for i in range(1, 6):
        u = i/5
        out.append(g*(blend(pelvic, lumbar, u) - pelvic*(1 - i/17) + .48*sin(2*a - .52*u)*u))
    for i in range(1, 13):
        u = i/12
        value = blend(lumbar, thorax, u*2) if i <= 6 else blend(thorax, upper, 2*u - 1)
        out.append(g*(value - pelvic*(1 - (5 + i)/17) + .48*sin(2*a - .52 - u) + slow*u))
    for i in range(1, 8):
        u = i/7
        # Forward translation is produced by lower cervical flexion and
        # compensatory upper cervical extension, retaining vertebral lengths.
        out.append(g*(blend(upper, head, u) + cervical*sin(u*pi)**.88 + slow*(1 - u) + .5*sin(2*a - 1.52 - u)*(1 - u)))
    return out, g*(head + .54*scale*sin(a - .9) + .27*sin(2*a - 1.7))


def offaxis(w, t, i):
    # Absolute roll and yaw offsets on the same 24-link spine and skull.
    # The skull partially levels after thoracic side-bending.
    if w.posture not in (7, 8):
        return 0., 0.
    phase = t*tau
    u = min(1., (i + 1)/17)
    c = min(1., max(0., (i - 16)/7))
    g = gain(w)
    if w.posture == 7:
        roll = -(4.6 + .66*sin(phase - .6))*u*(1. - .87*c)
        return g*roll, -g*1.5*u*(1. - c)
    turn = -(18.5 - 4.2*cos(phase - .8))*(.19*u + .81*c*c*(3 - 2*c))
    return g*1.3*c, g*turn

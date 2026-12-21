"""Rhythmic arm tasks. All coefficients are fictional examples, in degrees."""
from dataclasses import replace
from math import atan2, cos, degrees, hypot, sin

from .geometry import matvec, mul, rotation, transpose


TASKS = ['自然な腕振り', '振りを小さく', '右手で挨拶', '左手首を見る']


def task(w, j):
    """Optional arm variation for an existing walking or running preset."""
    if not 0 <= j < len(TASKS):
        raise ValueError("Undefined arm task")
    if j == 0:
        return w
    w = replace(w, code=f"{w.code}_arm{j}", title=f"{w.title} / {TASKS[j]}")
    if j == 1:
        return replace(w, gesture=j, arm=w.arm*.24, arm_bias=w.arm_bias*.22, twist=1.18*w.twist, lag=w.lag + .025, elbow=.83*w.elbow)
    if j == 2:
        return replace(w, gesture=j, twist=.89*w.twist, arm=1.04*w.arm, side=w.side + .44)
    return replace(w, gesture=j, gaze=w.gaze + 17, lean=w.lean + 1.65, twist=.81*w.twist, lag=w.lag - .02)


def active(w, s):
    return (w.gesture == 2 and s == -1) or (w.gesture == 3 and s == 1)


def look(w, a):
    if w.gesture == 2:
        return -13 + 2.4*cos(a - .2)
    if w.gesture == 3:
        return 5 + 1.8*sin(a + .3)
    return 0


def pose_arm(w, world, s, k, b, chest, amp):
    # Upper arm and forearm are oriented in the thorax frame for deliberate
    # gestures. The opposite limb still swings. Add a small delay at the wrist.
    def in_thorax(*a):
        return mul(chest, rotation(*a))
    if active(w, s):
        if w.gesture == 2:
            world['upper_arm' + k] = in_thorax(-37 + 4*cos(b), -14, -39 + 3.4*sin(b - .18))
            fore = in_thorax(-158 + 6*sin(b + .12), -6 + 4*cos(b), 16 + 18*sin(b - .18))
            wrist = rotation(-5 + 4*cos(b), -4 + 4*sin(b - .28), 11*sin(b - .67))
        else:
            world['upper_arm' + k] = in_thorax(-41 + 3*cos(b), -8, 16 + 1.8*sin(b - .3))
            fore = in_thorax(-116 + 2*cos(b + .16), -52 + 3*sin(b - .3), -2 + 3*sin(b + .3))
            wrist = rotation(-4 + 2*cos(b - .53), 5 + 2*sin(b - .31), 4)
        # Align the humeral rotation so flexion occurs in one plane, then
        # turn the forearm around its longitudinal axis, not through the wrist.
        upper = world['upper_arm' + k]
        x, y, z = matvec(mul(transpose(upper), fore), (0, -1, 0))
        upper = mul(upper, rotation(y=degrees(atan2(x, z))))
        world['upper_arm' + k] = upper
        pronation = (-34 if w.gesture == 2 else 47) + 6*sin(b - .31)
        fore = mul(mul(upper, rotation(-degrees(atan2(hypot(x, z), -y)))), rotation(y=pronation))
        hand = mul(fore, wrist)
        world['forearm' + k] = fore
        world['hand' + k] = hand
    else:
        # Pronation/supination about the forearm's long axis preserves elbow and wrist.
        gain = min(1.25, amp/22.)
        fore = mul(world['forearm' + k], rotation(y=s*gain*(5 + 5.2*sin(b - .22))))
        world['forearm' + k] = fore
        world['hand' + k] = mul(fore, rotation(3 + gain*4.1*sin(b - .48), s*(3 + 2*cos(b - .57)), s*(2 + gain*2.5*sin(b - .34))))

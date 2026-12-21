"""A post-process on free feet only. Leave hips, knee and ankle centres unchanged."""
from math import degrees

from .mechanics import smooth
from .motion import SIDES, add, ease, euler, matvec, mul, rotation, sub, timing, transpose


def protect(w, rows):
    n = w.n
    names = ('foot.', 'heel.', 'sole.', 'toe.', 'mid.', 'calc.', 'fore.', 'nav.', 'met', 'MTP', 'PIP', 'DIP', 'IP', 'tip')
    # Gentle swing guard in cm, not a normative threshold. Avoid changing the leg
    # length or moving a foot in contact to gain swing height.
    ops = {}
    for s, k in SIDES:
        angles = []
        capacity = []
        reverse = []
        blend = []
        for i, (R, P, L) in enumerate(rows):
            u, _, end = timing(w, i/n, s)
            f = (u - end)/(1. - end)
            active = ease((f - .095)/.20)*ease((.92 - f)/.135)
            toe = P['toe' + k + '_end']
            heel = P['heel' + k]
            pivot = P['foot' + k]
            axis = R['sole' + k]
            def slope(x):
                return matvec(transpose(axis), sub(x, pivot))[2]
            # Heel can be the lowest part late in swing. Reserve clearance
            # simultaneously for both ends of the sole.
            a = max(0., .93 - toe[1])/max(10., slope(toe))
            b = max(0., .72 - heel[1])/max(3.8, -slope(heel))
            angles.append(active*degrees(a - b))
            reverse.append(min(4., degrees(.70*max(0., toe[1])/max(12., slope(toe))), degrees(.70*max(0., P['toe' + k][1])/max(9., slope(P['toe' + k])))))
            capacity.append(min(4.8, degrees(.75*max(0., heel[1])/max(4., -slope(heel)))))
            blend.append(active)
        if not any(angles):
            continue
        a = smooth(angles, .77)
        ops[k] = [max(-r, min(c, t*(.5*x + .5*y))) for x, y, c, r, t in zip(angles, a, capacity, reverse, blend)]

    def adjust(i, row):
        R, P, L = row
        for k, turn in ops.items():
            delta = turn[i]
            if not delta:
                continue
            pivot = P['foot' + k]
            axis = R['sole' + k]
            M = mul(mul(axis, rotation(-delta, 0, 0)), transpose(axis))
            for name in P:
                if name.startswith(names) and k in name:
                    P[name] = add(pivot, matvec(M, sub(P[name], pivot)))
                    if name in R:
                        R[name] = mul(M, R[name])
            L['foot' + k] = euler(mul(transpose(R['shin' + k]), R['foot' + k]))
        return R, P, L
    return [adjust(i, r) for i, r in enumerate(rows)], adjust

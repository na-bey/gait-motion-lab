"""Bilateral schematic paths, length, rates and independent artistic activity cues."""
from math import cos, dist, exp, sin, tau

from .mechanics import lerp
from .motion import SIDES, add, matvec, timing

LABELS = {'SCM':'胸鎖乳突筋', 'SSC':'頭半棘筋', 'PD':'三角筋後部', 'TRI':'上腕三頭筋', 'BB':'上腕二頭筋',
        'ES':'脊柱起立筋', 'MF':'多裂筋', 'EO':'外腹斜筋', 'TrA':'腹横筋', 'GM':'中殿筋',
        'VL':'外側広筋', 'BF':'大腿二頭筋', 'TA':'前脛骨筋', 'SOL':'ヒラメ筋', 'GAS':'腓腹筋',
        'UT':'僧帽筋上部', 'LT':'僧帽筋下部', 'SA':'前鋸筋', 'RH':'大菱形筋', 'LS':'肩甲挙筋',
        'GMAX':'大殿筋', 'IP':'腸腰筋'}


def paths(w, R, P, s, k):
    # Schematic centre lines, not anatomical insertions. Local displacements follow the segment.
    def q(n, x=0, y=0, z=0, frac=0):
        n = n.replace('*', k)
        if n == 'hips':
            target = 'ilium' + k
            return add(P[target], matvec(R[target], (s*(x*w.shoulders/34 - w.asis*.148), (y - 6)*w.height/168, (z + 5.9)*w.height/168)))
        origin = P[n]
        if frac:
            child = {'upper_arm':'forearm', 'forearm':'hand', 'thigh':'shin', 'shin':'foot'}
            origin = lerp(origin, P[child[n.split('.')[0]] + k], frac)
        return add(origin, matvec(R[n], (s*x*w.shoulders/34, y*w.height/168, z*w.height/168)))

    def blade(x, y, z):
        n = 'scapula' + k
        b = (w.height - 1.102*w.leg)/79
        return add(P[n], matvec(R[n], (s*x*w.shoulders/34, y*b, z*w.height/168)))
    return {
        'UT':[q('head', 2, 3, -6.3), q('neck', 4, 0, -4), blade(-2.4, .15, 1.15)],
        'LT':[q('lower_chest', .84, -2.1, -7.6), q('mid_chest', 3.76, 2.7, -9.4), blade(-9.25, -3.1, -7.6)],
        'SA':[q('mid_chest', 10, -5, 4.4), q('mid_chest', 14.2, -3.9, -.1), blade(-2.3, -14, -3.43), blade(-7, -15.3, -6.1)],
        'RH':[q('chest', .7, -1.2, -8), q('mid_chest', 4.6, 4.32, -8.84), blade(-8.1, -9.8, -6.8)],
        'LS':[q('head', 1.82, -2.3, -3.2), q('neck', 3.36, 1.17, -4.8), blade(-9, .16, -7)],
        'GMAX':[q('hips', 5, 8, -7.8), q('hips', 11, 1, -10), q('thigh*', 4.13, 0, -3, .27)],
        'IP':[q('L2', 2.7, 0, -2), q('L5', 4, 0, 1), q('hips', 7, 1, 5), q('thigh*', -.47, 0, 1.62, .14)],
        'SCM':[q('chest', 2, 3, 7), q('neck', 4, 1, 3), q('head', 6, 2, -.4)],
        'SSC':[q('mid_chest', 3, 3, -7), q('vC5', 2, 0, -1.26), q('head', 3, 3, -6)],
        'PD':[q('chest', 8, 2, -6), q('upper_arm*', 3, 0, -4), q('upper_arm*', 2, 0, -2, .44)],
        'TRI':[q('upper_arm*', -1, 0, -3, .13), q('upper_arm*', 0, 0, -4, .65), q('forearm*', 0, 0, -3, .03)],
        'BB':[q('upper_arm*', -1, 0, 3), q('upper_arm*', 0, 0, 4, .6), q('forearm*', 0, 0, 2, .16)],
        'ES':[q('hips', 4, 7, -8), q('L2', 4, 1, -7), q('mid_chest', 5, 3, -8)],
        'MF':[q('hips', 3, 8, -6), q('vL4', 3, 0, -1.6), q('vL1', 1, 1, -1.7)],
        'EO':[q('mid_chest', 13, 0, 3), q('L1', 10, -1, 7), q('hips', 5, 9, 9)],
        'TrA':[q('L2', 7, 0, -5), q('L2', 11, 0, 2), q('L3', 1, 3, 8)],
        'GM':[q('hips', 12, 12, -3), q('hips', 15, 6, 0), q('thigh*', 5, -2, 1)],
        'VL':[q('thigh*', 5, 0, 1, .1), q('thigh*', 4, 0, 5, .64), q('patella*', .72, 1.56, 0), q('patella*', 0, -1.86, 0), q('shin*', 0, -4.65, 3.3)],
        'BF':[q('hips', 6, -4, -6), q('thigh*', 3, 0, -6, .68), q('shin*', 4, 0, -2, .08)],
        'TA':[q('shin*', 3, 0, 2, .09), q('shin*', 2, 0, 4, .54), q('foot*', 0, 0, 3), q('fore*', -2, .92, 2.1)],
        'SOL':[q('shin*', 2, 0, -4, .2), q('shin*', 1, 0, -5, .54), q('calc*', 0, -2.46, -3.51)],
        'GAS':[q('thigh*', -2, 0, -3, .92), q('shin*', -1, 0, -6, .32), q('calc*', 0, -2.46, -3.51)]
    }


def activity(w, t, s, loading, delta):
    u, step, end = timing(w, t, s)
    v, _, other = timing(w, t, -s)
    a = t*tau

    def wave(x, mu, r):
        return exp(-(((x - mu + .5)%1 - .5)/r)**2)

    def pulse(mu, r):
        return wave(u, mu, r)

    def free(x, e):
        return sin(3.14159265*(x - e)/(1 - e))**2 if x > e else 0
    swing = free(u, end)
    contra = free(v, other)
    # Neck and elbow timing is illustrative. No universal contact peak presumed.
    arm = (w.arm + w.arm_bias*s)/20
    heel = wave(u, 0, .087) + wave(v, 0, .087)
    extend = max(0, delta['SCM'])
    flex = max(0, -delta['SCM'])
    cues = {
      'SCM':.09 + .24*flex + .064*(1 + cos(a - s*w.lag*tau - .47*w.gaze)),
      'SSC':.13 + .22*extend + .012*abs(w.gaze) + .08*(1 + sin(2*a + s*.38 + w.lag*tau)),
      'PD':.08 + arm*(.53*pulse(step + .055, .12) + .29*pulse(.04, .09) + .21*pulse(.77, .16)),
      'TRI':.07 + .32*arm*pulse(step + .14, .13) + .18*max(0, -delta['TRI']),
      'BB':.06 + .22*arm*pulse(.32, .17) + .22*max(0, -delta['BB']),
      'ES':.12 + .47*heel + .008*abs(w.lean),
      'MF':.14 + .43*heel + .03*abs(w.side),
      'EO':.15 + .44*contra + .12*wave(v, 0, .1),
      'TrA':.21 + .35*swing + .055*heel,
      'GM':.06 + loading*(.18 + .48*pulse(.13, .15) + .25*pulse(step - .08, .1)),
      'VL':.04 + .27*pulse(.965, .07) + .55*pulse(.065, .075)*(.4 + .6*loading),
      'BF':.06 + .67*pulse(.92, .079) + .29*pulse(.025, .075),
      'TA':.06 + .55*pulse(.012, .071) + .33*pulse(end + .083, .08) + .27*pulse(.89, .1),
      'SOL':.03 + .73*loading*pulse(step - .052, .146),
      'GAS':.035 + .74*loading*pulse(step - .017, .102)}
    if w.double < 0:
        cues.update(SCM=cues['SCM'] + .085*heel, SSC=cues['SSC'] + .12*heel,
            PD=.09 + arm*(.36*pulse(.47, .134) + .23*pulse(.92, .122)),
            TRI=.08 + .5*pulse(.55, .17) + .11*max(0, -delta['TRI']),
            BB=.08 + .41*pulse(.24, .15) + .13*pulse(.64, .13),
            ES=.16 + .52*heel + .08*abs(cos(a)), EO=.18 + .4*pulse(.58, .15) + .19*heel,
            GM=.08 + .70*pulse(.098, .146), VL=.055 + .74*pulse(.05, .111),
            BF=.06 + .77*pulse(.919, .097) + .31*pulse(.055, .103),
            TA=.08 + .47*pulse(.94, .111) + .4*pulse(.67, .148),
            SOL=.055 + .81*pulse(.56*end, .14), GAS=.045 + .82*pulse(.61*end, .115))
    gain = 1.14 if w.double < 0 else .93
    cues.update(UT=.09 + .25*arm*pulse(.42, .165) + .045*heel + .06*max(0, -delta['UT']),
        LT=.12 + .25*gain*pulse(.11, .19) + .08*max(0, -delta['LT']),
        SA=.095 + .31*arm*pulse(.417, .21) + .074*max(0, -delta['SA']),
        RH=.1 + .3*arm*pulse(.89, .2) + .073*max(0, -delta['RH']),
        LS=.137 + .055*heel + .17*pulse(.59, .18) + .09*max(0, -delta['LS']),
        GMAX=.06 + .55*gain*pulse(.047, .12) + .19*pulse(.945, .091),
        IP=.063 + .49*gain*pulse(end + .045, .132) + .13*pulse(end + .176, .084))
    from .arms import active
    if active(w, s):
        for key, rest in [('PD', .15), ('TRI', .19), ('BB', .3), ('UT', .32), ('SA', .27), ('LT', .2), ('RH', .1)]:
            cues[key] = rest + .21*cues[key] + .065*max(0, -delta[key])
    return cues


def muscles(w, frames, dyn):
    allpaths = [{k[1] + '_' + n:pts for s, k in SIDES for n, pts in paths(w, R, P, s, k).items()} for R, P in frames]
    lens = [{n:sum(dist(a, b) for a, b in zip(p, p[1:])) for n, p in d.items()} for d in allpaths]
    ave = {n:sum(row[n] for row in lens)/w.n for n in lens[0]}
    for i, d in enumerate(lens):
        row = {'frame0':i}
        for s, k in SIDES:
            side = k[1] + '_'
            delta = {n:30*(lens[(i + 1)%w.n][side + n] - lens[i - 1][side + n])/ave[side + n] for n in LABELS}
            act = activity(w, i/w.n, s, dyn[i][side + 'share'], delta)
            for n in LABELS:
                tag = side + n
                level = max(0, min(1, act[n]))
                length = d[tag]
                row[tag + '_cue'] = level
                row[tag + '_cm'] = length
                row[tag + '_rate'] = delta[n]
        yield row, allpaths[i]

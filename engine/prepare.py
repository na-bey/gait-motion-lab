"""One detailed stride from initial support through full-body projection."""
from dataclasses import replace
from math import dist

from .clearance import protect
from .fit import balance, finish, refine
from .linked import expand
from .mechanics import dynamics, smooth
from .motion import SIDES, ease, forward, pose, relative, slow_wide


def frame(w, phase):
    root, world = pose(w, phase)
    local = relative(w, world)
    rotations, points = forward(w, root, local)
    return rotations, points, local


def prepare(w):
    """Return effective parameters and (world frames, points, local angles)."""
    walking = w.double >= 0
    if walking:
        w = replace(w, toeout=w.toeout-min(max(w.toeout, 0), 5.)*slow_wide(w),
                    landing=w.landing*(1-.37*ease((.66-w.step/w.leg)/.098)))
    n = w.n
    initial = [frame(w, i/n) for i in range(n)]
    base = refine(w, initial)
    # Feed smoothed per-foot loads into the pelvic ring and plantar arch.
    predicted = list(dynamics(w, [row[:2] for row in base]))
    shadow = {
        s: smooth([d[k[1]+'_Fy']/(-d['gravity_N']) for d in predicted], .81)
        for s, k in SIDES
    }
    loads = [{s: shadow[s][i] for s, _ in SIDES} for i in range(n)]
    detailed = [expand(w, i/n, row, loads[i]) for i, row in enumerate(base)]
    frames, repeat = balance(w, detailed, loads)
    frames, apply = finish(w, frames, loads)
    # Replay the transformations at 100% phase. This endpoint is not exported.
    closure = apply(0, repeat(expand(w, 1., base[0], loads[0])), 1.)
    if walking:
        frames, guard = protect(w, frames)
        closure = guard(0, closure)
    assert max(dist(p, initial[0][1][j]) for j, p in frame(w, 1.)[1].items()) < 1e-8
    assert max(dist(p, frames[0][1][j]) for j, p in closure[1].items()
               if j != 'residual') < 1e-7
    assert max(row[1]['residual'] for row in frames) < 1e-5
    return w, frames

"""Project the detailed pose onto a fixed-offset 29-joint animation skeleton.

BVH positions are centimetres, X left, Y up, Z forward, with no accumulated
travel. The three contact anchors are shared with the detailed solution.
The leg and spine rotations are recomputed for the simpler hierarchy.
"""
from math import dist
from types import SimpleNamespace

from .geometry import SPINE, hierarchy, matvec
from .motion import SIDES, add, forward, height_at, inverse, relative, timing, tree
from .records import FPS
from .steady import distribute, solve, target


def head_targets(w, rows):
    """Bound lateral gain once per stride to avoid discontinuous corrections."""
    root = [p["hips"][0] for _, p, _ in rows]
    mid = sum(root)/len(root)
    wanted = [target(w, i/w.n) for i in range(w.n)]
    limit = .95 * (max(root)-min(root))
    for j in range(20, -1, -1):
        gain = j/20
        shift = [gain*a-(1-gain)*.21*(x-mid) for x, a in zip(root, wanted)]
        result = [x+dx for x, dx in zip(root, shift)]
        if max(result)-min(result) <= limit + 1e-9:
            return shift
    raise ValueError("Cannot bound lateral displacement")


def project(w, rows):
    """Yield root translations and local rotations in BVH channel order."""
    tr = tree(w)
    names = ["hips", *SPINE, "neck", "head"]
    offsets = [tr[n][1] for n in names[1:]] + [(0, tr["head"][2][1]*.5, 0)]
    weights = [0, .53, .82, .96, 1, .97, .84, .47, .14, .05, 0]
    shifts = head_targets(w, rows)
    for i, (world, points, _) in enumerate(rows):
        root = points["hips"]
        rotations = world.copy()
        chain = [world[k] for k in names]
        tilt = solve(chain, offsets, weights, shifts[i])
        rotations.update(zip(names, distribute(chain, weights, tilt)))
        # The detailed talus and ilia shift independently. Resolve both
        # simplified legs together over their original rigid sole anchors.
        legs = {}
        dy = 0.
        for s, k in SIDES:
            hip = add(root, matvec(world["hips"], tr["thigh"+k][1]))
            leg = SimpleNamespace(hip=hip, ankle=points["sole"+k], s=s,
                                  yaw=w.toeout*s+w.foot_bias,
                                  u=timing(w, i/w.n, s)[0])
            dy = min(dy, height_at(w, leg, 3.))
            legs[k] = leg
        root = add(root, (0, dy, 0))
        for k, leg in legs.items():
            leg.hip = add(leg.hip, (0, dy, 0))
            rotations["thigh"+k], rotations["shin"+k] = inverse(w, leg)
            rotations["foot"+k] = world["sole"+k]
        local = relative(w, rotations)
        _, rebuilt = forward(w, root, local)
        for _, k in SIDES:
            for name in ("heel"+k, "toe"+k, "toe"+k+"_end"):
                if dist(rebuilt[name], points[name]) > 1e-6:
                    raise ValueError(f"{w.code} frame {i} changed anchor {name}")
        yield root, local


def write_bvh(path, w, rows):
    header, order = hierarchy(tree(w))
    if len(order) != 29 or len(rows) != w.n:
        raise ValueError("Unexpected skeleton or timeline")
    with path.open("x", encoding="ascii", newline="\n") as f:
        for line in header:
            print(line, file=f)
        print("MOTION", file=f)
        print("Frames:", w.n, file=f)
        print("Frame Time:", 1/FPS, file=f)
        for root, local in project(w, rows):
            values = [*root, *(v for k in order for v in local[k])]
            print(" ".join(f"{v:.10f}" for v in values), file=f)

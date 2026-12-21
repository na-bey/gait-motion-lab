"""Detailed frame data. Distances in p and paths are mm, dynamics are SI."""
import csv
from math import dist

from .geometry import euler
from .linked import channels, observations
from .mechanics import dynamics
from .motion import SIDES, add, size, timing
from .muscles import muscles
from .support import audit

FPS = 60


def mm(v):
    return [round(10*x, 6) for x in v]


def angles(world):
    """Local Z-Y-X Euler decomposition, in degrees.

    The x,y,z suffix names the component, not the multiplication order.
    L_mtp is the negative local X component of the hallux proximal
    phalanx relative to metatarsal 1. Positive is extension. No offset
    is subtracted to emulate a static clinical neutral measurement.
    """
    row = {}
    for (_, parent, child), xyz in zip(channels(), observations(world)):
        prefix = f"{parent}_to_{child}_"
        for axis, value in zip("xyz", xyz):
            row[prefix+axis] = round(value, 7)
    for _, k in SIDES:
        def x(parent, child):
            return row[f"{parent}{k}_to_{child}{k}_x"]
        side = k[1]+"_"
        row[side+"hip"] = -x("ilium", "thigh")
        row[side+"knee"] = x("thigh", "shin")
        row[side+"ankle"] = -x("shin", "foot")
        row[side+"mtp"] = -x("met1", "MTP1")
    for axis, value in zip("xyz", reversed(euler(world["hips"]))):
        row["hips_"+axis] = round(value, 7)
    return row


def check_support(w, frames, dyn):
    """Independently check the three sole anchors and periodic equilibrium."""
    audit(w, frames, dyn)
    if abs(sum(r["vertical_BW"] for r in dyn)/w.n - 1) >= 1e-7:
        raise ValueError("unbalanced vertical impulse")
    advance = (0, 0, 2*w.step/w.n)
    states = []
    for i, ((_, points), row) in enumerate(zip(frames, dyn)):
        contacts = 0
        row["t_s"] = i/FPS
        for s, k in SIDES:
            u, _, end = timing(w, i/w.n, s)
            contact = u <= end + 1e-10
            prefix = k[1]+"_"
            row[prefix+"contact"] = int(contact)
            contacts += int(contact)
            anchors = ("heel"+k, "toe"+k, "toe"+k+"_end")
            height = min(points[p][1] for p in anchors)
            if contact:
                if abs(height) > 1e-6:
                    raise ValueError(f"{w.code} {i} {k} lost contact")
                prev = frames[i-1][1]
                for p in anchors:
                    if abs(points[p][1]) < 1e-6 and abs(prev[p][1]) < 1e-6:
                        if dist(add(points[p], advance), prev[p]) > 1e-6:
                            raise ValueError(f"{w.code} {i} {p} slides on floor")
            elif height <= 1e-8 or row[prefix+"Fy"] != 0:
                raise ValueError(f"{w.code} {i} {k} inconsistent swing")
            unloaded = row[prefix+"Fy"] == 0
            for axis in ("x", "z"):
                if (row[prefix+"cop_"+axis] is None) != unloaded:
                    raise ValueError("undefined CoP must be empty")
        states.append(contacts)
    expected = {1, 2} if w.double >= 0 else {0, 1}
    if set(states) != expected:
        raise ValueError(f"unexpected contact sequence {states}")


def clip_data(w, detailed):
    """Serialize the same full-body solution used by the BVH projection."""
    frames = [row[:2] for row in detailed]
    dyn = list(dynamics(w, frames))
    check_support(w, frames, dyn)
    rows = []
    for (world, points), d, (m, paths) in zip(frames, dyn, muscles(w, frames, dyn)):
        p = {n: mm(v) for n, v in points.items() if n != "residual"}
        lines = {n: [mm(v) for v in line] for n, line in paths.items()}
        measures = {k: round(v, 8) for k, v in m.items()}
        rows.append(dict(p=p, d=d, m=measures, a=angles(world), paths=lines))
    mode = "run" if w.double < 0 else "walk"
    return dict(id=f"{w.code}_{mode}", name=w.title, mode=mode,
                fps=FPS, age=w.age, height_cm=w.height, mass_kg=w.mass,
                leg_cm=w.leg, hip_cm=w.hip, asis_cm=w.asis,
                step_cm=w.step, width_cm=w.width, heel_cm=size(w).heel,
                speed_m_s=2*w.step*FPS/(100*w.n), frames=rows)


def write_csv(path, clip):
    """One row per frame, empty fields for an undefined CoP."""
    with path.open("x", encoding="utf-8", newline="") as f:
        rows = ({**r["d"], **r["a"], **r["m"]} for r in clip["frames"])
        first = next(rows)
        writer = csv.DictWriter(f, fieldnames=list(first))
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)

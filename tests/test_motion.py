"""生成済みファイルを独立に検査する。実測との一致や臨床的妥当性は検査対象外。

python3 -B -m unittest discover -s tests -v
GAIT_OUTPUT=/path/to/demo python3 -B -m unittest discover -s tests -v

許容差は書き出しの丸めと、コード変更で生じる破綻を見つけるためのもの。
生成器の関数は import しない。BVH も文字列から順運動学で復元する。
"""
import base64
import csv
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import unittest
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
G = 9.80665
SIDES = ("L", "R")
PROFILES = ("F01", "P10", "G02", "P05", "P06")
MODES = ("walk", "run")


def generate(path):
    return subprocess.run(
        [sys.executable, "-B", str(ROOT / "generate.py"), "--out", str(path)],
        cwd=path.parent, text=True, capture_output=True, timeout=240)


def read_bvh(test, path, clip):
    """Parse all joints and End Sites in hierarchy order, retaining offsets in cm."""
    lines = iter(s.strip() for s in path.read_text(encoding="ascii").splitlines())
    test.assertEqual(next(lines), "HIERARCHY")
    joints, stack = {}, []
    count = 0
    for line in lines:
        if line == "MOTION":
            break
        if line == "}":
            stack.pop()
            continue
        parent = stack[-1] if stack else None
        end = line == "End Site"
        if end:
            name = parent + "_end"
        else:
            kind, name = line.split()
            test.assertEqual(kind, "JOINT" if parent else "ROOT")
            count += 1
        test.assertNotIn(name, joints)
        test.assertEqual(next(lines), "{")
        offset = next(lines).split()
        test.assertEqual(offset[0], "OFFSET")
        xyz = tuple(map(float, offset[1:]))
        test.assertEqual(len(xyz), 3)
        test.assertTrue(all(map(math.isfinite, xyz)))
        if not end:
            channels = "3" if parent else "6 Xposition Yposition Zposition"
            test.assertEqual(next(lines), "CHANNELS " + channels + " Zrotation Yrotation Xrotation")
        joints[name] = parent, xyz, end
        stack.append(name)
    test.assertFalse(stack)
    test.assertEqual((count, len(joints)), (29, 34))
    test.assertIsNone(joints["hips"][0])
    n = len(clip["frames"])
    test.assertEqual(next(lines), f"Frames: {n}")
    key, dt = next(lines).split(":")
    test.assertEqual(key, "Frame Time")
    test.assertAlmostEqual(float(dt), 1 / clip["fps"], delta=1e-8)
    rows = [list(map(float, line.split())) for line in lines]
    test.assertEqual(len(rows), n)
    for row in rows:
        test.assertEqual(len(row), 3 + 3 * count)
        test.assertTrue(all(map(math.isfinite, row)))
    return joints, rows


def reconstruct(joints, row, heel_cm):
    """Apply local X, Y, Z rotations to a vector, then repeat up to the root."""
    pos = {None: row[:3]}
    chain = {None: []}
    angles = iter(map(math.radians, row[3:]))

    def place(parent, offset):
        x, y, z = offset
        for rz, ry, rx in chain[parent]:
            c, s = math.cos(rx), math.sin(rx)
            y, z = c*y - s*z, s*y + c*z
            c, s = math.cos(ry), math.sin(ry)
            x, z = c*x + s*z, -s*x + c*z
            c, s = math.cos(rz), math.sin(rz)
            x, y = c*x - s*y, s*x + c*y
        return [a + b for a, b in zip(pos[parent], (x, y, z))]

    for name, (parent, offset, end) in joints.items():
        pos[name] = place(parent, offset)
        if not end:
            chain[name] = [(next(angles), next(angles), next(angles))] + chain[parent]
    for side in SIDES:
        # BVH omits the heel. Use the same vertical offset as the ball.
        depth = joints["toe." + side][1][1]
        pos["heel." + side] = place("foot." + side, (0, depth, -heel_cm))
    return {k: [10 * a for a in xyz] for k, xyz in pos.items() if k is not None}


def anchors(side):
    return "heel." + side, "toe." + side, "toe." + side + "_end"


def inside_support(points, side, height_cm, x, z):
    """Is the foot CoP in the hull of its touching strips? Units are mm.

    Infer the transverse direction from the toe itself, without using the
    generator's yaw or contact interpolation. Allow 0.02 mm for file rounding.
    """
    heel, toe, tip = (points[key] for key in anchors(side))
    dx, dz = tip[0] - toe[0], tip[2] - toe[2]
    length = math.hypot(dx, dz)
    ux, uz = dx / length, dz / length
    scale = height_cm / 168
    nodes = []

    def node(point, lateral, back=0):
        width = lateral if side == "L" else -lateral
        nodes.append((point[0] + scale*(width*uz - back*ux),
                      point[2] - scale*(width*ux + back*uz)))

    for p, width in ((heel, 19), (toe, 34.5)):
        if abs(p[1]) < 0.01:
            node(p, width)
            node(p, -width)
    if abs(tip[1]) < 0.01:
        node(tip, -34.8)
        if abs(toe[1]) < 0.01:
            node(tip, -17.4, 2.6)
    if not nodes:
        return False
    # Separating axes of a convex polygon, plus coordinate/edge directions
    # for degenerate cases with only one or two active nodes.
    axes = [(1, 0), (0, 1)]
    for a, b in combinations(nodes, 2):
        dx, dz = b[0] - a[0], b[1] - a[1]
        axes.extend([(dx, dz), (-dz, dx)])
    for u, v in axes:
        projection = [(a - x)*u + (b - z)*v for a, b in nodes]
        tol = 0.02 * math.hypot(u, v)
        if min(projection) > tol or max(projection) < -tol:
            return False
    return True


class MotionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if os.environ.get("GAIT_OUTPUT"):
            cls.out = Path(os.environ["GAIT_OUTPUT"]).expanduser().resolve()
        else:
            tmp = tempfile.TemporaryDirectory()
            cls.addClassCleanup(tmp.cleanup)
            cls.out = Path(tmp.name) / "demo"
            run = generate(cls.out)
            if run.returncode:
                raise RuntimeError(run.stderr or run.stdout)
        payload = json.loads((cls.out / "data.json").read_text(encoding="utf-8"))
        cls.clips = payload["clips"]
        names = [c["id"] for c in cls.clips]
        if len(set(names)) != len(names) or not all(
                re.fullmatch(r"[A-Za-z0-9_]+_(walk|run)", n) for n in names):
            raise ValueError("Unexpected or duplicate clip ID")

    def test_preset_chest_direction(self):
        """These presets expect the chest to incline toward +Z (forward)."""
        by_id = {c["id"]: c for c in self.clips}
        for name in (f"{p}_{m}" for p in PROFILES for m in MODES):
            with self.subTest(clip=name):
                path = self.out / (name + ".bvh")
                clip = by_id[name]
                joints, rows = read_bvh(self, path, clip)
                # The neck offset represents the chest's +Y axis in this BVH.
                parent, (x, y, z), _ = joints["neck"]
                self.assertEqual((parent, x, z), ("chest", 0, 0))
                self.assertGreater(y, 0)
                for i, row in enumerate(rows):
                    p = reconstruct(joints, row, clip["heel_cm"])
                    dy = p["neck"][1] - p["chest"][1]
                    dz = p["neck"][2] - p["chest"][2]
                    pitch = math.degrees(math.atan2(dz, dy))
                    self.assertGreater(pitch, 0., (i, pitch))

    def test_package(self):
        names = {c["id"] for c in self.clips}
        self.assertTrue({f"{p}_{m}" for p in PROFILES for m in MODES}.issubset(names))
        by_id = {c["id"]: c for c in self.clips}
        for profile in PROFILES:
            walk, run = (by_id[f"{profile}_{m}"] for m in MODES)
            for prop in ("age", "height_cm", "mass_kg", "leg_cm", "hip_cm", "asis_cm"):
                self.assertEqual(walk[prop], run[prop], (profile, prop))
        page = (self.out / "index.html").read_bytes()
        start = b'<script type="application/json" id="clips">'
        begin = page.index(start) + len(start)
        end = page.index(b"</script>", begin)
        files = json.loads(page.split(b'<script type="application/json" id="exports">', 1)[1].split(b'</script>', 1)[0])
        self.assertSetEqual(set(files), {n+'.'+e for n in names for e in ('csv', 'bvh')})
        for filename, data in files.items():
            self.assertTrue(base64.b64decode(data, validate=True) == (self.out / filename).read_bytes(), filename)
        # Comparing the parsed objects permits proper escaping of e.g. '<'
        # in display names. Don't dump the whole dataset on failure.
        self.assertTrue(json.loads(page[begin:end])["clips"] == self.clips,
                        "The preview and data.json contain different clips")
        for clip in self.clips:
            with self.subTest(clip=clip["id"]):
                self.assertEqual(clip["mode"], clip["id"].rsplit("_", 1)[1])
                self.assertEqual(clip["fps"], 60)
                n = len(clip["frames"])
                self.assertGreater(n, 2)
                speed = 2 * clip["step_cm"] * clip["fps"] / (100 * n)
                self.assertAlmostEqual(clip["speed_m_s"], speed, delta=0.0001)
                for i, frame in enumerate(clip["frames"]):
                    self.assertEqual(frame["d"]["frame0"], i)
                    self.assertAlmostEqual(frame["d"]["t_s"], i / clip["fps"], delta=1e-6)
                    for xyz in frame["p"].values():
                        self.assertEqual(len(xyz), 3)
                        self.assertTrue(all(map(math.isfinite, xyz)))

    def test_csv_matches_json(self):
        for clip in self.clips:
            path = self.out / (clip["id"] + ".csv")
            with self.subTest(clip=clip["id"]), path.open(encoding="utf-8-sig", newline="") as stream:
                reader = csv.DictReader(stream)
                rows = list(reader)
                self.assertEqual(len(reader.fieldnames), len(set(reader.fieldnames)))
                self.assertEqual(len(rows), len(clip["frames"]))
                for frame, row in zip(clip["frames"], rows):
                    self.assertNotIn(None, row)
                    self.assertNotIn(None, row.values())
                    for key, value in {**frame["d"], **frame["a"], **frame["m"]}.items():
                        if value is None:
                            self.assertEqual(row[key], "", key)
                        else:
                            self.assertAlmostEqual(float(row[key]), value, delta=1e-6, msg=key)
                    for side in SIDES:
                        key = f"met1.{side}_to_MTP1.{side}_x"
                        self.assertAlmostEqual(-float(row[key]), frame["a"][side + "_mtp"], delta=1e-5)

    def test_contacts_and_bvh(self):
        for clip in self.clips:
            with self.subTest(clip=clip["id"]):
                path = self.out / (clip["id"] + ".bvh")
                joints, rows = read_bvh(self, path, clip)
                compact = [reconstruct(joints, r, clip["heel_cm"]) for r in rows]
                frames = clip["frames"]
                advance = 20 * clip["step_cm"] / len(frames)  # mm/frame
                states = {sum(f["d"][s + "_contact"] for s in SIDES) for f in frames}
                self.assertEqual(states, {1, 2} if clip["mode"] == "walk" else {0, 1})
                for side in SIDES:
                    touching = [f["d"][side + "_contact"] for f in frames]
                    self.assertEqual(set(touching), {0, 1})
                    # One continuous stance per foot on the circular timeline.
                    self.assertEqual(sum(v != touching[i-1] for i, v in enumerate(touching)), 2)
                    for i, f in enumerate(frames):
                        ids = anchors(side)
                        p = f["p"]
                        height = min(p[k][1] for k in ids)
                        if touching[i]:
                            self.assertAlmostEqual(height, 0, delta=1e-4)
                        else:
                            self.assertGreater(height, 0)
                        for k in ids:
                            # Compare only the three support anchors, not the
                            # detailed toes or spine omitted from compact BVH.
                            self.assertLess(math.dist(p[k], compact[i][k]), 0.01, (i, k))
                            prev = frames[i-1]["p"][k]
                            x, y, z = p[k]
                            # Test only when the *same* point stays on the ground.
                            if touching[i] and touching[i-1] and max(abs(y), abs(prev[1])) < 1e-5:
                                error = math.dist(prev, (x, y, z + advance))
                                self.assertLess(error, 0.001, (i, k))
                for poses in ([f["p"] for f in frames], compact):
                    for name in ("hips", "head", "shin.L", "shin.R", "foot.L", "foot.R"):
                        steps = [math.dist(p[name], poses[i-1][name]) for i, p in enumerate(poses)]
                        self.assertGreater(steps[0], 0, name)  # No duplicate endpoint.
                        self.assertLess(steps[0], 1.5 * max(steps[1:]) + 0.01, name)

    def test_segment_com(self):
        # Rebuild 20 point masses from the exported landmarks, not ref_*.
        # Each tuple gives the mass fraction and two points with a weight.
        segments = [
            (0.081, "neck", "head_end", 0.51), (0.144, "hips", "L5", 0.53),
            (0.143, "L5", "lower_chest", 0.49), (0.210, "lower_chest", "neck", 0.42),
        ]
        for s in (".L", ".R"):
            segments.extend([
                (0.028, "upper_arm"+s, "forearm"+s, 0.436),
                (0.016, "forearm"+s, "hand"+s, 0.43),
                (0.006, "hand"+s, "hand"+s+"_end", 0.5),
                (0.100, "thigh"+s, "shin"+s, 0.433),
                (0.0465, "shin"+s, "foot"+s, 0.433),
                (0.006, "calc"+s, "mid"+s, 0.29),
                (0.006, "mid"+s, "toe"+s, 0.53),
                (0.0025, "MTP2"+s, "tip2"+s, 0.47),
            ])
        self.assertAlmostEqual(sum(seg[0] for seg in segments), 1)
        for clip in self.clips:
            with self.subTest(clip=clip["id"]):
                for f in clip["frames"]:
                    p, d = f["p"], f["d"]
                    for j, axis in enumerate("xyz"):
                        mean = sum(m * ((1-r)*p[a][j] + r*p[b][j]) for m, a, b, r in segments)
                        self.assertAlmostEqual(mean, 1000 * d["body_" + axis], delta=1e-6)
                    fit = math.dist([d["smooth_" + a] for a in "xyz"], [d["ref_" + a] for a in "xyz"])
                    self.assertAlmostEqual(1000 * fit, d["fit_mm"])

    def test_force_and_reference_com(self):
        for clip in self.clips:
            with self.subTest(clip=clip["id"]):
                rows = [f["d"] for f in clip["frames"]]
                mass, fps = clip["mass_kg"], clip["fps"]
                for axis in "xyz":
                    impulse = sum(d["F" + axis] for d in rows) / fps
                    gravity = G if axis == "y" else 0
                    self.assertAlmostEqual(impulse, mass * gravity * len(rows) / fps, delta=1e-5)
                    # Discrete acceleration of the reference trajectory only.
                    # The separate segment-weighted CoM has a fitting residual.
                    x = [d["ref_" + axis] for d in rows]
                    for i, d in enumerate(rows):
                        a = (x[i-1] - 2*x[i] + x[(i+1) % len(x)]) * fps**2
                        total = sum(d[s + "_F" + axis] for s in SIDES)
                        self.assertAlmostEqual(d["F" + axis], total, delta=1e-5)
                        self.assertAlmostEqual(total, mass * (a + gravity), delta=1e-5, msg=(axis, i))
                for d in rows:
                    self.assertEqual(d["mass_kg"], mass)
                    self.assertAlmostEqual(d["gravity_N"], -mass * G)
                    self.assertAlmostEqual(d["vertical_BW"], d["Fy"] / (mass * G))

    def test_foot_and_combined_cop(self):
        for clip in self.clips:
            with self.subTest(clip=clip["id"]):
                for i, f in enumerate(clip["frames"]):
                    d = f["d"]
                    for s in SIDES:
                        load = d[s + "_Fy"]
                        self.assertGreaterEqual(load, 0)
                        x, z = d[s + "_cop_x"], d[s + "_cop_z"]
                        if load == 0:
                            self.assertEqual((x, z, d[s + "_Fx"], d[s + "_Fz"]), (None, None, 0, 0))
                        else:
                            self.assertEqual(d[s + "_contact"], 1)
                            self.assertTrue(inside_support(f["p"], s, clip["height_cm"],
                                                          1000*x, 1000*z), (i, s))
                    for axis in "xz":
                        moment = sum(
                            ((d[s + "_cop_" + axis] or 0) - d["ref_" + axis]) * d[s + "_Fy"]
                            + d["ref_y"] * d[s + "_F" + axis] for s in SIDES)
                        self.assertAlmostEqual(moment, d["M" + axis + "y_Nm"], delta=1e-5)
                        if d["Fy"] == 0:
                            self.assertIsNone(d["cop_" + axis])
                        else:
                            weighted = sum(d[s + "_Fy"] * (d[s + "_cop_" + axis] or 0) for s in SIDES)
                            self.assertAlmostEqual(d["cop_" + axis], weighted / d["Fy"])

    def test_relative_angles_and_schematic_paths(self):
        for clip in self.clips:
            with self.subTest(clip=clip["id"]):
                frames = clip["frames"]
                for side in SIDES:
                    # Rigid limbs and five digital rays must not stretch over the cycle.
                    chains = [("thigh", "shin", "foot"), ("upper_arm", "forearm", "hand"),
                              ("met1", "MTP1", "IP1", "tip1")]
                    for n in "2345":
                        chains.append(tuple(k+n for k in ("met", "MTP", "PIP", "DIP", "tip")))
                    for chain in chains:
                        for parent, child in zip(chain, chain[1:]):
                            a, b = parent + "." + side, child + "." + side
                            lengths = [math.dist(f["p"][a], f["p"][b]) for f in frames]
                            self.assertLess(max(lengths) - min(lengths), 0.001, (a, b))
                            self.assertGreater(min(lengths), 0)
                    for joint in ("hip", "knee", "ankle", "mtp"):
                        x = [f["a"][side + "_" + joint] for f in frames]
                        self.assertGreater(max(x) - min(x), 1)
                        self.assertLess(abs(x[-1]-x[0]), 1.5*max(abs(a-b) for a, b in zip(x, x[1:])) + 0.01)
                for f in frames:
                    a = f["a"]
                    pairs = {k[:-2] for k in a if "_to_" in k}
                    self.assertEqual(len(pairs), 92)
                    for key in pairs:
                        self.assertTrue(all(abs(a[key+"_"+j]) <= 180 for j in "xyz"))
                    self.assertEqual(len(f["paths"]), 44)
                    m = f["m"]
                    for tag, pts in f["paths"].items():
                        cm = sum(math.dist(u,v) for u, v in zip(pts, pts[1:])) / 10
                        self.assertGreater(cm, 0)
                        self.assertAlmostEqual(m[tag+"_cm"], cm, delta=1e-5)
                        self.assertTrue(0 <= m[tag+"_cue"] <= 1)


class OutputSafetyTests(unittest.TestCase):
    def test_existing_destination_unchanged(self):
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp) / "existing"
            destination.mkdir()
            sentinel = destination / "data.json"
            sentinel.write_bytes(b"keep")
            run = generate(destination)
            self.assertEqual(run.returncode, 2, run.stderr)
            self.assertIn("--out", run.stderr)
            self.assertEqual(sentinel.read_bytes(), b"keep")
            self.assertEqual(list(destination.iterdir()), [sentinel])


if __name__ == "__main__":
    unittest.main()

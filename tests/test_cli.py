"""Exercise the optional CLI choices in isolated folders, even with GAIT_OUTPUT."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


GENERATOR = Path(__file__).resolve().parents[1] / "generate.py"


def invoke(destination, *arguments):
    env = os.environ.copy()
    env.pop("GAIT_OUTPUT", None)
    return subprocess.run(
        [sys.executable, "-B", str(GENERATOR), "--out", str(destination), *arguments],
        cwd=destination.parent, env=env, capture_output=True, text=True, timeout=120)


class SelectionTests(unittest.TestCase):
    def test_profile_variations(self):
        examples = (
            ("--posture", "7", "F01_pose7", "左肩を少し下げる"),
            ("--gesture", "2", "F01_arm2", "右手で挨拶"),
        )
        for option, number, code, label in examples:
            with self.subTest(option=option), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "動作 1"
                run = invoke(out, "--profile", "F01", option, number)
                self.assertEqual(run.returncode, 0, run.stderr)
                clips = json.loads((out / "data.json").read_text(encoding="utf-8"))["clips"]
                self.assertCountEqual([c["mode"] for c in clips], ["walk", "run"])
                self.assertTrue((out / "index.html").is_file())
                for c in clips:
                    self.assertEqual(c["id"], code + "_" + c["mode"])
                    self.assertIn(label, c["name"])
                    for ext in (".bvh", ".csv"):
                        self.assertGreater((out / (c["id"] + ext)).stat().st_size, 0)
                    # Check the actual movement, not just the changed name.
                    self.assertTrue(c["frames"])
                    for frame in c["frames"]:
                        p = frame["p"]
                        if option == "--posture":
                            self.assertLess(p["upper_arm.L"][1], p["upper_arm.R"][1])
                        else:
                            self.assertGreater(p["hand.R"][1], p["forearm.R"][1])

    def test_invalid_choices_leave_no_output(self):
        profile = ("--profile", "F01")
        cases = [
            ("--profile", "unknown"),
            ("--posture", "1"),
            ("--gesture", "2"),
            (*profile, "--posture", "7", "--gesture", "2"),
            (*profile, "--posture", "0"),
            (*profile, "--posture", "99"),
            (*profile, "--gesture", "0"),
            (*profile, "--gesture", "99"),
            (*profile, "--gesture", "wave"),
            (*profile, "--post", "1"),
        ]
        for args in cases:
            with self.subTest(args=args), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "unused"
                run = invoke(out, *args)
                self.assertEqual(run.returncode, 2, run.stderr)
                self.assertTrue(run.stderr)
                self.assertNotIn("Traceback", run.stderr)
                self.assertFalse(out.exists())

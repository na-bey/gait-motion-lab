"""Editable, fictional examples. Inputs are kg, cm, degrees and frames at 60 Hz.

The role label has no effect on movement. The age field selects a few
illustrative short-stride adjustments up to and including age 13. These
are scenarios for animation, never reference ranges or population averages.
"""
from dataclasses import replace

from .library_gait import Walk
from .running import runner


WALKS = (
    Walk(code="F01", title="成人女性", role="女", age=21,
         height=158.63, mass=53.5, leg=73.6, hip=16.6, asis=22.4,
         breadth=34.7, shoulders=32, upper=.512, n=62, step=56.71,
         width=7.8, toeout=3.2, sweep=2.74, yaw=4.9, roll=2.52,
         tilt=3.9, sway=2.3, lean=4.2, curve=2.6, twist=4.15, side=.86,
         arm=14.15, arm_bias=.46, elbow=19, spread=7.8),
    Walk(code="P10", title="成人男性", role="男", age=27,
         height=178, mass=73, leg=86, hip=18.9, asis=25, breadth=38,
         shoulders=38, n=59, step=73, width=12, yaw=4, lean=7,
         twist=8, lag=-.02, arm=20, arm_bias=3),
    Walk(code="G02", title="学童児", age=10,
         height=138, mass=32, leg=65, hip=15, asis=19, breadth=29,
         shoulders=28, n=55, step=61.875, width=9, roll=4, sway=2.4,
         twist=8, arm=25, elbow=38),
    Walk(code="P05", title="10代女子", role="女", age=13,
         height=155, mass=44, leg=72.8, hip=15.55, asis=21.1, breadth=31.6,
         shoulders=29, n=62, step=57.7, width=8.6, double=.0994, lean=5.6,
         curve=6.2, twist=2.6, lag=.08, gaze=4.8, arm=13),
    Walk(code="P06", title="10代男子", role="男", age=15,
         height=171, mass=59, leg=84, hip=17, asis=22, breadth=34,
         shoulders=35, n=72, step=69, width=12, double=.089, roll=2,
         tilt=0, side=2.1, arm=14, elbow=14),
)


def trials():
    """Pairs share a body. Cadence and support duration vary between modes."""
    for w in WALKS:
        yield w
        run = runner(w)
        if w.code == "G02":
            run = replace(run, step=117.25, n=42, double=-.1843)
        elif w.code == "P10":
            run = replace(run, step=106.6, n=44, double=-.1625)
        elif w.code == "P06":
            run = replace(run, step=103.5, n=44, double=-.167)
        yield run

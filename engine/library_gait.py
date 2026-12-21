"""Gait parameters in centimetres and degrees, plus a mass input in kg."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Walk:
    code: str = 'C00'
    title: str = '基準の一歩'
    age: int = 0
    role: str = '指定なし'
    mass: float = 65  # design input in kg, independent of age and sex
    height: float = 168
    leg: float = 81    # femoral + shank link lengths, HJC to ankle
    hip: float = 17.6  # between hip centres
    asis: float = 23
    breadth: float = 36  # skin envelope at trochanter level, descriptive only
    shoulders: float = 34
    upper: float = .515
    n: int = 64        # frames / cycle at 60 Hz
    step: float = 65
    width: float = 10
    double: float = .102  # overlap per transfer, fraction of stride
    time_bias: float = 0   # shift right strike later
    length_bias: float = 0  # add cm to step ending at right strike
    toeout: float = 5
    foot_bias: float = 0   # add on left, subtract on right
    landing: float = 15
    push: float = 48
    flex: float = 61
    lift: float = 1.75
    sweep: float = 1.2
    load: float = 16
    bend: float = 5
    yaw: float = 5.2
    roll: float = 3
    tilt: float = 3
    sway: float = 2.8
    offset: float = 0
    lean: float = 4
    curve: float = 2
    twist: float = 5
    side: float = 1.1
    lag: float = .035
    gaze: float = 1
    arm: float = 16
    arm_bias: float = 0
    elbow: float = 21
    spread: float = 9

    posture: int = 0
    gesture: int = 0

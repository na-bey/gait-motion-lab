"""Generate local, synthetic walk/run cycles. No dependencies or downloads."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import re

from engine.arms import TASKS, task
from engine.exporter import write_bvh
from engine.posture import STYLES, make as set_posture
from engine.prepare import prepare
from engine.presets import WALKS, trials
from engine.records import clip_data, write_csv
from viewer import build_viewer


def select_trials(profile=None, posture=None, gesture=None):
    """Filter matched walk/run pairs before applying optional movement edits."""
    if posture is not None and gesture is not None:
        raise ValueError("--posture and --gesture cannot be combined")
    if profile is None and (posture is not None or gesture is not None):
        raise ValueError("--posture and --gesture require --profile")
    selected = []
    for w in trials():
        if profile is not None and w.code != profile:
            continue
        if posture is not None:
            changed = set_posture(w, posture)
            w = replace(changed, title=f"{w.title} / {changed.title}")
        elif gesture is not None:
            w = task(w, gesture)
        selected.append(w)
    if not selected:
        raise ValueError("Unknown profile")
    return selected


def write_clips(out, settings=None):
    """Write the synchronized BVH, CSV and viewer data to a new directory."""
    out = Path(out)
    settings = select_trials() if settings is None else tuple(settings)
    if not settings:
        raise ValueError("Select at least one clip")
    seen = set()
    for w in settings:
        if not re.fullmatch(r"[A-Za-z0-9_]+", w.code):
            raise ValueError("Use letters, digits and underscores in clip codes")
        key = w.code.lower(), w.double < 0
        if key in seen:
            raise ValueError(f"Duplicate clip code and mode: {w.code}")
        seen.add(key)
    out.mkdir(parents=True, exist_ok=False)
    clips = []
    for trial in settings:
        w, detailed = prepare(trial)
        clip = clip_data(w, detailed)
        name = clip["id"]
        write_bvh(out / (name+".bvh"), w, detailed)
        write_csv(out / (name+".csv"), clip)
        clips.append(clip)
        print(f"{name:10}  {w.n} frames  {clip['speed_m_s']:.3f} m/s", flush=True)
    with (out/"data.json").open("x", encoding="utf-8") as f:
        json.dump({"clips": clips}, f, ensure_ascii=False, allow_nan=False,
                  separators=(",", ":"))


def main():
    def menu(labels):
        return " / ".join(f"{i} {s}" for i, s in enumerate(labels, 1))

    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--profile", choices=[w.code for w in WALKS],
                        help=" / ".join(f"{w.code} {w.title}" for w in WALKS))
    variation = parser.add_mutually_exclusive_group()
    variation.add_argument("--posture", type=int, choices=range(1, len(STYLES)+1),
                           help="Requires --profile. " + menu(s[0] for s in STYLES))
    variation.add_argument("--gesture", type=int, choices=range(1, len(TASKS)),
                           help="Requires --profile. " + menu(TASKS[1:]))
    args = parser.parse_args()
    try:
        selected = select_trials(args.profile, args.posture, args.gesture)
    except ValueError as error:
        parser.error(str(error))
    try:
        write_clips(args.out, selected)
    except FileExistsError as error:
        parser.error(f"Refusing to overwrite {error.filename!r}. Choose a new --out directory.")
    print(build_viewer(args.out))


if __name__ == "__main__":
    main()

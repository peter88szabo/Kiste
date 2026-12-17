"""Reproduce the two shared chamber-input scans for the low-NO experiment."""
import argparse
from pathlib import Path
import subprocess
import sys

from kiste import ROOT

TRIALS = {
    **{f"forcing/hono_{pct}": ("hono_scale", pct/100) for pct in (0, 50, 150, 200)},
    **{f"forcing/feed_{s}": ("duration_s", s) for s in (0, 60, 300)},
}


def run(args):
    for folder, (key, value) in TRIALS.items():
        option = "--duration" if key == "duration_s" else "--hono-scale"
        cmd = [sys.executable, ROOT/"kiste.py", "--config", ROOT/"config/novelli.yaml", "--models",
               "lim1", "lim2", "--exe", args.exe, "--jobs", str(args.jobs), option, str(value),
               "--out", args.out/folder]
        if args.edf:
            cmd.extend(["--edf", args.edf])
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"results")
    parser.add_argument("--exe", type=Path, default=ROOT/"build/kiste")
    parser.add_argument("--edf", type=Path, help="Path to the 20 July EDF")
    parser.add_argument("--jobs", type=int, default=2)
    run(parser.parse_args())

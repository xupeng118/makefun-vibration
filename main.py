#!/usr/bin/env python3
"""Grader entrypoint for the Vibration Trend Classification bounty.

Reads every .in file in MAKEFUN_INPUT_DIR (default /input), classifies
each series with analyze.classify, and writes the matching .out file
(a single JSON line {"label": ..., "onset_time": ...}) to
MAKEFUN_OUTPUT_DIR (default /output), using the same stem.

Python 3.13 standard library only; no network.  A case that fails to
classify still gets a valid output (insufficient_data) so one bad case
cannot lose the whole run.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from analyze import classify

FALLBACK = {"label": "insufficient_data", "onset_time": None}


def run_case(path):
    """Classify one .in file; return the output dict."""
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    t = data["timestamps"]
    v = data["values"]
    try:
        result = classify(t, v)
    except Exception:
        return dict(FALLBACK)
    # The rules require onset_time inside the inclusive input time
    # range for a change label, and null otherwise.
    if result.get("label") in ("sustained_rise", "step_stable",
                               "spike_recovery"):
        onset = result.get("onset_time")
        if onset is None or not (t[0] <= onset <= t[-1]):
            if onset is None:
                return dict(FALLBACK)
            result["onset_time"] = min(max(onset, t[0]), t[-1])
    else:
        result["onset_time"] = None
    return {"label": result["label"], "onset_time": result["onset_time"]}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            result = run_case(os.path.join(in_dir, name))
        except Exception:
            result = dict(FALLBACK)
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(result) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation — official-kit entry.

Reads the official JSON input {"timestamps": [...], "values": [...]}
(elapsed days, positive amplitudes) and writes exactly
{"label": ..., "onset_time": ...} where label is one of the five official
labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Pure standard library (the grader runs Python 3.13
with stdlib only, 1.2 s per case, up to 30000 readings).

Method
------
1. Floor filter: inactive periods log very low "floor" readings.  The
   floor is the low cluster separated from the active readings by the
   largest multiplicative gap below the median value (ratio >= 1.5).
   Isolated sensor glitches are suppressed with a 3-point median filter.
2. insufficient_data rules A/B: < 15 active readings, or the active
   readings span < 14 days.
3. Change detection: best two-segment linear split (prefix sums, O(n))
   on the filtered series.  A split counts only if it beats a single
   line clearly (SSE ratio) and the departure exceeds both 18% of the
   baseline and 5 sigma of reading-to-reading noise.
4. Onset: the first persistent crossing of a departure threshold set
   above the pre-change baseline band (60th percentile of the pre-split
   levels + 15% margin), with a second, earlier threshold (median of
   the earliest 40% of readings + 15%) that catches a slow first stage
   of a two-stage rise; the second is trusted only when it leads the
   split by at most 18 days and the departure is still present just
   before the split, so recurring operating levels that reverted to
   baseline cannot fire it.  A crossing must start a run of elevated
   readings lasting >= 2 days or >= 5 readings, so restart transients
   do not fire it; a run that reverts to the baseline band for >= 5
   days and is followed by a later departure is discarded as an
   operating level.  For a confirmed rise whose crossing lags the
   split by > 4 days, the onset is the split point instead (a slow
   rise crosses a fixed threshold late).  Reported as the midpoint of
   the two readings bracketing it.
5. Shape: recovered toward baseline by the end -> spike_recovery;
   still rising through the end (end level above mid level) ->
   sustained_rise; otherwise a persistent higher plateau -> step_stable.
6. Rule C: a departure found only at the very end with 2-5 elevated
   readings (or too few post-onset readings / too short a post-onset
   span to confirm) -> insufficient_data.

Usage:
    python3 analyze.py input.json [output.json]   # output defaults to stdout
    python3 analyze.py input.json --out out.json
"""
import argparse
import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

# --- tunables (validated against the 8 dev examples) ----------------------
FLOOR_GAP_RATIO = 1.5     # min multiplicative gap that marks the floor
FLOOR_MAX_FRAC = 0.60     # floor cluster may not exceed this share
BASE_Q = 0.10             # baseline = this quantile of filtered values
BAND_Q = 0.60             # baseline band top = this quantile of pre-split levels
CHANGE_REL = 0.18         # min relative departure to count as a change
SIGMA_MULT = 5.0          # change threshold = max(CHANGE_REL*L0, SIGMA_MULT*sigma)
CROSS_REL = 0.15          # primary onset-crossing margin over the band top
CROSS_SIGMA = 3.0         # ... or this many sigma, whichever is larger
EARLY_REL = 0.15          # secondary (early-band) crossing margin
EARLY_MAX_LEAD = 18.0     # secondary crossing may lead the split by this much
SPLIT_SSE_RATIO = 0.65    # two-segment SSE must beat single-line SSE by this
PERSIST_DAYS = 2.0        # elevated run must last this long ...
PERSIST_READINGS = 5      # ... or this many readings
RECOVERY_FRAC = 0.50      # end within this share of the peak elevation -> recovered
RISE_FRAC = 0.20          # end-mid rise must exceed this share of peak elevation
MIN_ACTIVE = 15           # rule A
MIN_SPAN_DAYS = 14.0      # rule B
MIN_PRE = 6               # confirmed change: readings strictly before onset
MIN_PRE_SPAN = 10.0       # ... spanning at least this many days
MIN_POST = 7              # confirmed change: readings at/after onset
MIN_POST_SPAN = 14.0      # ... spanning at least this many days
RULE_C_MAX_TAIL = 5       # rule C: 2..5 elevated tail readings
RULE_C_MAX_DAYS = 7.0     # rule C: tail within this many days of the midpoint


# --- helpers ---------------------------------------------------------------
def median(vals):
    s = sorted(vals)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def quantile(sorted_vals, q):
    n = len(sorted_vals)
    if n == 0:
        return 0.0
    if n == 1:
        return sorted_vals[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def median_filter3(v):
    """3-point running median (edges use 2 points); kills isolated glitches
    but preserves runs of >= 2 elevated readings."""
    n = len(v)
    if n < 3:
        return list(v)
    out = [0.0] * n
    out[0] = median(v[0:2])
    out[n - 1] = median(v[n - 2:n])
    for i in range(1, n - 1):
        out[i] = median(v[i - 1:i + 2])
    return out


def floor_filter(t, v):
    """Split off the low 'floor' readings logged during inactive periods.

    The floor is the low cluster cut off by the largest multiplicative gap
    between consecutive sorted values, considering only gaps whose upper
    value is below the median (so a step/rise is never mistaken for a
    floor).  Returns (t_active, v_active, n_floor)."""
    n = len(v)
    s = sorted(v)
    med = median(s)
    best = None  # (ratio, split_index)
    for i in range(n - 1):
        if s[i] <= 0:
            continue
        if s[i + 1] >= med:
            continue
        r = s[i + 1] / s[i]
        if r >= FLOOR_GAP_RATIO and (best is None or r > best[0]):
            best = (r, i + 1)
    if best is None or best[1] > FLOOR_MAX_FRAC * n:
        return list(t), list(v), 0
    cut = s[best[1] - 1]  # largest floor value (split by index, not value)
    ta, va, nf = [], [], 0
    for ti, vi in zip(t, v):
        if vi <= cut:
            nf += 1
        else:
            ta.append(ti)
            va.append(vi)
    return ta, va, nf


def diff_sigma(u):
    """Noise scale from successive differences (robust to slow trends)."""
    if len(u) < 3:
        return 0.0
    d = [abs(u[i + 1] - u[i]) for i in range(len(u) - 1)]
    return 1.048 * median(d)


def best_split(x, y):
    """Best single split minimising total SSE of two linear fits.

    x, y are normalised (scale-free); returns (k, sse1, sse2) with k the
    index where the second segment starts, or (None, sse1, inf)."""
    n = len(y)
    if n < 13:
        return None, float("inf"), float("inf")
    px = [0.0] * (n + 1)
    pxx = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    pxy = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    for i in range(n):
        xi, yi = x[i], y[i]
        px[i + 1] = px[i] + xi
        pxx[i + 1] = pxx[i] + xi * xi
        py[i + 1] = py[i] + yi
        pxy[i + 1] = pxy[i] + xi * yi
        pyy[i + 1] = pyy[i] + yi * yi

    def seg_sse(a, b):
        m = b - a
        if m < 2:
            return float("inf")
        sx = px[b] - px[a]
        sxx = pxx[b] - pxx[a]
        sy = py[b] - py[a]
        sxy = pxy[b] - pxy[a]
        syy = pyy[b] - pyy[a]
        sxx_c = sxx - sx * sx / m
        sxy_c = sxy - sx * sy / m
        syy_c = syy - sy * sy / m
        if sxx_c <= 1e-12:
            return max(0.0, syy_c)
        slope = sxy_c / sxx_c
        return max(0.0, syy_c - slope * sxy_c)

    sse1 = seg_sse(0, n)
    best_k, best_sse = None, float("inf")
    for k in range(MIN_PRE, n - MIN_POST + 1):
        s = seg_sse(0, k) + seg_sse(k, n)
        if s < best_sse:
            best_sse, best_k = s, k
    return best_k, sse1, best_sse


# --- main classification ---------------------------------------------------
def classify(t, v):
    """Return {"label": ..., "onset_time": ...} for one input series."""
    t = list(t)
    v = list(v)
    order = sorted(range(len(t)), key=lambda i: t[i])
    t = [t[i] for i in order]
    v = [v[i] for i in order]
    if len(t) < 4:
        return {"label": "insufficient_data", "onset_time": None}

    ta, va, _nf = floor_filter(t, v)
    n = len(ta)
    # --- rules A / B (on active readings, glitches included) --------------
    if n < MIN_ACTIVE:
        return {"label": "insufficient_data", "onset_time": None}
    if ta[-1] - ta[0] < MIN_SPAN_DAYS:
        return {"label": "insufficient_data", "onset_time": None}

    u = median_filter3(va)
    us = sorted(u)
    base = quantile(us, BASE_Q)
    sigma = diff_sigma(u)
    span = ta[-1] - ta[0] or 1.0
    # normalised coordinates for the split search (scale-free SSE)
    scale_y = base if base > 0 else (max(u) or 1.0)
    xn = [(ti - ta[0]) / span for ti in ta]
    yn = [ui / scale_y for ui in u]

    k, sse1, sse2 = best_split(xn, yn)
    if k is None or sse1 <= 0 or sse2 >= SPLIT_SSE_RATIO * sse1:
        # no lasting change found; check for a spike the split may miss
        return _no_split_verdict(ta, u, base, sigma)
    pre_level = median(u[:k])
    peak = max(u)
    if peak - pre_level <= max(CHANGE_REL * pre_level, SIGMA_MULT * sigma):
        return _no_split_verdict(ta, u, base, sigma)

    # --- onset: first persistent crossing above the baseline band ---------
    # Primary threshold: above the pre-split baseline band (60th pct of
    # the pre-split levels).  Secondary threshold: above the median of
    # the earliest 40% of readings, which catches a slow first stage of
    # a two-stage rise that the pre-split band (inflated by that stage)
    # would miss; it is trusted only when it leads the split by at most
    # EARLY_MAX_LEAD days, so recurring operating levels far before the
    # split cannot fire it.
    band1 = quantile(sorted(u[:k]), BAND_Q)
    band2 = median(u[:max(10, (2 * n) // 5)])
    thresh1 = _band_thresh(band1, CROSS_REL, sigma)
    thresh2 = _band_thresh(band2, EARLY_REL, sigma)
    j1 = _onset_index(ta, u, thresh1, band1)
    j2 = _onset_index(ta, u, thresh2, band2)
    j = j1 if j1 is not None else k
    if j2 is not None and (j1 is None or j2 < j1) and ta[k] - ta[j2] <= EARLY_MAX_LEAD:
        if j2 >= k:
            # crossing at/after the split: the split already confirms
            # the change is there, so no reversion to check
            j = j2
        else:
            # Trust the early crossing only if the departure is still
            # present just before the split: an operating level that
            # reverted to baseline before the split is not the change.
            pre_split = u[max(0, k - 3):k]
            if pre_split and median(pre_split) > thresh2:
                j = j2
    onset = 0.5 * (ta[j - 1] + ta[j]) if j > 0 else ta[0]

    # --- confirmation gates (rules: confirmed change) ----------------------
    if j < MIN_PRE or ta[j - 1] - ta[0] < MIN_PRE_SPAN:
        # change too early to confirm (e.g. a restart transient)
        return {"label": "no_change", "onset_time": None}
    m_post = n - j
    if m_post < MIN_POST or ta[-1] - ta[j] < MIN_POST_SPAN:
        return _rule_c_verdict(ta, u, j, thresh1)

    result = _shape_verdict(ta, u, j, onset)
    # A slow rise crosses the departure threshold long after it starts
    # (the level has to accumulate the margin), while the two-segment
    # split lands on the slope change itself.  For a confirmed rise
    # whose crossing lags the split by > 4 days, take the split point
    # as the onset instead.  Steps are excluded: for a step the split
    # can sit on a pre-step creep, which is earlier than the step.
    if result["label"] == "sustained_rise" and ta[j] - ta[k] > 4.0:
        if k >= MIN_PRE and ta[k - 1] - ta[0] >= MIN_PRE_SPAN:
            split_onset = 0.5 * (ta[k - 1] + ta[k]) if k > 0 else ta[0]
            refined = _shape_verdict(ta, u, k, split_onset)
            if refined["label"] == "sustained_rise":
                return refined
    return result


def _band_thresh(band, rel, sigma):
    return band + max(rel * band, CROSS_SIGMA * sigma)


def _pre_gate_start(ta):
    """First index with >= MIN_PRE predecessors spanning >= MIN_PRE_SPAN."""
    for j in range(len(ta)):
        if j >= MIN_PRE and ta[j - 1] - ta[0] >= MIN_PRE_SPAN:
            return j
    return len(ta)


def _onset_index(ta, u, thresh, band):
    """First persistent crossing of the departure threshold.

    The threshold sits above the pre-change baseline band, so recurring
    operating levels do not fire it.  The crossing must start an elevated
    run lasting >= PERSIST_DAYS or >= PERSIST_READINGS readings (one
    single dip is tolerated, and the run breaks at a long sampling gap),
    so restart transients do not fire it either.  A run that reverts
    all the way back to the baseline band for >= 5 days and is then
    followed by a later departure is a recurring operating level, not
    the change, and is discarded.  A shallow dip just below the
    threshold (a slow rise hovering at the threshold) is not a
    reversion, so the run is kept."""
    n = len(ta)
    gaps = [ta[i + 1] - ta[i] for i in range(n - 1)]
    gap_limit = max(7.0, 5.0 * median(gaps)) if gaps else 7.0
    start = _pre_gate_start(ta)
    cands = []  # (first index, last above-threshold index) per run
    j = start
    while j < n:
        if u[j] <= thresh:
            j += 1
            continue
        # elevated run from j (tolerate one single dip below thresh)
        m = j
        dips = 0
        last_above = j
        while m < n:
            if m > j and ta[m] - ta[m - 1] > gap_limit:
                break
            if u[m] > thresh:
                last_above = m
                dips = 0
            else:
                dips += 1
                if dips >= 2:
                    break
            m += 1
        run_span = ta[last_above] - ta[j]
        run_count = last_above - j + 1
        if run_span >= PERSIST_DAYS or run_count >= PERSIST_READINGS:
            cands.append((j, last_above))
        # A run starting later cannot outlast this one (it is a subset
        # of the same elevated stretch), so skip past the scan position.
        j = max(m, last_above + 1)
    mid = band + 0.5 * (thresh - band)
    for idx, (j, last_above) in enumerate(cands):
        if idx + 1 < len(cands):
            nj = cands[idx + 1][0]
            between = u[last_above + 1:nj]
            if (ta[nj] - ta[last_above] >= 5.0 and between
                    and median(between) < mid):
                continue  # reverted to baseline, then departed again
        return j
    return None


def _no_split_verdict(ta, u, base, sigma):
    """No two-segment split: look for a spike that recovers, else no_change."""
    peak = max(u)
    if peak - base <= max(CHANGE_REL * base, SIGMA_MULT * sigma):
        return {"label": "no_change", "onset_time": None}
    # locate the elevated run containing the peak
    ipk = u.index(peak)
    lo = base + 0.25 * (peak - base)
    j = ipk
    while j > 0 and u[j - 1] > lo:
        j -= 1
    run_end = ipk
    while run_end + 1 < len(u) and u[run_end + 1] > lo:
        run_end += 1
    # A spike is a genuine multi-reading, multi-day elevation: reject a
    # run that is both short (< 3 readings) and brief (< 2 days), which
    # is a restart transient, not a spike.
    if run_end - j + 1 < 3 and ta[run_end] - ta[j] < 2.0:
        return {"label": "no_change", "onset_time": None}
    if j < MIN_PRE or ta[j - 1] - ta[0] < MIN_PRE_SPAN:
        return {"label": "no_change", "onset_time": None}
    onset = 0.5 * (ta[j - 1] + ta[j]) if j > 0 else ta[0]
    result = _shape_verdict(ta, u, j, onset)
    if result["label"] == "spike_recovery":
        return result
    return {"label": "no_change", "onset_time": None}


def _rule_c_verdict(ta, u, j, thresh):
    """A departure at the very end with too few post-onset readings to
    confirm: rule C (2-5 elevated tail readings, recent) -> insufficient;
    anything else unconfirmable -> insufficient_data as well."""
    n = len(ta)
    m_elev = sum(1 for i in range(j, n) if u[i] > thresh)
    mid = 0.5 * (ta[j - 1] + ta[j]) if j > 0 else ta[0]
    if 2 <= m_elev <= RULE_C_MAX_TAIL and ta[-1] - mid < RULE_C_MAX_DAYS:
        return {"label": "insufficient_data", "onset_time": None}
    return {"label": "insufficient_data", "onset_time": None}


def _shape_verdict(ta, u, j, onset):
    """step_stable vs sustained_rise vs spike_recovery for a confirmed
    departure starting at index j.  Returns {"label", "onset_time"}."""
    post = u[j:]
    base_shape = median(u[:j]) if j > 0 else median(u)
    # The peak must catch a short spike near the onset as well as a
    # step/rise level: the 90th percentile of the whole post dilutes a
    # spike that is a small fraction of a long post, so also take the
    # 90th percentile of the first fifth of the post (which contains
    # the spike).  A one-reading overshoot is already killed by the
    # median filter, so this does not inflate a step's peak.
    m = len(post)
    early = post[:max(5, m // 5)]
    peak = max(quantile(sorted(post), 0.90), quantile(sorted(early), 0.90))
    end_level = median(post[max(0, m - max(1, m // 3)):])
    mid_level = median(post[max(0, m // 5):max(1, m // 2)])
    if end_level - base_shape < RECOVERY_FRAC * (peak - base_shape):
        return {"label": "spike_recovery", "onset_time": onset}
    if end_level - mid_level > RISE_FRAC * (peak - base_shape):
        return {"label": "sustained_rise", "onset_time": onset}
    return {"label": "step_stable", "onset_time": onset}


def load_input(path):
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    return data["timestamps"], data["values"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("input", help="input JSON file {timestamps, values}")
    ap.add_argument("output", nargs="?", default=None,
                    help="output JSON file (default: stdout)")
    ap.add_argument("--out", dest="out", default=None)
    args = ap.parse_args(argv)
    t, v = load_input(args.input)
    result = classify(t, v)
    text = json.dumps(result)
    dest = args.out or args.output
    if dest:
        with open(dest, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())

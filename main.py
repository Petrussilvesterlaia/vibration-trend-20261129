"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input)
and writes one JSON line per .out file in MAKEFUN_OUTPUT_DIR (default
/output), using the same stem. Python 3.13 standard library only;
deterministic, no network access, nothing read outside the input files.

Method (all in log space, since the changes are multiplicative):
  1. Split off low "floor" readings logged while the machine is inactive:
     the largest gap between consecutive sorted log values, accepted only
     when the lower side is clearly below the series median.
  2. Drop isolated single-reading glitches (a reading far from both of its
     neighbours while the neighbours agree).
  3. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data.
  4. Find the strongest sustained upward level shift with a mean scan over
     10-reading windows, then walk back to the first reading whose forward
     median is clearly above the pre-change level, so the onset is the
     moment the baseline first departs.
  5. Shape: a peak that the tail leaves behind is a spike_recovery; a
     post-onset level that keeps climbing is a sustained_rise; otherwise a
     step_stable. A post-onset segment that keeps returning to the old
     level is recurring operating levels, i.e. no change.
  6. With no confirmed change, rule C: a clear departure confined to the
     last 2-5 active readings, ending within 7 days of its midpoint, means
     insufficient_data; otherwise no_change.
"""

import bisect
import json
import math
import os

MIN_LOG_SHIFT = 0.15      # ~16% level shift: smallest real change
SCAN_SHIFT = 0.12         # coarser mean-scan trigger; medians confirm
PERSIST_SHIFT = 0.10      # second-window bar for a sustained departure
TAIL_SHIFT = 0.25         # rule C needs a clear tail departure
FLOOR_GAP = 0.336         # log gap of ratio 1.4 between floor and active
FLOOR_MEDIAN_GAP = 1.05   # floor median must sit this far below the median


def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def _active_indices(logs):
    """Indices of active readings; low inactive floor readings excluded."""
    n = len(logs)
    if n < 4:
        return list(range(n))
    slogs = sorted(logs)
    overall_med = _median(slogs)
    # Largest gap between consecutive sorted log values in the lower half
    # of the distribution. (A heavy-tail outlier can open a bigger gap up
    # in the tail; the floor/active separation always sits low.)
    best_gap = 0.0
    best_p = -1
    for p in range(n - 1):
        if slogs[p] >= overall_med:
            break
        gap = slogs[p + 1] - slogs[p]
        if gap > best_gap:
            best_gap = gap
            best_p = p
    if best_p < 0 or best_gap < FLOOR_GAP:
        return list(range(n))
    lower = slogs[:best_p + 1]
    upper = slogs[best_p + 1:]
    if len(upper) < max(4, n // 10):
        return list(range(n))
    if _median(lower) > overall_med - FLOOR_MEDIAN_GAP:
        return list(range(n))
    cut = 0.5 * (slogs[best_p] + slogs[best_p + 1])
    return [i for i in range(n) if logs[i] > cut]


def _glitch_flags(lg):
    """True where a reading is an isolated glitch (far from both neighbours
    while the neighbours agree with each other)."""
    n = len(lg)
    keep = [True] * n
    if n < 3:
        return keep
    for i in range(n):
        if i == 0:
            if abs(lg[1] - lg[2]) < 0.25 and abs(lg[0] - lg[1]) > 0.7:
                keep[i] = False
        elif i == n - 1:
            if abs(lg[n - 2] - lg[n - 3]) < 0.25 and abs(lg[n - 1] - lg[n - 2]) > 0.7:
                keep[i] = False
        elif abs(lg[i - 1] - lg[i + 1]) < 0.25 and abs(lg[i] - 0.5 * (lg[i - 1] + lg[i + 1])) > 0.7:
            keep[i] = False
    return keep


def _fwd_persist(k, tc, lc, mc, base):
    """Forward level right after reading k and a little later, from
    time-bounded windows (first 5 readings within 3 / 2-7 days). The
    short forward window keeps dense sampling around a later event from
    pulling the onset earlier than the departure."""
    a = bisect.bisect_left(tc, tc[k], k)
    b = bisect.bisect_right(tc, tc[k] + 3.0, k)
    if b - a >= 3:
        fwd = _median(lc[a:min(b, a + 5)])
    elif k + 2 < mc and tc[k + 2] - tc[k] <= 7.0:
        fwd = _median(lc[k:min(mc, k + 3)])
    else:
        fwd = None
    a = bisect.bisect_left(tc, tc[k] + 2.0, k)
    b = bisect.bisect_right(tc, tc[k] + 7.0, k)
    if b - a >= 3:
        persist = _median(lc[a:min(b, a + 5)])
    else:
        persist = _median(lc[k + 3:min(mc, k + 8)])
    return (None if fwd is None else fwd - base), persist - base


def _confirmed(k, tc, mc):
    """Confirmation requirements for a change starting at reading k:
    >=6 readings before it spanning >=10 days, >=7 readings at/after it
    spanning >=14 days."""
    if k < 6 or mc - k < 7:
        return False
    if tc[k] - tc[0] < 10.0:
        return False
    if tc[-1] - tc[k] < 14.0:
        return False
    return True


def _tail_check(tc, lc, ta, act_idx):
    """Rule C (tail-only departure) or no_change. tc/lc are the clean active
    readings; ta the full active times; act_idx maps clean to active index."""
    mc = len(tc)
    for k in (5, 4, 3, 2):
        if mc - k < 12:
            continue
        pre = _median(lc[mc - k - 12:mc - k])
        tail = lc[mc - k:]
        tail_med = _median(tail)
        if tail_med - pre < TAIL_SHIFT:
            continue
        # Time condition on full active timestamps (glitches kept as times).
        t_last = ta[-1]
        t_pre_last = ta[act_idx[mc - k - 1]]
        t_tail_first = ta[act_idx[mc - k]]
        if t_last - 0.5 * (t_pre_last + t_tail_first) >= 7.0:
            continue
        # A return to an earlier high regime does not trigger C: the tail
        # level must not have been sustained earlier in the series.
        earlier = float("-inf")
        for s in range(0, max(1, mc - k - 11)):
            w = _median(lc[s:s + 12])
            if w > earlier:
                earlier = w
        if earlier >= tail_med - 0.10:
            continue
        # A decaying restart transient at the very end does not trigger C.
        if k >= 3 and _median(tail[-2:]) < _median(tail[:2]) - 0.15:
            continue
        return "insufficient_data", None
    return "no_change", None


def classify(ts, vs):
    n = len(ts)
    logs = [math.log(v) if v > 0 else math.log(1e-12) for v in vs]
    act = _active_indices(logs)
    ta = [ts[i] for i in act]
    la = [logs[i] for i in act]
    m = len(ta)
    # Rules A / B on the active set (glitches count as readings/timestamps).
    if m < 15 or ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None
    keep = _glitch_flags(la)
    act_idx = [i for i in range(m) if keep[i]]
    tc = [ta[i] for i in act_idx]
    lc = [la[i] for i in act_idx]
    mc = len(tc)
    if mc < 15 or tc[-1] - tc[0] < 14.0:
        tc, lc, mc = ta, la, m
        act_idx = list(range(m))
    # Strongest sustained upward shift: mean scan over 10-reading windows.
    pref = [0.0]
    for x in lc:
        pref.append(pref[-1] + x)

    def wmean(a, b):
        if b <= a:
            return 0.0
        return (pref[b] - pref[a]) / (b - a)

    best_i = -1
    best_s = 0.0
    for i in range(6, mc - 6):
        if not _confirmed(i, tc, mc):
            continue
        shift = wmean(i, min(mc, i + 10)) - wmean(max(0, i - 10), i)
        if shift > best_s:
            best_s = shift
            best_i = i
    if best_i < 0 or best_s < SCAN_SHIFT:
        return _tail_check(tc, lc, ta, act_idx)
    # Pre-change level: a 20-reading window just before the change region,
    # long enough to mix the recurring operating levels and to sit clear of
    # brief transients. When the change region is early, use all readings
    # before it instead (a short window there would be unrepresentative).
    if best_i >= 40:
        base = _median(lc[best_i - 40:best_i - 20])
    elif best_i >= 12:
        base = _median(lc[:best_i])
    else:
        base = _median(lc[:12])
    # Walk back to the first reading whose forward level is clearly above
    # the pre-change level and stays there. Scan the whole series: the
    # mean scan's argmax can sit before the true onset when operating
    # levels swing. Forward windows are bounded in TIME (days), not in
    # reading count, so dense sampling around an event cannot pull the
    # onset days earlier than the departure.
    onset_k = -1
    for k in range(6, mc - 6):
        if not _confirmed(k, tc, mc):
            continue
        fwd, persist = _fwd_persist(k, tc, lc, mc, base)
        if fwd is None or fwd < MIN_LOG_SHIFT or persist < PERSIST_SHIFT:
            continue
        # Long-horizon validation: the departure must still be visible
        # later (a step/rise), or a genuine peak must have occurred (a
        # spike). A run of one operating level fails both and is rejected.
        later = lc[k + 8:min(mc, k + 20)]
        if len(later) >= 4:
            long_med = _median(later)
            peak12 = base
            for s in range(k, min(mc - 4, k + 12)):
                w = _median(lc[s:s + 5])
                if w > peak12:
                    peak12 = w
            if long_med - base < 0.08 and peak12 - base < 0.30:
                continue
        onset_k = k
        break
    if onset_k < 0:
        # The mean scan fired, but no median-sustained departure exists
        # (e.g. a brief restart transient): not a confirmed change.
        return _tail_check(tc, lc, ta, act_idx)
    # Refine: a slow rise or ramp only clears the strict bar days after it
    # starts. Walk back from the first strict crossing while the level is
    # still clearly above the baseline (0.12 stays above the operating
    # levels' own swing, so it cannot walk back through a level run).
    while onset_k > 6:
        k = onset_k - 1
        if not _confirmed(k, tc, mc):
            break
        fwd, persist = _fwd_persist(k, tc, lc, mc, base)
        if fwd is None or fwd < 0.12 or persist < 0.05:
            break
        onset_k = k
    # Onset: the first clearly elevated reading when the previous reading is
    # Onset: the first clearly elevated reading when the previous reading is
    # recent; the middle of the gap when the change falls inside a long gap.
    if tc[onset_k] - tc[onset_k - 1] <= 8.0:
        onset = tc[onset_k]
    else:
        onset = 0.5 * (tc[onset_k - 1] + tc[onset_k])
    onset = min(max(onset, ts[0]), ts[-1])
    # Shape of the post-onset segment.
    post = lc[onset_k:]
    np_ = len(post)
    third = max(1, np_ // 3)
    mid_level = _median(post[third:2 * third]) if np_ >= 3 else post[-1]
    tail_level = _median(post[2 * third:]) if np_ >= 3 else post[-1]
    peak = post[0]
    for s in range(0, max(1, np_ - 4)):
        w = _median(post[s:s + 5])
        if w > peak:
            peak = w
    if peak - base >= 0.25 and peak - tail_level > 0.25 and tail_level - base < 0.6 * (peak - base):
        return "spike_recovery", onset
    # Recurring operating levels mimicking a step: the tail level was
    # already sustained before the onset. Compare against the 85th
    # percentile of the pre-onset readings (a brief transient cannot
    # inflate it, unlike the maximum).
    pre = lc[:onset_k]
    pre_sorted = sorted(pre)
    p85 = pre_sorted[min(len(pre_sorted) - 1, int(0.85 * len(pre_sorted)))]
    if tail_level < p85 + 0.05:
        return "no_change", None
    if tail_level - mid_level > 0.15:
        return "sustained_rise", onset
    return "step_stable", onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        try:
            label, onset = classify(data["timestamps"], data["values"])
        except Exception:
            label, onset = "no_change", None
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

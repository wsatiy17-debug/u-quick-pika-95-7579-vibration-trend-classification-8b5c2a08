#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input) and
writes {"label": ..., "onset_time": ...} to MAKEFUN_OUTPUT_DIR (default
/output) under the same stem.  Standard library only; the same input
always yields the same bytes.

How it works, in log10 amplitude (ratios become differences):
  * Inactive floor readings are recognised as a low cluster cut off
    from the working level by a clear gap, and removed; what is left
    is the active series.
  * Rules A and B (fewer than 15 active readings, or an active span
    under 14 days) give insufficient_data outright.
  * Short runs that stick out from the level on both sides are dropped
    as glitches or restart transients, but their timestamps stay part
    of the active span used by rules A, B and C.
  * A departure is a stretch of readings whose running median stays
    above the early baseline; brief decaying bumps are skipped as
    transients and the scan carries on.
  * A confirmed departure is labelled by its shape: the level falls
    back toward the baseline (spike_recovery), keeps climbing
    (sustained_rise), or settles on a new plateau (step_stable).
  * With no confirmed departure, a short elevated tail right at the
    end is rule C (insufficient_data); anything else is no_change.
"""

import bisect
import json
import math
import os
import sys

MIN_ACTIVE = 15
MIN_SPAN = 14.0
MIN_PRE = 6
MIN_PRE_SPAN = 10.0
MIN_POST = 7
MIN_POST_SPAN = 14.0
RULE_C_MAX = 5
RULE_C_DAYS = 7.0


def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def _mad_sigma(xs):
    """Robust sigma from the median absolute deviation."""
    if not xs:
        return 0.0
    med = _median(xs)
    return 1.4826 * _median([abs(x - med) for x in xs])


def _floor_mask(ts, ys):
    """True for readings belonging to the working (active) level.

    The floor is a low cluster cut off from the working level by one
    of the widest gaps in the sorted log values.  A cut is accepted
    only when the two sides are really distinct (wide gap, medians
    far apart, gap large against each side's spread) and the low side
    looks like a floor rather than an earlier baseline: it overlaps
    the upper side in time, or it is itself split into several low
    clusters, or it is only a couple of stray points, or -- on the
    first pass only -- it sits at least ten times lower.  The low
    side must also hold at most 55% of the readings, so a long
    baseline under a brief spike is never cut away.  A second pass
    can remove a further, higher floor level.
    """
    n = len(ys)
    keep = [True] * n
    if n < 4:
        return keep
    for round_no in range(2):
        idx = [i for i in range(n) if keep[i]]
        if len(idx) < 4:
            break
        order = sorted(idx, key=lambda i: ys[i])
        vals = [ys[i] for i in order]
        m = len(vals)
        gaps = sorted(
            ((vals[k + 1] - vals[k], k) for k in range(m - 1)),
            reverse=True,
        )[:5]
        cut_at = None
        for gap, k in gaps:
            lo = vals[:k + 1]
            hi = vals[k + 1:]
            if len(lo) < 2 or len(hi) < 2:
                continue
            if gap < 0.12:
                continue
            med_lo = _median(lo)
            med_hi = _median(hi)
            if med_hi - med_lo < 0.30:
                continue
            spread = max(_mad_sigma(lo), _mad_sigma(hi), 0.01)
            if gap < 1.5 * spread:
                continue
            t_lo = [ts[i] for i in order[:k + 1]]
            t_hi = [ts[i] for i in order[k + 1:]]
            if len(lo) > 0.55 * m:
                # A low side that is most of the readings is usually a
                # baseline under a brief spike, never a floor -- unless
                # it is very tight and far below, which is what a
                # sensor floor looks like when inactive periods
                # dominate the series.  But when the high side sits
                # strictly inside the low side's time range, it is a
                # brief elevation on top of a long baseline: a spike,
                # not a floor.
                inside = min(t_hi) > min(t_lo) and max(t_hi) < max(t_lo)
                if inside:
                    continue
                if not (gap >= 0.5 and med_hi - med_lo >= 0.7
                        and _mad_sigma(lo) <= 0.04):
                    continue
            med_lo_t = _median(t_lo)
            n_before = sum(1 for t in t_hi if t < med_lo_t)
            n_after = sum(1 for t in t_hi if t > med_lo_t)
            surrounded = n_before >= 2 and n_after >= 2
            multi = any(
                lo[j + 1] - lo[j] >= 0.15 and j + 1 >= 3
                and len(lo) - (j + 1) >= 3
                for j in range(len(lo) - 1))
            tiny = len(lo) <= 3
            if surrounded or multi or tiny:
                cut_at = k
                break
            if round_no == 0 and med_hi - med_lo >= 1.0:
                cut_at = k
                break
        if cut_at is None:
            break
        thresh = 0.5 * (vals[cut_at] + vals[cut_at + 1])
        for i in idx:
            if ys[i] <= thresh:
                keep[i] = False
    return keep


def _glitch_mask(ys):
    """True for readings that are isolated glitches.

    A reading counts as a glitch when the medians of its neighbours
    on both sides agree with each other while the reading itself
    stands well apart from them, so points on a real level change
    (where the two sides disagree) are never flagged.  Only short
    runs of flagged readings are dropped; a longer flagged stretch
    is real structure, not a glitch.
    """
    n = len(ys)
    bad = [False] * n
    if n < 5:
        return bad
    for i in range(n):
        left = ys[max(0, i - 4):i]
        right = ys[i + 1:i + 5]
        sides = []
        if left:
            sides.append(_median(left))
        if right:
            sides.append(_median(right))
        if len(sides) < 2:
            # At either end there is nothing on one side to compare
            # against; a lone high reading there is a tail to judge
            # by rule C, not a glitch to delete.
            continue
        if abs(sides[0] - sides[1]) > 0.12:
            continue
        if abs(ys[i] - _median(sides)) > 0.28:
            bad[i] = True
    out = [False] * n
    i = 0
    while i < n:
        if not bad[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and bad[j + 1]:
            j += 1
        if j - i + 1 <= 3:
            for k in range(i, j + 1):
                out[k] = True
        i = j + 1
    return out


def _noise_sigma(ys):
    """Robust per-reading noise from successive differences."""
    if len(ys) < 3:
        return 0.02
    diffs = [ys[i + 1] - ys[i] for i in range(len(ys) - 1)]
    sig = _mad_sigma(diffs) / math.sqrt(2.0)
    return max(0.008, min(0.12, sig))


def _line_fit(ts, ys):
    """Least-squares slope of ys on ts, and its standard error."""
    n = len(ts)
    if n < 3:
        return 0.0, 0.0
    mt = sum(ts) / n
    my = sum(ys) / n
    sxx = sum((t - mt) ** 2 for t in ts)
    if sxx <= 0.0:
        return 0.0, 0.0
    slope = sum((t - mt) * (y - my) for t, y in zip(ts, ys)) / sxx
    resid = [y - (my + slope * (t - mt)) for t, y in zip(ts, ys)]
    var = sum(r * r for r in resid) / max(n - 2, 1)
    return slope, math.sqrt(var / sxx)


def _elevated_run(tc, yc, i, base, delta):
    """Follow an elevated stretch starting near index i.

    Counts the readings above base + delta, tolerating up to two
    in a row at or below it (noise dips on a slow rise).  Returns
    (count, span in days, first elevated value, last elevated value,
    index just past the run).
    """
    n = len(tc)
    cnt = 0
    first_v = None
    last_v = None
    first_i = None
    last_i = None
    low_streak = 0
    j = i
    while j < n:
        if yc[j] > base + delta:
            cnt += 1
            if first_v is None:
                first_v = yc[j]
                first_i = j
            last_v = yc[j]
            last_i = j
            low_streak = 0
        else:
            low_streak += 1
            if low_streak >= 3:
                break
        j += 1
    if cnt == 0:
        return 0, 0.0, 0.0, 0.0, i + 1
    span = tc[last_i] - tc[first_i]
    return cnt, span, first_v, last_v, last_i + 1


def _scan_candidates(tc, yc, base, delta):
    """Indices where a lasting departure may begin.

    A running median of five readings crossing the threshold opens a
    candidate, but a stretch that is too brief (under five elevated
    readings and under three days) or that starts high and fades
    away (a restart transient) is skipped and the scan resumes past
    it, so a real change later in the series can still be found.
    """
    out = []
    n = len(tc)
    i = 0
    while i < n:
        w = yc[i:i + 5]
        if len(w) >= 3 and _median(w) > base + delta:
            cnt, span, first_v, last_v, end_i = _elevated_run(
                tc, yc, i, base, delta)
            brief = cnt < 5 and span < 3.0
            fading = cnt <= 4 and span <= 3.0 and last_v < first_v - delta
            if brief or fading:
                i = max(end_i, i + 1)
                continue
            out.append(i)
            i = max(end_i, i + 1)
        else:
            i += 1
    return out


def _rise_onset(tc, yc, k_on, base, post_t, post_y, slope_floor):
    """Onset of a gradual rise: the kink where the trend turns upward.

    For each candidate start time, the flat level is the median of
    the readings in the 12 days just before it and the rise is a
    line through the readings in the 30 days just after it, anchored
    at that level; the candidate with the smallest squared error
    wins.  Both windows are short on purpose: a slow cycle or a
    wandering baseline barely moves inside one window, so the phase
    it happens to be in cancels out instead of dragging the kink
    early the way a fit over the whole series would.  A candidate
    whose fitted slope is far below the post-onset slope is a quiet
    stretch of baseline, not a kink, and is skipped.
    """
    if k_on == 0:
        return tc[0]
    t_ref = tc[k_on]
    n = len(tc)
    lo = bisect.bisect_left(tc, t_ref - 20.0)
    hi = bisect.bisect_right(tc, t_ref + 45.0)
    if hi - lo < 2:
        return 0.5 * (tc[k_on - 1] + tc[k_on])
    # Prefix sums over the clean series, so each candidate's
    # window statistics cost O(1) instead of a fresh scan.  With
    # tens of thousands of readings the candidate range alone
    # would otherwise make the kink search quadratic.
    ps_t = [0.0]
    ps_t2 = [0.0]
    ps_y = [0.0]
    ps_y2 = [0.0]
    ps_ty = [0.0]
    for t, y in zip(tc, yc):
        ps_t.append(ps_t[-1] + t)
        ps_t2.append(ps_t2[-1] + t * t)
        ps_y.append(ps_y[-1] + y)
        ps_y2.append(ps_y2[-1] + y * y)
        ps_ty.append(ps_ty[-1] + t * y)

    def seg(ps, a, b):
        return ps[b] - ps[a]

    # At most 120 candidate starts, evenly spread over the range:
    # a kink only needs to land within a few days, and a finer
    # grid buys nothing.  Sparse series use every reading.
    if hi - lo > 120:
        step = (hi - lo) / 120.0
        idxs = [lo + int(r * step) for r in range(120)]
        idxs = sorted(set(idxs))
    else:
        idxs = list(range(lo, hi))
    best = None
    for i0 in idxs:
        t0 = tc[i0]
        a = bisect.bisect_left(tc, t0 - 12.0)
        b = bisect.bisect_right(tc, t0 + 30.0)
        m_pre = i0 - a
        m_post = b - i0
        if m_pre < 4 or m_post < 5:
            continue
        # Flat level: median of the pre-window.  A strided sample
        # keeps it exact for ordinary densities and bounded when
        # the window holds thousands of readings.
        if m_pre > 300:
            stride = (m_pre + 299) // 300
            pre_s = yc[a:i0:stride]
        else:
            pre_s = yc[a:i0]
        c = _median(pre_s)
        sy = seg(ps_y, i0, b)
        syy = seg(ps_y2, i0, b)
        st = seg(ps_t, i0, b)
        st2 = seg(ps_t2, i0, b)
        sty = seg(ps_ty, i0, b)
        # u = t - t0; slope of the line through (t0, c).
        su = st - m_post * t0
        suu = st2 - 2.0 * t0 * st + m_post * t0 * t0
        suy_raw = sty - t0 * sy
        suy = suy_raw - c * su
        if suu <= 0.0:
            continue
        s = suy / suu
        if s <= 0.0 or s < slope_floor:
            continue
        sse_pre = seg(ps_y2, a, i0) - 2.0 * c * seg(ps_y, a, i0) \
            + m_pre * c * c
        sse_post = syy - 2.0 * c * sy - 2.0 * s * suy_raw \
            + m_post * c * c + 2.0 * c * s * su + s * s * suu
        sse = sse_pre + sse_post
        if best is None or sse < best[0]:
            best = (sse, t0)
    if best is None:
        return 0.5 * (tc[k_on - 1] + tc[k_on])
    return best[1]


def _evaluate(tc, yc, k, base, delta, sigma):
    """Judge one candidate departure; None when it cannot confirm.

    The departure start is walked back over readings that are already
    half-way up, then the readings on both sides of it must satisfy
    the brief's confirmation counts and spans.  Shape is decided from
    the post-onset group: a level that falls back toward the baseline
    is a spike, a level that keeps climbing is a rise, the rest is a
    step onto a plateau.
    """
    n = len(tc)
    jump = max(0.06, delta)
    j = k
    while (j > 0 and k - j < 8 and yc[j - 1] > base + delta
           and abs(yc[j] - yc[j - 1]) <= jump):
        j -= 1
    k_on = j
    if k_on == 0:
        return None
    onset0 = 0.5 * (tc[k_on - 1] + tc[k_on])
    pre = [(t, y) for t, y in zip(tc, yc) if t < onset0]
    post = [(t, y) for t, y in zip(tc, yc) if t >= onset0]
    if len(pre) < MIN_PRE or len(post) < MIN_POST:
        return None
    if pre[-1][0] - pre[0][0] < MIN_PRE_SPAN:
        return None
    if post[-1][0] - post[0][0] < MIN_POST_SPAN:
        return None
    post_y = [y for _, y in post]
    post_t = [t for t, _ in post]
    m = len(post_y)
    smooth = []
    for a in range(m):
        smooth.append(_median(post_y[max(0, a - 1):a + 2]))
    peak = max(smooth)
    span_post = post_t[-1] - post_t[0]
    end_pts = [y for t, y in zip(post_t, post_y)
               if t >= post_t[-1] - 0.2 * span_post]
    if len(end_pts) < 3:
        end_pts = post_y[-max(3, m // 5):]
    end_level = _median(end_pts)
    elev = [a for a in range(m) if post_y[a] > base + delta]
    elev_span = post_t[elev[-1]] - post_t[elev[0]] if len(elev) >= 2 else 0.0
    if peak > base + delta and len(elev) >= 3 and elev_span >= 1.5:
        if (peak - end_level) >= 0.5 * (peak - base) and \
                peak > base + max(delta, 2.0 * _mad_sigma([y for _, y in pre])):
            # A genuine spike is a lone hump.  When a hump of
            # similar height recurs later, the pattern is a cycle,
            # not a spike, so this candidate is rejected and the
            # scan carries on.
            if not _later_hump(post_t, post_y, base, delta, peak, elev):
                return "spike_recovery", onset0
    cut = m // 5
    slope, se = _line_fit(post_t[cut:], post_y[cut:])
    span = post_t[-1] - post_t[cut] if m - cut >= 2 else 0.0
    pre_scatter = _mad_sigma([y for _, y in pre])
    rising = False
    if slope > 0.0 and slope * span > max(0.08, 3.0 * pre_scatter,
                                          4.0 * se * span):
        rising = True
    if not rising and m >= 9:
        qq = max(3, m // 4)
        mid_level = _median(post_y[m // 3:2 * m // 3])
        end_q = _median(post_y[-qq:])
        if end_q > mid_level + max(0.04, 2.0 * pre_scatter):
            rising = True
    if rising:
        return "sustained_rise", _rise_onset(
            tc, yc, k_on, base, post_t, post_y, 0.3 * slope)
    # A step must settle on a plateau that stays above the baseline
    # to the end.  When the level has fallen back to the baseline
    # (a cycle high, or a spike the hump test already rejected),
    # this candidate is not a step at all: reject it so the scan
    # can carry on to the real departure.
    if end_level <= base + delta:
        return None
    return "step_stable", onset0


def _later_hump(post_t, post_y, base, delta, peak, elev):
    """True when a hump as tall as the spike recurs after it recovers.

    The first elevated run is skipped; beyond it, another sustained
    run whose smoothed peak reaches at least three quarters of this
    spike's height shows the elevation is a repeating pattern.
    """
    m = len(post_y)
    if not elev:
        return False
    # End of the first elevated run: the last elevated index before
    # three in a row fall back to the baseline.
    last = elev[0]
    low = 0
    for a in range(elev[0], m):
        if post_y[a] > base + delta:
            last = a
            low = 0
        else:
            low += 1
            if low >= 3:
                break
    start = last + 1
    if start >= m - 4:
        return False
    bar = base + 0.75 * (peak - base)
    i = start
    while i < m:
        w = post_y[i:i + 5]
        if len(w) >= 3 and _median(w) > base + delta:
            cnt, span, _, _, end_i = _elevated_run(
                post_t, post_y, i, base, delta)
            if cnt >= 3:
                run_peak = max(post_y[i:end_i])
                if run_peak >= bar:
                    return True
            i = max(end_i, i + 1)
        else:
            i += 1
    return False


def _tail_rule(ta, tc, yc, base, delta):
    """Rule C and the no-change fallback, once no change confirmed.

    A trailing run of 2-5 elevated clean readings, less than 7 days
    from the midpoint between the last pre-departure active reading
    and the first elevated tail reading to the last active reading,
    is insufficient_data -- unless it follows a long inactive gap
    (a restart transient), decays back down, or returns to a level
    the series already showed earlier.
    """
    n = len(tc)
    if n == 0:
        return "no_change", None
    r0 = n
    while r0 > 0 and yc[r0 - 1] > base + delta:
        r0 -= 1
    cnt = n - r0
    if 2 <= cnt <= RULE_C_MAX and r0 > 0:
        # A clear departure, not a baseline that merely drifted
        # a hair over the detection threshold at the very end.
        if _median(yc[r0:]) <= base + 1.5 * delta:
            return "no_change", None
        first_tail_t = tc[r0]
        pre_t = None
        for t in ta:
            if t < first_tail_t:
                pre_t = t
            else:
                break
        if pre_t is not None:
            mid = 0.5 * (pre_t + first_tail_t)
            if ta[-1] - mid < RULE_C_DAYS:
                if first_tail_t - pre_t > 7.0:
                    return "no_change", None
                if yc[-1] < yc[r0] - delta:
                    return "no_change", None
                tail_level = _median(yc[r0:])
                for a in range(0, max(0, r0 - 4)):
                    window = yc[a:a + 5]
                    if len(window) >= 3:
                        wmed = _median(window)
                        if wmed > base + delta and abs(wmed - tail_level) <= delta:
                            return "no_change", None
                return "insufficient_data", None
    return "no_change", None


def _classify(ts, vs):
    """Return (label, onset_time or None) for one series."""
    n = len(ts)
    if n == 0:
        return "insufficient_data", None
    ys = [math.log10(v) if v > 0 else -12.0 for v in vs]
    keep = _floor_mask(ts, ys)
    ta = [t for t, k in zip(ts, keep) if k]
    ya = [y for y, k in zip(ys, keep) if k]
    na = len(ta)
    if na < MIN_ACTIVE:
        return "insufficient_data", None
    if ta[-1] - ta[0] < MIN_SPAN:
        return "insufficient_data", None
    bad = _glitch_mask(ya)
    tc = [t for t, b in zip(ta, bad) if not b]
    yc = [y for y, b in zip(ya, bad) if not b]
    if len(tc) < 8:
        return "no_change", None
    sigma = _noise_sigma(yc)
    k0 = min(10, max(5, len(tc) // 4))
    base = _median(yc[:k0])
    delta = max(0.05, 4.0 * sigma / math.sqrt(5.0))
    for k in _scan_candidates(tc, yc, base, delta):
        found = _evaluate(tc, yc, k, base, delta, sigma)
        if found is not None:
            label, onset = found
            if onset is not None:
                onset = min(max(onset, ts[0]), ts[-1])
            return label, onset
    return _tail_rule(ta, tc, yc, base, delta)


def _run_case(data):
    ts = data.get("timestamps", [])
    vs = data.get("values", [])
    pairs = sorted(zip(ts, vs))
    ts = [p[0] for p in pairs]
    vs = [p[1] for p in pairs]
    label, onset = _classify(ts, vs)
    if onset is not None and ts:
        onset = round(float(onset), 4)
        onset = min(max(onset, ts[0]), ts[-1])
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for fn in names:
        stem = fn[:-3]
        try:
            with open(os.path.join(in_dir, fn), "r", encoding="utf-8") as f:
                data = json.load(f)
            ans = _run_case(data)
        except Exception:
            ans = {"label": "insufficient_data", "onset_time": None}
        out_path = os.path.join(out_dir, stem + ".out")
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps(ans) + "\n")
        try:
            os.chmod(out_path, 0o644)
        except OSError:
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())

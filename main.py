#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Pure standard library. Reads one JSON line per .in file in
MAKEFUN_INPUT_DIR (default /input) and writes one JSON line per matching
.out file in MAKEFUN_OUTPUT_DIR (default /output).

Method (all thresholds relative to the series' own robust scale):
  1. log10-transform values (scale-free).
  2. Split off inactive "floor" readings: the largest gap in sorted log
     values, accepted as a floor only when the low side is far below the
     high side (ratio >= 8 across a >= 0.45 dex gap, low level <= 0.5),
     or temporally interleaved with the high side (ratio >= 2.5), or a
     tight low cluster at a low absolute level (ratio >= 3.5). Repeat.
  3. Rules A / B on active readings (glitches count as active).
  4. Flag isolated 1-2 point glitches (median-filter residuals) and
     exclude them from level estimation only.
  5. Median-filter the clean log series; scan every split for the
     largest standardised level departure (thirds-means of the post
     segment vs pre mean). A recovery shape (late level well below the
     post peak) is a spike; a post that keeps rising is a sustained
     rise; a flat post is a step. A quadratic kink fit may move the
     onset much earlier (two-stage rise); the shape is then re-derived
     there, but only when the segment in between actually rises.
  6. Onset: first sustained half-departure crossing near the split
     (step / spike); for a rise, the quadratic kink when the post
     shape is convex/linear, else the first sustained low-fraction
     crossing (which must also be a clear departure from the level
     just before it). A detected change must also satisfy the
     confirmation counts/spans at its onset, else it is not confirmed.
  7. No confirmed change -> rule C tail check -> no_change.
"""
import json
import math
import os
import sys

# ---- tunables (relative, in log10 units) ----
GAP_MIN = 0.15        # min sorted-log gap for a floor split
T_STAT = 6.0          # min standardised departure for a confirmed change
D_MIN = 0.065         # min departure in dex for a confirmed change
D_SIG = 2.5           # departure must also exceed D_SIG * sigma
RISE_MIN = 0.06       # min late-vs-mid post gap (dex) for sustained_rise
RECOVER_FRAC = 0.55   # late departure below this fraction of peak -> spike
SPIKE_MIN_N = 3       # min elevated readings for a spike
SPIKE_MIN_DAYS = 2.0  # min span of elevated readings for a spike


def med(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def mad(a, centre):
    return med([abs(v - centre) for v in a])


def solve(t, v):
    n = len(t)
    x = [math.log10(vv) if vv > 0 else -300.0 for vv in v]

    # ---- 2. floor split (iterative, on index lists) ----
    idx = list(range(n))
    while True:
        vals = sorted(x[i] for i in idx)
        m = len(vals)
        best_gap, best_j = 0.0, -1
        for j in range(m - 1):
            if j + 1 < 2 or m - (j + 1) < 2:
                continue
            g = vals[j + 1] - vals[j]
            if g > best_gap:
                best_gap, best_j = g, j
        if best_j < 0 or best_gap < GAP_MIN:
            break
        thr = 0.5 * (vals[best_j] + vals[best_j + 1])
        low = [i for i in idx if x[i] <= thr]
        high = [i for i in idx if x[i] > thr]
        if len(low) < 2 or len(high) < 2:
            break
        lv = [x[i] for i in low]
        hv = [x[i] for i in high]
        med_low, med_high = med(lv), med(hv)
        ratio = 10.0 ** (med_high - med_low)
        rng_low = max(lv) - min(lv)
        med_low_val = 10.0 ** med_low
        # genuinely interleaved (alternating) low readings: count the
        # low/high switches in time order. A spike or a step has only
        # 1-2 switches; alternating floor readings have many.
        seq = [0 if x[i] <= thr else 1 for i in idx]
        switches = sum(1 for a, b in zip(seq, seq[1:]) if a != b)
        inter = switches >= 6
        is_floor = False
        if ratio >= 8.0 and best_gap >= 0.45 and med_low_val <= 0.5:
            is_floor = True
        elif inter and ratio >= 2.5:
            is_floor = True
        elif ratio >= 2.8 and rng_low <= 0.25 and med_low_val <= 0.35:
            is_floor = True
        if not is_floor:
            break
        idx = high

    # ---- active readings (glitches still count here) ----
    ta = [t[i] for i in idx]
    ya = [x[i] for i in idx]
    na = len(ta)
    if na < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # ---- 4. glitch flagging (isolated excursions vs local median) ----
    resid = [0.0] * na
    for i in range(na):
        lo = i - 3 if i - 3 > 0 else 0
        hi = i + 4 if i + 4 < na else na
        neigh = [ya[j] for j in range(lo, hi) if j != i]
        resid[i] = ya[i] - med(neigh)
    sig_r = 1.4826 * mad(resid, med(resid))
    gthr = max(0.40, 6.0 * sig_r)
    glitch = [abs(r) > gthr for r in resid]
    # The first/last readings have a one-sided local median, so an
    # elevated tail reading looks like a glitch and a real glitch at
    # the edge cannot be told from a departure: never flag the edges.
    for i in range(na):
        if i < 2 or i >= na - 2:
            glitch[i] = False
    # a run of >= 3 flagged points is a regime, not a glitch
    i = 0
    while i < na:
        if glitch[i]:
            j = i
            while j < na and glitch[j]:
                j += 1
            if j - i >= 3:
                for k in range(i, j):
                    glitch[k] = False
            i = j
        else:
            i += 1

    # ---- clean series + median-filter smoothing ----
    clean_to_active = [i for i in range(na) if not glitch[i]]
    tc = [ta[i] for i in clean_to_active]
    yc = [ya[i] for i in clean_to_active]
    nc = len(tc)
    if nc < 13:
        return "no_change", None
    s = [0.0] * nc
    for i in range(nc):
        lo = i - 2 if i - 2 > 0 else 0
        hi = i + 3 if i + 3 < nc else nc
        s[i] = med(yc[lo:hi])
    res = [yc[i] - s[i] for i in range(nc)]
    sig = 1.4826 * mad(res, med(res))
    if sig < 0.02:
        sig = 0.02

    # ---- 5. change-point scan (prefix sums, means of smoothed series) ----
    P = [0.0] * (nc + 1)
    Ps2 = [0.0] * (nc + 1)
    Pt = [0.0] * (nc + 1)
    Ptt = [0.0] * (nc + 1)
    Pty = [0.0] * (nc + 1)
    Pt3 = [0.0] * (nc + 1)
    Pt4 = [0.0] * (nc + 1)
    Pst = [0.0] * (nc + 1)
    Pst2 = [0.0] * (nc + 1)
    for i in range(nc):
        P[i + 1] = P[i] + s[i]
        Ps2[i + 1] = Ps2[i] + s[i] * s[i]
        Pt[i + 1] = Pt[i] + tc[i]
        Ptt[i + 1] = Ptt[i] + tc[i] * tc[i]
        Pty[i + 1] = Pty[i] + tc[i] * s[i]
        Pt3[i + 1] = Pt3[i] + tc[i] ** 3
        Pt4[i + 1] = Pt4[i] + tc[i] ** 4
        Pst[i + 1] = Pst[i] + s[i] * tc[i]
        Pst2[i + 1] = Pst2[i] + s[i] * tc[i] * tc[i]
    t0, t1 = tc[0], tc[-1]
    best = None  # (tstat, k, L0, E, M, L, D)
    for k in range(6, nc - 6):
        if tc[k - 1] - t0 < 10.0 or t1 - tc[k] < 14.0:
            continue
        l0 = P[k] / k
        npost = nc - k
        m1 = k + npost // 3
        m2 = k + 2 * npost // 3
        e = (P[m1] - P[k]) / (m1 - k)
        mm = (P[m2] - P[m1]) / (m2 - m1)
        ll = (P[nc] - P[m2]) / (nc - m2)
        d = (e if e > mm else mm) - l0
        if d <= 0.0:
            continue
        # the departure must start at the split: the first post readings
        # must already be elevated (else the split merely reaches back to
        # satisfy the post-span constraint for a later elevation)
        first3 = sum(s[k:k + 3]) / min(3, nc - k)
        if first3 - l0 < 0.25 * d:
            continue
        se = sig * math.sqrt(1.0 / k + 1.0 / npost)
        tst = d / se if se > 0 else 0.0
        if best is None or tst > best[0]:
            best = (tst, k, l0, e, mm, ll, d)
    if best is not None and best[0] >= T_STAT and best[6] >= max(D_MIN, D_SIG * sig):
        tst, k, l0, e, mm, ll, d = best
        # peak departure (robust): a short spike is diluted in the
        # thirds means, so the recovery test uses the post peak
        post_sorted = sorted(s[k:])
        d_peak = post_sorted[int(0.95 * (nc - k))] - l0
        late_dep = ll - l0
        if late_dep < RECOVER_FRAC * d_peak and d_peak > 0.0:
            # recovery shape: spike candidate, unless the elevation is
            # too brief to be a genuine multi-reading, multi-day spike
            elev = [i for i in range(k, nc) if s[i] > l0 + 0.5 * d_peak]
            pre_hi = sorted(s[:k])[int(0.95 * k)] if k >= 6 else s[0]
            peak = max(s[k:]) if k < nc else l0
            if (len(elev) >= SPIKE_MIN_N
                    and tc[elev[-1]] - tc[elev[0]] >= SPIKE_MIN_DAYS
                    and peak > pre_hi + max(0.08, 2.0 * sig)):
                ei = step50_onset(tc, s, k, l0, d_peak)
                if ei is None and elev:
                    ei = elev[0]
                if ei is not None and confirmed_onset(tc, ei, t0, t1):
                    return "spike_recovery", 0.5 * (tc[ei - 1] + tc[ei])
            # transient: no confirmed change
        else:
            # maybe the onset is much earlier than the scan split
            # (two-stage rise): the quadratic kink may find it, but
            # only trust it when the segment in between rises
            kk, ee, mm2, ll2 = k, e, mm, ll
            _sq, j_quad = quad_kink(tc, s, P, Ps2, Pt, Ptt, Pt3,
                                    Pt4, Pst, Pst2)
            if j_quad is not None and k - j_quad >= 5:
                seg_rise = med(s[j_quad:k]) - med(s[:j_quad])
                if seg_rise > max(0.05, 1.5 * sig):
                    npost = nc - j_quad
                    m1 = j_quad + npost // 3
                    m2 = j_quad + 2 * npost // 3
                    # medians, not prefix-sum means: a noise dip in the
                    # first third would drag a mean down and fake a
                    # strongly concave (slowing) shape
                    ee = med(s[j_quad:m1])
                    mm2 = med(s[m1:m2])
                    ll2 = med(s[m2:])
                    kk = j_quad
            # still rising at the end? late third vs middle third, or
            # the slope over the late post segment
            npost = nc - kk
            a2 = kk + int(0.4 * npost)
            n2 = nc - a2
            late_rise = 0.0
            if n2 >= 3 and tc[-1] > tc[a2]:
                st = Pt[nc] - Pt[a2]
                stt = Ptt[nc] - Ptt[a2]
                sty = Pty[nc] - Pty[a2]
                sy = P[nc] - P[a2]
                den = n2 * stt - st * st
                if den > 0:
                    b = (n2 * sty - st * sy) / den
                    late_rise = b * (tc[-1] - tc[a2])
            if (ll2 - mm2 >= max(RISE_MIN, 2.0 * sig)
                    or late_rise >= max(0.10, 3.0 * sig)):
                # sustained rise: onset by post curvature. A strongly
                # concave (slowing) rise sits above its chord in the
                # middle, so the quadratic kink lands early and the
                # low crossing is the better onset; a log-linear or
                # accelerating rise takes the kink. The curvature test
                # fits a line over the actual times, so a sampling gap
                # cannot fake concavity the way index thirds do.
                npost = nc - kk
                xs = tc[kk:]
                ys = s[kk:]
                mx = sum(xs) / npost
                my = sum(ys) / npost
                sxx = 0.0
                sxy = 0.0
                for x, y in zip(xs, ys):
                    dx = x - mx
                    sxx += dx * dx
                    sxy += dx * (y - my)
                bb = sxy / sxx if sxx > 0 else 0.0
                aa = my - bb * mx
                res = [y - (aa + bb * x) for x, y in zip(xs, ys)]
                c1 = med(res[:npost // 3])
                c2 = med(res[npost // 3:2 * npost // 3])
                c3 = med(res[2 * npost // 3:])
                conc = c2 - 0.5 * (c1 + c3)
                ei = None
                if conc > max(0.05, 2.0 * sig):
                    ei = cross_onset(tc, s, sig, 0.15)
                    if ei is None:
                        ei = j_quad
                else:
                    ei = j_quad
                if ei is None:
                    ei = kk
                if confirmed_onset(tc, ei, t0, t1):
                    return "sustained_rise", 0.5 * (tc[ei - 1] + tc[ei])
                if (j_quad is not None and j_quad != ei
                        and confirmed_onset(tc, j_quad, t0, t1)):
                    return "sustained_rise", 0.5 * (tc[j_quad - 1] + tc[j_quad])
            else:
                # step candidate: guard against a return to an earlier
                # high regime (post level ~= first-segment level, with
                # a lower intermediate pre-onset level)
                l_first = med(s[:6])
                if (abs(l_first - ll2) < max(0.10, 2.0 * sig)
                        and l_first - l0 > max(0.15, 3.0 * sig)):
                    pass  # return, not a step: fall through
                else:
                    # A slow rise whose scan split lands late looks
                    # flat in the post thirds, but the level just before
                    # the split is already elevated and the end is still
                    # rising: that is a rise, not a step.
                    pre_edge = med(s[max(0, k - 4):k]) - l0 if k >= 2 else 0.0
                    end_rise = 0.0
                    if nc - k >= 10:
                        end_rise = med(s[-5:]) - med(s[k:k + 5])
                    if (pre_edge > max(0.04, 1.5 * sig)
                            and end_rise > max(0.03, 1.2 * sig)):
                        ei = line_onset(tc, s, med(s[:6]), k)
                        if ei is not None and confirmed_onset(tc, ei, t0, t1):
                            return "sustained_rise", 0.5 * (tc[ei - 1] + tc[ei])
                    ei = step50_onset(tc, s, k, l0, d)
                    if ei is None:
                        ei = k
                    if confirmed_onset(tc, ei, t0, t1):
                        return "step_stable", 0.5 * (tc[ei - 1] + tc[ei])

    # ---- 7. rule C: clear upward departure only at the very end ----
    res_c = rule_c(tc, yc, s, ta, clean_to_active, sig)
    if res_c:
        return "insufficient_data", None
    return "no_change", None


def confirmed_onset(tc, ei, t0, t1):
    """The brief's confirmation counts/spans at onset index ei:
    >= 6 readings strictly before onset spanning >= 10 days, and
    >= 7 at/after onset spanning >= 14 days."""
    nc = len(tc)
    return (ei >= 6 and tc[ei - 1] - t0 >= 10.0
            and nc - ei >= 7 and t1 - tc[ei] >= 14.0)


def step50_onset(tc, s, k, l0, d):
    """First sustained crossing of half the departure near the split;
    None when none is found in the window."""
    nc = len(tc)
    thr_hi = l0 + 0.5 * d
    thr_lo = l0 + 0.25 * d
    lo = max(0, k - 6)
    hi = min(nc - 1, k + 6)
    for e in range(lo, hi + 1):
        if s[e] > thr_hi:
            nxt = [s[j] for j in range(e + 1, min(nc, e + 4))]
            if nxt and sum(1 for v in nxt if v > thr_lo) >= len(nxt) - 1:
                return e
    return None


def cross_onset(tc, s, sig, frac=0.10):
    """Earliest index where the smoothed series crosses above the early
    baseline by max(frac of the total rise, 2.5 sigma) and stays up:
    the next readings must not return to baseline, so isolated
    pre-onset noise / brief transients do not trigger it. A larger
    frac suits a clearly concave rise whose early baseline wanders."""
    nc = len(tc)
    l_first = med(s[:6])
    tail = s[nc - nc // 10:] if nc >= 10 else s[-1:]
    dtot = med(tail) - l_first
    thr = l_first + max(frac * dtot, 2.5 * sig)
    for e in range(1, nc - 2):
        if s[e] > thr and s[e + 1] > thr and s[e + 2] > thr:
            # clear departure from the level just before it (the early
            # baseline may wander, so a global threshold alone admits
            # early noise crossings)
            local = med(s[max(0, e - 10):e]) if e >= 3 else l_first
            if s[e] <= local + max(0.04, 1.5 * sig):
                continue
            # and the level after the crossing stays above that local
            # level (a brief excursion returns to it)
            w = min(10, nc - e)
            if w >= 4 and med(s[e + 3:e + w]) <= local + 0.01:
                continue
            return e
    return None


def quad_kink(tc, s, P, Ps2, Pt, Pt2, Pt3, Pt4, Pst, Pst2):
    """Best constant-pre + quadratic-post kink by SSE. The post model
    is L0 + a*u + b*u^2 with u = max(0, t - tau); the 3x3 normal
    equations are built from prefix sums, so each candidate costs
    O(1). Coarse grid (every 3rd index) + local refine. For very long
    series the fit runs on a thinned copy (<= 2000 points)."""
    nc = len(tc)
    if nc > 2000:
        f = nc // 2000 + 1
        idx = list(range(0, nc, f))
        tcs = [tc[i] for i in idx]
        ss = [s[i] for i in idx]
        sse, j2 = quad_kink(tcs, ss, _pf(ss), _pf2(ss),
                            * _pf_all(tcs, ss))
        if j2 is None:
            return None, None
        return sse, idx[j2]
    t0, t1 = tc[0], tc[-1]

    def sse_at(j):
        tau = tc[j]
        npost = nc - j
        S1 = Pt[nc] - Pt[j]
        S2 = Pt2[nc] - Pt2[j]
        S3 = Pt3[nc] - Pt3[j]
        S4 = Pt4[nc] - Pt4[j]
        Ss = P[nc] - P[j]
        Sst = Pst[nc] - Pst[j]
        Sst2 = Pst2[nc] - Pst2[j]
        Su = S1 - npost * tau
        Su2 = S2 - 2 * tau * S1 + npost * tau * tau
        Su3 = S3 - 3 * tau * S2 + 3 * tau * tau * S1 - npost * tau ** 3
        Su4 = (S4 - 4 * tau * S3 + 6 * tau * tau * S2
               - 4 * tau ** 3 * S1 + npost * tau ** 4)
        Ssu = Sst - tau * Ss
        Ssu2 = Sst2 - 2 * tau * Sst + tau * tau * Ss
        n = nc
        A = [[float(n), Su, Su2], [Su, Su2, Su3], [Su2, Su3, Su4]]
        b = [P[nc], Ssu, Ssu2]
        det = (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
               - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
               + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
        if abs(det) < 1e-12:
            return None
        sse = Ps2[nc]
        for c in range(3):
            Ac = [row[:] for row in A]
            for r in range(3):
                Ac[r][c] = b[r]
            detc = (Ac[0][0] * (Ac[1][1] * Ac[2][2] - Ac[1][2] * Ac[2][1])
                    - Ac[0][1] * (Ac[1][0] * Ac[2][2] - Ac[1][2] * Ac[2][0])
                    + Ac[0][2] * (Ac[1][0] * Ac[2][1] - Ac[1][1] * Ac[2][0]))
            sse -= detc / det * b[c]
        return sse

    best = None
    for j in range(6, nc - 6, 3):
        if tc[j - 1] - t0 < 10.0 or t1 - tc[j] < 14.0:
            continue
        v = sse_at(j)
        if v is not None and (best is None or v < best[0]):
            best = (v, j)
    if best is None:
        return None, None
    bj = best[1]
    for j in range(max(6, bj - 3), min(nc - 6, bj + 3) + 1):
        if tc[j - 1] - t0 < 10.0 or t1 - tc[j] < 14.0:
            continue
        v = sse_at(j)
        if v is not None and v < best[0]:
            best = (v, j)
    return best[0], best[1]


def _pf(a):
    out = [0.0] * (len(a) + 1)
    for i, v in enumerate(a):
        out[i + 1] = out[i] + v
    return out


def _pf2(a):
    out = [0.0] * (len(a) + 1)
    for i, v in enumerate(a):
        out[i + 1] = out[i] + v * v
    return out


def _pf_all(tc, s):
    Pt = [0.0] * (len(tc) + 1)
    Pt2 = [0.0] * (len(tc) + 1)
    Pt3 = [0.0] * (len(tc) + 1)
    Pt4 = [0.0] * (len(tc) + 1)
    Pst = [0.0] * (len(tc) + 1)
    Pst2 = [0.0] * (len(tc) + 1)
    for i in range(len(tc)):
        Pt[i + 1] = Pt[i] + tc[i]
        Pt2[i + 1] = Pt2[i] + tc[i] * tc[i]
        Pt3[i + 1] = Pt3[i] + tc[i] ** 3
        Pt4[i + 1] = Pt4[i] + tc[i] ** 4
        Pst[i + 1] = Pst[i] + s[i] * tc[i]
        Pst2[i + 1] = Pst2[i] + s[i] * tc[i] * tc[i]
    return Pt, Pt2, Pt3, Pt4, Pst, Pst2


def line_onset(tc, s, l_first, k):
    """Onset of a slow linear rise: least-squares line through the
    value-space smoothed series from k to the end, intersected with
    the early baseline level. Returns the first index at/after the
    intersection, or None if the fit is flat or the intersection
    falls outside [first time, tc[k]]."""
    xs = tc[k:]
    ys = [10.0 ** v for v in s[k:]]
    n = len(xs)
    if n < 5:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = 0.0
    sxy = 0.0
    for x, y in zip(xs, ys):
        dx = x - mx
        sxx += dx * dx
        sxy += dx * (y - my)
    if sxx <= 0.0:
        return None
    b = sxy / sxx
    if b <= 0.0:
        return None
    a = my - b * mx
    t_on = (10.0 ** l_first - a) / b
    if t_on < tc[0] or t_on > tc[k]:
        return None
    for i in range(1, k + 1):
        if tc[i] >= t_on:
            return i
    return k


def rule_c(tc, yc, s, ta, clean_to_active, sig):
    """True when a clear upward departure only at the very end has 2-6
    elevated clean readings and the tail is recent (< 7 days from the
    midpoint between the last pre-departure and first elevated active
    timestamps, using full active timestamps). Elevation is judged on
    raw clean values (the median filter would blur the tail boundary);
    the reading just before the tail is judged by the median of the
    three readings before it, so one noisy point cannot fake a tail."""
    nc = len(tc)
    for m in range(6, 1, -1):  # largest tail first
        if nc - m < 10:
            continue
        base = yc[:nc - m]
        l0b = med(base)
        thr = l0b + max(0.25, 4.0 * sig)
        thr_lo = l0b + max(0.20, 3.5 * sig)
        tail = yc[nc - m:]
        if not all(v > thr_lo for v in tail):
            continue
        if med(s[nc - m:]) <= thr_lo:
            continue  # smoothed tail level is not clearly elevated
        if med(yc[nc - m - 3:nc - m]) > thr:
            continue  # tail is actually longer than m
        # no sustained earlier departure in the base
        run = 0
        blocked = False
        for v in base:
            if v > thr:
                run += 1
                if run >= 5:
                    blocked = True
                    break
            else:
                run = 0
        if blocked:
            continue
        # return to an earlier high regime does not trigger C
        l_first = med(yc[:6])
        if abs(med(tail) - l_first) < max(0.12, 2.0 * sig):
            continue
        # decaying tail looks like a restart transient, not a departure
        if tail[-1] < tail[0] - max(0.15, 2.0 * sig):
            continue
        ea = clean_to_active[nc - m]
        if ea < 1:
            continue
        mid = 0.5 * (ta[ea - 1] + ta[ea])
        if ta[-1] - mid < 7.0:
            return True
    return False


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if not names:
        return 1
    for name in names:
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.read())
        label, onset = solve(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

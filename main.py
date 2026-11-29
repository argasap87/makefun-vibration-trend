#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Hook: inactive-floor-aware dual-detector (log-CUSUM + time-weighted
segment-cost scan) with rule-A/B/C gates and restart-transient rejection.
Stdlib only, deterministic, O(n log n).
"""
import json, math, os, sys

def med(a):
    s = sorted(a); n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])

def mad_sigma(a, m):
    return max(1.4826 * med([abs(x - m) for x in a]), 0.02)

def out(label, onset=None):
    return {"label": label, "onset_time": onset}

def classify(ts, vs):
    n = len(ts)
    z = [math.log(v) for v in vs]
    zs = sorted(z)
    # inactive floor: largest log-gap in the lower 60% of sorted values,
    # only if the gap is wide (>=1.2 log units); else everything is active.
    thr = None
    bg, bi = 0.0, -1
    for i in range(min(n - 1, int(0.6 * n))):
        g = zs[i + 1] - zs[i]
        if g > bg:
            bg, bi = g, i
    if bi >= 0 and bg >= 0.4 and bi < 0.45 * n:
        thr = 0.5 * (zs[bi] + zs[bi + 1])
    A = [(t, zz) for t, zz in zip(ts, z) if thr is None or zz >= thr]
    if len(A) < 15 or (A[-1][0] - A[0][0]) < 14:
        return out("insufficient_data")
    at = [a[0] for a in A]; az = [a[1] for a in A]
    m = len(A)
    # baseline from early segment only
    k = max(6, m // 4)
    m0 = med(az[:k]); sig = mad_sigma(az[:k], m0)
    # drop isolated high glitches (single point, neighbours calm)
    keep = [True] * m
    for i in range(m):
        if az[i] > m0 + 4.5 * sig:
            lo = az[i - 1] < m0 + 2 * sig if i > 0 else True
            hi = az[i + 1] < m0 + 2 * sig if i < m - 1 else True
            if lo and hi:
                keep[i] = False
    B = [(t, zz) for (t, zz), kk in zip(A, keep) if kk]
    bt = [b[0] for b in B]; bz = [b[1] for b in B]
    mb = len(B)
    if mb < 15 or (bt[-1] - bt[0]) < 14:
        return out("insufficient_data")
    # diff-based noise (robust to slow drift)
    diffs = [bz[i + 1] - bz[i] for i in range(mb - 1)]
    sdiff = max(mad_sigma(diffs, med(diffs)) / math.sqrt(2), 0.02) if diffs else 0.02
    # --- log-CUSUM (full array) ---
    S = [0.0] * mb
    s = 0.0
    for i, zz in enumerate(bz):
        s = max(0.0, s + (zz - m0) / sig - 0.5)
        S[i] = s
    # --- time-weighted segment-cost scan (prefix sums) ---
    w = []
    for i in range(mb):
        if i == 0:
            w.append(0.5 * (bt[1] - bt[0]) if mb > 1 else 1.0)
        elif i == mb - 1:
            w.append(0.5 * (bt[-1] - bt[-2]))
        else:
            w.append(0.5 * (bt[i + 1] - bt[i - 1]))
    W = [0.0]; WZ = [0.0]; WZZ = [0.0]
    for wi, zi in zip(w, bz):
        W.append(W[-1] + wi); WZ.append(WZ[-1] + wi * zi); WZZ.append(WZZ[-1] + wi * zi * zi)
    def rss(a, b):  # [a,b)
        ww = W[b] - W[a]
        if ww <= 0:
            return 0.0
        mu = (WZ[b] - WZ[a]) / ww
        return max(0.0, (WZZ[b] - WZZ[a]) - ww * mu * mu)
    tot = rss(0, mb)
    best, bestj = 0.0, -1
    for j in range(6, mb - 6):
        gain = tot - rss(0, j) - rss(j, mb)
        if gain > best:
            best, bestj = gain, j
    # significance: gain must beat diff-noise penalty
    if bestj < 0 or best < 9.0 * sdiff * sdiff * math.log(max(mb, 3)):
        return out("no_change")
    # CUSUM must confirm near the split (within ~12 days)
    j = bestj
    lo = max(0, j - 3); hi = min(mb, j + 11)
    if max(S[lo:hi]) < 4.0:
        return out("no_change")
    # onset: last calm reading (z <= m0+1 sigma) before the trigger
    trig = next((i for i in range(lo, hi) if S[i] >= 4.0), j)
    e = -1
    for i in range(trig - 1, -1, -1):
        if bz[i] <= m0 + sig:
            e = i
            break
    if e >= 0 and e + 1 < mb:
        onset = 0.5 * (bt[e] + bt[e + 1])
    else:
        onset = 0.5 * (bt[j - 1] + bt[j])
    pre_n, post_n = j, mb - j
    pre_span = bt[j - 1] - bt[0]
    post_span = bt[-1] - bt[j]
    if pre_n < 6 or pre_span < 10 or post_n < 7 or post_span < 14:
        # Rule C: 2-5 elevated tail readings, last time - midpoint < 7d
        elev = [i for i in range(j, mb) if bz[i] >= m0 + 2 * sig]
        if 2 <= len(elev) <= 5:
            first_e = bt[elev[0]]
            # last pre-departure ACTIVE timestamp (full set, pre-glitch-removal)
            pre_dep = max(t for t, _ in A if t < first_e) if any(t < first_e for t, _ in A) else bt[j - 1]
            if A[-1][0] - 0.5 * (pre_dep + first_e) < 7:
                return out("insufficient_data")
        return out("no_change")
    post = bz[j:]
    post_t = bt[j:]
    post_med = med(post)
    pre_med = med(bz[:j])
    tail = post[max(0, int(0.6 * len(post))):]
    tail_med = med(tail)
    peak = max(post)
    first_third = med(post[:max(1, len(post) // 3)])
    last_third = med(post[-max(1, len(post) // 3):])
    # spike first: peak then recovery toward pre-onset level
    if peak >= pre_med + max(0.3, 6 * sdiff) and tail_med <= pre_med + 0.4 * max(peak - pre_med, 0) \
            and last_third < first_third:
        return out("spike_recovery", onset)
    # level gate: post must sit clearly above pre-onset level
    if post_med - pre_med < max(0.12, 4 * sdiff):
        return out("no_change")
    # robust weighted slope on post-onset (one trim pass)
    def wslope(tt, zz):
        sw = sum(w[j + i] for i in range(len(tt)))
        mt = sum(w[j + i] * tt[i] for i in range(len(tt))) / sw
        mz = sum(w[j + i] * zz[i] for i in range(len(tt))) / sw
        den = sum(w[j + i] * (tt[i] - mt) ** 2 for i in range(len(tt)))
        if den <= 0:
            return 0.0
        return sum(w[j + i] * (tt[i] - mt) * (zz[i] - mz) for i in range(len(tt))) / den
    slope = wslope(post_t, post)
    # trim outliers vs fitted line, refit once
    mt = sum(post_t) / len(post_t)
    inter = med(post) - slope * mt
    res = [abs(zz - (inter + slope * tt)) for tt, zz in zip(post_t, post)]
    rs = mad_sigma(res, med(res))
    sel = [i for i in range(len(post)) if res[i] <= 3 * rs + 0.05]
    if len(sel) >= 5 and len(sel) < len(post):
        slope = wslope([post_t[i] for i in sel], [post[i] for i in sel])
    # sustained rise: clear positive slope and end above start
    if slope >= 0.008 and last_third - first_third >= 0.25:
        return out("sustained_rise", onset)
    # step: persistent new level, not a return to a pre-onset level
    pre_hi = sorted(bz[:j])[max(0, int(0.75 * j) - 1)]
    if post_med >= pre_hi + 2 * sdiff:
        return out("step_stable", onset)
    return out("no_change")

def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for fn in sorted(os.listdir(ind)):
        if not fn.endswith(".in"):
            continue
        with open(os.path.join(ind, fn), encoding="utf-8") as f:
            d = json.load(f)
        r = classify(d["timestamps"], d["values"])
        with open(os.path.join(outd, fn[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(r) + "\n")

if __name__ == "__main__":
    main()

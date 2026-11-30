import json, os, glob

def med(xs):
    s = sorted(xs); m = len(s)
    return s[m // 2] if m % 2 else 0.5 * (s[m // 2 - 1] + s[m // 2])

def spr(seg):
    sm = [med(seg[max(0, i - 1):i + 2]) for i in range(len(seg))]
    b = med(sm)
    dv = sorted(abs(x - b) for x in sm)
    return b, dv[len(dv) // 2]

def classify(ts, vs):
    n = len(ts)
    # Split off the low inactive floor: the widest multiplicative gap
    # among values below 0.4*q90 separates idling from working readings.
    q90 = sorted(vs)[int(0.9 * (n - 1))]
    low = sorted(v for v in vs if v <= 0.4 * q90)
    cut = None
    if len(low) >= 2:
        g, gi = 1.0, -1
        for i in range(len(low) - 1):
            if low[i] > 0 and low[i + 1] / low[i] > g:
                g, gi = low[i + 1] / low[i], i
        if g >= 1.45:
            cut = low[gi]
    act = [(t, v) for t, v in zip(ts, vs) if cut is None or v > cut]
    ta = [t for t, _ in act]; va = [v for _, v in act]
    na = len(va)
    if na < 15 or ta[-1] - ta[0] < 14:
        return 'insufficient_data', None
    # Baseline level from the opening stretch of active readings.
    b0 = med(va[:max(6, na // 4)])
    # Departure candidates: window medians leaving the band around b0;
    # the band is the larger of a relative margin and the baseline's
    # own neighbour jitter, so restless baselines stay quiet.
    jit = med([abs(va[i + 1] - va[i]) for i in range(min(na, 40) - 1)]) or 0.0
    band = b0 + max(0.12 * b0, 3.0 * jit)
    w = 7
    wm = [med(va[i:i + w]) for i in range(na - w + 1)]
    cands = [i for i, x in enumerate(wm) if x > band]
    if not cands:
        return 'no_change', None
    # Candidate blocks are runs of above-band windows; a block's
    # departure index is its first window start.
    blocks = []
    for i in cands:
        if not blocks or i > blocks[-1][1] + 1:
            blocks.append([i, i])
        else:
            blocks[-1][1] = i
    _, bsp = spr(va[:max(6, na // 2)])
    # Score each candidate block by the path after it; the winner is the
    # LAST block whose post-onset group satisfies the confirmation
    # geometry of the brief (a genuine change holds to the end, while an
    # early excursion that returns to baseline is superseded by the
    # departure that stays). The earliest admissible departure sits at
    # index 6 so the pre-group keeps its own readings.
    best = None
    for s0, _ in blocks:
        if s0 < 6 or na - s0 < 6:
            continue
        post = va[s0:]
        b, _ = spr(va[:s0 + w // 2])
        peak = max(post)
        end = med(va[-7:])
        ok = end > b + max(0.12 * b, 3.0 * bsp) or (end <= 0.8 * peak and end <= 1.5 * b) or peak >= 1.25 * b
        if ok and len(post) >= 7 and ta[-1] - ta[s0] >= 14 and ta[s0 - 1] - ta[0] >= 10:
            best = s0
    if best is None:
        return 'no_change', None
    j = best
    b, _ = spr(va[:j + w // 2])
    post = va[j:]
    peak = max(post)
    end = med(va[-7:])
    span = ta[-1] - ta[j]
    if peak >= 1.3 * b and end <= b + 0.4 * (peak - b):
        # Elevation that fell back: a spike only if the post group can
        # witness the recovery, else it cannot be confirmed.
        if len(post) >= 7 and span >= 14 and peak >= 1.25 * b:
            lab = 'spike_recovery'
        else:
            return 'insufficient_data', None
    elif len(post) < 7 or span < 14:
        return 'insufficient_data', None
    else:
        k = max(1, len(post) // 3)
        l1, l2, l3 = med(post[:k]), med(post[k:2 * k]), med(post[2 * k:])
        lab = 'sustained_rise' if l3 > 1.12 * l2 and l3 > 1.2 * l1 else 'step_stable'
    # Onset: anchor at the highest post-onset reading and walk back to
    # the last reading before the first one standing clear of the level
    # midway between baseline and the first post-onset window (floored
    # relatively, so a weak step's boundary clears its baseline noise).
    # The walk stops at the departure index, so an early noise cluster
    # cannot drag the onset back to the start of the series.
    lo = b + max(0.18 * b, 0.5 * (med(post[:7]) - b))
    k = max(range(j, na), key=lambda i: va[i])
    while k > j and va[k - 1] > lo:
        k -= 1
    onset = ta[k] if k == 0 else 0.5 * (ta[k - 1] + ta[k])
    return lab, onset

def main():
    idir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    odir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    for p in sorted(glob.glob(os.path.join(idir, '*.in'))):
        with open(p) as f:
            d = json.loads(f.readline())
        lab, onset = classify(d['timestamps'], d['values'])
        out = {'label': lab, 'onset_time': onset}
        name = os.path.basename(p)[:-3] + '.out'
        with open(os.path.join(odir, name), 'w') as f:
            f.write(json.dumps(out))

if __name__ == '__main__':
    main()

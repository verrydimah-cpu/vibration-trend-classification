import json
import os
from math import log


def med(a):
    s = sorted(a)
    n = len(s)
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def split_active(t, v):
    n = len(v)
    order = sorted(range(n), key=lambda i: v[i])
    sv = [v[i] for i in order]
    best = -1
    bestr = 1.5
    for i in range(n - 1):
        if sv[i] > 0:
            r = sv[i + 1] / sv[i]
            if r > bestr:
                bestr = r
                best = i
    if best < 0:
        return t, v
    hi = order[best + 1:]
    if len(hi) < max(4, 0.1 * n):
        return t, v
    lo = order[:best + 1]
    lt = [t[i] for i in lo]
    ht = [t[i] for i in hi]
    if max(lt) < min(ht) and len(lo) >= 15 and len(hi) >= 15:
        if max(lt) - min(lt) >= 14 and max(ht) - min(ht) >= 14:
            return t, v
    idx = sorted(hi)
    return [t[i] for i in idx], [v[i] for i in idx]


def noise_s(y):
    if len(y) < 3:
        return 0.05
    d = sorted(abs(y[i + 1] - y[i]) for i in range(len(y) - 1))
    return max(0.01, 1.4826 * d[len(d) // 2] / 1.4142)


def deglitch(t, y, s):
    n = len(y)
    g = max(0.35, 5.0 * s)
    bad = [False] * n
    for i in range(n):
        if i == 0 or i == n - 1:
            a = 1 if i == 0 else n - 2
            b = 2 if i == 0 else n - 3
            if 0 <= b < n and abs(y[a] - y[b]) < 0.5 * g:
                if abs(y[i] - y[a]) > g and abs(y[i] - y[b]) > g:
                    bad[i] = True
            continue
        d1 = y[i] - y[i - 1]
        d2 = y[i] - y[i + 1]
        if abs(d1) > g and abs(d2) > g and (d1 > 0) == (d2 > 0):
            if abs(y[i - 1] - y[i + 1]) < 0.5 * g:
                bad[i] = True
    return ([t[i] for i in range(n) if not bad[i]],
            [y[i] for i in range(n) if not bad[i]])


def run_start(y, k0, b0, thr):
    n = len(y)
    for k in range(max(0, k0 - 12), n - 2):
        if med(y[k:k + 5]) > b0 + thr and med(y[k + 1:k + 6]) > b0 + thr:
            return k
    return None


def is_transient(t, y, k, b0, th):
    n = len(y)
    j = k
    peak = y[k]
    pk = k
    while j < n and (y[j] > b0 + th or (j + 1 < n and y[j + 1] > b0 + th)):
        if y[j] > peak:
            peak = y[j]
            pk = j
        j += 1
    if j - k < 2 or j - k > 8 or t[j - 1] - t[k] > 5.0:
        return False
    excess = peak - b0
    if excess <= 0:
        return False
    last = max(y[j - 2:j]) if j - k >= 2 else y[j - 1]
    decayed = (last - b0) < 0.45 * excess
    early_peak = pk - k <= 1
    back = sum(1 for q in y[j:j + 8] if q <= b0 + 0.5 * th)
    return bool(decayed and early_peak and back >= 4)


def find_candidate(t, y, b0, th, start):
    n = len(y)
    for k in range(start, n - 2):
        if med(y[k:k + 8]) > b0 + th:
            w2 = y[k + 4:k + 12]
            if len(w2) < 3 or med(w2) > b0 + 0.7 * th:
                return k
        if med(y[k:k + 5]) > b0 + 1.6 * th and med(y[k:k + 8]) > b0 + 0.3 * th:
            return k
    return None


def tail_check(t, y, full_t, b0, th, s):
    n = len(y)
    thc = max(0.12, 4.0 * s)
    k = n
    while k > 0 and y[k - 1] > b0 + thc:
        k -= 1
    cnt = n - k
    if 2 <= cnt <= 6 and k >= 6:
        tau = t[k]
        pre_t = max((x for x in full_t if x < tau), default=None)
        if pre_t is not None and full_t[-1] - 0.5 * (pre_t + tau) < 7:
            if max(y[:k]) < b0 + thc + 0.3:
                return "insufficient_data", None
        if cnt <= 5:
            return "insufficient_data", None
    return "no_change", None


def solve(ts, vs):
    t, v = split_active(list(ts), list(vs))
    if len(t) < 15:
        return "insufficient_data", None
    if t[-1] - t[0] < 14:
        return "insufficient_data", None
    full_t = t
    y = [log(x) for x in v]
    t, y = deglitch(t, y, noise_s(y))
    n = len(y)
    if n < 15:
        return "insufficient_data", None
    s = noise_s(y)
    th = max(0.10, 1.35 * s)
    half = 0.5 * (t[0] + t[-1])
    first_half = [y[i] for i in range(n) if t[i] <= half]
    b0 = med(first_half) if len(first_half) >= 6 else med(y[:max(6, n // 2)])
    k = None
    k_lo = None
    start = 4
    tries = 0
    while start < n - 2 and tries < 8:
        tries += 1
        cand = find_candidate(t, y, b0, th, start)
        if cand is None:
            break
        kk = run_start(y, cand, b0, 2.0 * th)
        if kk is None:
            kk = run_start(y, cand, b0, 1.2 * th)
        if kk is None:
            break
        lo = run_start(y, cand, b0, 1.2 * th)
        k_lo_try = lo if lo is not None and lo <= kk else kk
        if k_lo_try >= 8:
            seg = sorted(y[max(0, k_lo_try - 20):k_lo_try])
            b0c = seg[int(0.65 * (len(seg) - 1))]
        elif k_lo_try >= 3:
            b0c = med(y[:k_lo_try])
        else:
            b0c = b0
        if kk < 6 or t[kk - 1] - t[0] < 10:
            start = cand + 1
            continue
        gate_pre = med(y[max(0, kk - 2000):kk])
        gate_ok = med(y[kk:kk + 24]) - gate_pre > max(0.8 * th, 1.0 * s) or \
            med(y[kk:kk + 10]) - gate_pre > max(1.1 * th, 1.9 * s) or \
            med(y[kk:kk + 6]) - gate_pre > max(1.3 * th, 2.2 * s)
        if not gate_ok:
            start = cand + 12
            continue
        if is_transient(t, y, kk, b0c, th):
            start = kk + 2
            continue
        k = kk
        k_lo = k_lo_try
        b0 = b0c
        break
    if k is None:
        return tail_check(t, y, full_t, b0, th, s)
    if (n - k_lo) < 7 or t[-1] - t[k_lo] < 14:
        return tail_check(t, y, full_t, b0, th, s)
    if k > k_lo:
        run = 0
        for i in range(k_lo, k):
            if med(y[i:i + 5]) <= b0 + 0.2 * th:
                run += 1
                if run >= 5:
                    k_lo = k
                    break
            else:
                run = 0
    lo2 = cross_from(y, max(0, k_lo - 6), b0, 1.2 * th)
    hi2 = cross_from(y, max(0, k_lo - 6), b0, 2.0 * th)
    k_on = hi2 if hi2 is not None else k
    post = y[k_lo:]
    post_t = t[k_lo:]
    bs = max(3, len(post) // 12)
    blocks = [med(post[i:i + bs]) for i in range(0, len(post), bs)]
    btimes = [med(post_t[i:i + bs]) for i in range(0, len(post), bs)]
    peak = max(med(post[i:i + 5]) for i in range(len(post) - 4)) if len(post) >= 5 else max(post)
    endm = med(blocks[-3:])
    onset_time = 0.5 * (t[k_on - 1] + t[k_on]) if k_on > 0 else t[k_on]
    pb = blocks.index(max(blocks))
    touches = any(bl <= b0 + 0.5 * th for bl in blocks[pb + 1:])
    med5p = [med(post[i:i + 5]) for i in range(len(post) - 4)]
    im = med5p.index(max(med5p))
    a = im
    while a > 0 and med5p[a - 1] > b0 + 0.8 * th:
        a -= 1
    b = im
    while b < len(med5p) - 1 and med5p[b + 1] > b0 + 0.8 * th:
        b += 1
    dur = post_t[min(b, len(post_t) - 1)] - post_t[a] if med5p else 0.0
    if peak - b0 > th and touches and dur >= 1.5 and (endm - b0) < 0.55 * (peak - b0):
        return "spike_recovery", onset_time
    bb = blocks[1:] if len(blocks) > 4 else blocks
    p3 = max(1, len(bb) // 3)
    first = med(bb[:p3])
    midd = med(bb[p3:2 * p3]) if len(bb) >= 2 * p3 else med(bb[p3:])
    last = med(bb[-p3:])
    rise_amt = part_slope_amt(btimes, blocks)
    rise = (last - midd > 1.1 * th and last - first > 1.1 * th) or \
        (rise_amt > 1.5 * th and last - midd > 0.5 * th and last - first > 0.8 * th)
    if rise:
        est = growth_fit(btimes, blocks, b0, th)
        if est is not None and t[k_lo] - 25 <= est <= onset_time:
            onset_time = est
        return "sustained_rise", onset_time
    return "step_stable", onset_time


def growth_fit(btimes, blocks, b0, th):
    pts = [(btimes[i], blocks[i]) for i in range(len(blocks))
           if b0 + th < blocks[i] < b0 + 3.5 * th][:6]
    if len(pts) < 3:
        return None
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    sl = lin_slope(xs, ys)
    if sl <= 0.003:
        return None
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    return mx + (b0 + 0.3 * th - my) / sl


def cross_from(y, start, b0, thr):
    n = len(y)
    for k in range(start, n - 2):
        if med(y[k:k + 5]) > b0 + thr and med(y[k + 1:k + 6]) > b0 + thr:
            return k
    return None


def part_slope_amt(xs, ys):
    n = len(xs)
    if n < 2:
        return 0.0
    gi = max(range(n - 1), key=lambda i: xs[i + 1] - xs[i])
    if xs[gi + 1] - xs[gi] > 8:
        a = lin_slope(xs[:gi + 1], ys[:gi + 1]) * (xs[gi] - xs[0]) if gi >= 1 else 0.0
        b = lin_slope(xs[gi + 1:], ys[gi + 1:]) * (xs[-1] - xs[gi + 1]) if n - gi >= 3 else 0.0
        return max(a, b)
    return lin_slope(xs, ys) * (xs[-1] - xs[0])


def lin_slope(xs, ys):
    n = len(xs)
    if n < 2:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den <= 0:
        return 0.0
    return sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / den


def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(odir, exist_ok=True)
    for name in sorted(os.listdir(idir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(idir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.readline())
        label, onset = solve(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(odir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()

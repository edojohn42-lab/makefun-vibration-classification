# Vibration trend classification and onset estimation.
# Reads one JSON line {"timestamps": [...], "values": [...]} per .in file and
# writes {"label": ..., "onset_time": ...} per .out file. Log-space throughout:
# floor split for inactive readings, glitch removal, then a two-level scan, a
# three-segment spike scan and a hinge (flat-then-rising) scan compete; the
# winner must satisfy the brief's confirmation counts and spans.
import json, math, os
from bisect import bisect_left

def M(a):
    s = sorted(a); n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2

def F(t, v):
    # Active readings: drop the low inactive cluster at the largest value gap
    # (repeatable), else drop a recurring low operating level that is present
    # across the whole span (never a step's early plateau: that sits at the
    # start only, and a lone high glitch must not become the "upper" cluster).
    idx = list(range(len(v))); strong = False
    for _ in range(2):
        o = sorted((v[i], i) for i in idx); sv = [x[0] for x in o]
        if len(sv) < 2: break
        g, gi = max((sv[i + 1] / sv[i], i) for i in range(len(sv) - 1))
        lo, hi = sv[:gi + 1], sv[gi + 1:]
        if g >= 4 and M(lo) * 6 <= M(hi) and gi + 1 <= 0.6 * len(sv) and len(hi) >= 8:
            idx = sorted(i for _, i in o[gi + 1:]); strong = True
        else: break
    if not strong:
        o = sorted((v[i], i) for i in idx); sv = [x[0] for x in o]
        if len(sv) >= 2:
            g, gi = max((sv[i + 1] / sv[i], i) for i in range(len(sv) - 1))
            lo, hi = sv[:gi + 1], sv[gi + 1:]
            lt = sorted(t[i] for _, i in o[:gi + 1]); sp = t[-1] - t[0]
            if (g >= 1.45 and 0.15 <= (gi + 1) / len(sv) <= 0.6 and M(lo) * 3.8 <= M(hi)
                    and lt and lt[-1] > t[0] + 0.66 * sp and lt[0] < t[0] + 0.34 * sp):
                idx = sorted(i for _, i in o[gi + 1:])
    return idx

def C(t, v):
    y = [math.log(x) for x in v]
    act = F(t, v)
    ta = [t[i] for i in act]; ya = [y[i] for i in act]
    if len(ta) < 15 or ta[-1] - ta[0] < 14:  # rules A and B
        return "insufficient_data", None
    # remove isolated glitches: one reading far from two agreeing neighbours
    tc, yc = [], []
    for j in range(len(ta)):
        if 0 < j < len(ta) - 1 and abs(ya[j] - ya[j - 1]) > 0.9 and abs(ya[j] - ya[j + 1]) > 0.9 \
                and abs(ya[j - 1] - ya[j + 1]) < 0.45:
            continue
        tc.append(ta[j]); yc.append(ya[j])
    m = len(tc)
    P = [0.0] * (m + 1); Q = [0.0] * (m + 1); PT = [0.0] * (m + 1); PTT = [0.0] * (m + 1); PTY = [0.0] * (m + 1)
    for i in range(m):
        P[i + 1] = P[i] + yc[i]; Q[i + 1] = Q[i] + yc[i] * yc[i]
        PT[i + 1] = PT[i] + tc[i]; PTT[i + 1] = PTT[i] + tc[i] * tc[i]; PTY[i + 1] = PTY[i] + tc[i] * yc[i]
    def ss(a, b):
        if b - a < 1: return 0.0
        s = P[b] - P[a]; return (Q[b] - Q[a]) - s * s / (b - a)
    def mn(a, b):
        return (P[b] - P[a]) / (b - a) if b > a else 0.0
    base = ss(0, m)
    cand = list(range(2, m - 1, max(1, m // 300)))
    df = sorted(abs(yc[i + 1] - yc[i]) for i in range(m - 1))
    sig = 1.4826 * df[len(df) // 2] / math.sqrt(2) if df else 0.05
    def confirm(k):
        return k >= 6 and tc[k - 1] - tc[0] >= 10 and m - k >= 7 and tc[-1] - tc[k] >= 14
    def bracket(k):
        return tc[0] if k <= 0 else (tc[-1] if k >= m else (tc[k - 1] + tc[k]) / 2)
    def sigok(k, dl):
        return dl >= max(0.15, 6.25 * sig * math.sqrt(1.0 / max(1, k) + 1.0 / max(1, m - k)))
    # two-level (step) scan
    imp, k, dl = -1, None, 0.0
    for kk in cand:
        im = base - ss(0, kk) - ss(kk, m)
        if im > imp: imp, k, dl = im, kk, mn(kk, m) - mn(0, kk)
    # three-segment spike scan over plausible block widths in days
    sp = None
    for kk in cand:
        if kk < 6 or tc[kk - 1] - tc[0] < 10: continue
        pre = mn(0, kk)
        for w in (1.5, 3, 5, 8, 13, 21):
            j = bisect_left(tc, tc[kk] + w, kk, m)
            if j - kk < 3 or j >= m - 1: continue
            elev = mn(kk, j) - pre; post = mn(j, m) - pre
            if elev < 0.15: continue
            if sum(1 for x in yc[kk:j] if x > pre + 0.5 * elev) < 0.6 * (j - kk): continue
            if post > min(0.28, 0.6 * elev) or post > elev - 0.1: continue
            im = base - ss(0, kk) - ss(kk, j) - ss(j, m)
            if sp is None or im > sp[0]: sp = (im, kk, j, elev)
    # hinge scan (flat, then rising from the pre level), O(1) per split
    hs = []
    for kk in cand:
        if tc[-1] - tc[kk] < 3: break
        L = mn(0, kk); nn = m - kk; t0 = tc[kk]
        st = PT[m] - PT[kk]; stt = PTT[m] - PTT[kk]; sty = PTY[m] - PTY[kk]; sy = P[m] - P[kk]
        num = (sty - t0 * sy) - L * (st - nn * t0)
        den = stt - 2 * t0 * st + nn * t0 * t0
        b = max(0.0, num / den) if den > 0 else 0.0
        s2 = (Q[m] - Q[kk]) - 2 * L * sy - 2 * b * (sty - t0 * sy) + nn * L * L \
            + 2 * L * b * (st - nn * t0) + b * b * den
        hs.append((ss(0, kk) + s2, kk, b))
    imph, kh = -1, None
    if hs:
        smin = min(s for s, _, _ in hs)
        for s, kk, b in hs:
            if s <= smin + max(0.75, 0.02 * base) and b * (tc[-1] - tc[kk]) >= 0.3:
                imph, kh = base - smin, kk
    cand_lab, kk_best, eff = None, None, 0.0
    if sp is not None and sp[0] >= 0.18 * base and sigok(sp[1], sp[3]):
        _, kk, j, elev = sp
        blk = yc[kk:j]; h = max(1, len(blk) // 2)
        # a brief bump right after a long silence that decays is a restart
        # transient, not a spike: skip it and let the other scans decide
        if not (tc[kk] - tc[kk - 1] >= 10 and tc[j - 1] - tc[kk] <= 5 and M(blk[h:]) < M(blk[:h]) - 0.05):
            cand_lab, kk_best, eff = "spike_recovery", kk, elev
    if cand_lab is None and k is not None and imp >= 0.18 * base and sigok(k, dl) and dl >= 0.15:
        post = yc[k:]; rise = False
        if len(post) >= 5:
            pt = tc[k:]; mt = sum(pt) / len(pt); my = sum(post) / len(post)
            sxx = sum((x - mt) ** 2 for x in pt)
            sl = sum((pt[i] - mt) * (post[i] - my) for i in range(len(post))) / sxx if sxx > 0 else 0.0
            ls = sum((post[i] - (my + sl * (pt[i] - mt))) ** 2 for i in range(len(post)))
            if sl * (pt[-1] - pt[0]) >= 0.3 and ls <= 0.65 * sum((x - my) ** 2 for x in post):
                rise = True
        cand_lab, kk_best, eff = ("sustained_rise", k, dl) if rise else ("step_stable", k, dl)
    if cand_lab is None and kh is not None and imph >= 0.3 * base:
        cand_lab, kk_best, eff = "sustained_rise", kh, 1.0
    if cand_lab is not None:
        if cand_lab == "sustained_rise" and kh is not None: kk_best = kh
        if confirm(kk_best):
            return cand_lab, bracket(kk_best)
        if eff >= 0.3 or kk_best >= m - 6:  # clear but unconfirmable: rule C zone
            return "insufficient_data", None
    return "no_change", None

def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(odir, exist_ok=True)
    for name in sorted(os.listdir(idir)):
        if not name.endswith(".in"): continue
        with open(os.path.join(idir, name), encoding="utf-8") as f:
            d = json.loads(f.readline())
        lab, on = C(d["timestamps"], d["values"])
        with open(os.path.join(odir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": lab, "onset_time": on}) + "\n")

if __name__ == "__main__":
    main()

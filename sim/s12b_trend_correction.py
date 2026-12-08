"""Scenario 12b: ageing with an unwrapped timing metric, and a trend-corrected predictor.

tau = in-plane angle between the stale and the fresh position / angular rate (s), so errors beyond a quarter orbit
are not clipped (s12's projection saturates near 900 s).
Trend correction: before deployment the ground segment measures how the loaded set drifts against the fresh sets
of the previous 30 days, fits tau(t) = b t + c t^2 (t < 0) and extrapolates it to t > 0; the tag then evaluates its
loaded set at t + tau_hat(t).  Satellites less than 90 days after launch are reported separately."""
import gzip, json, collections
import numpy as np
from sgp4.api import Satrec
from sgp4 import omm

AGES = (1, 3, 7, 10, 14, 21, 30, 45, 60, 90, 120, 180, 270, 365)
BACK = np.arange(1, 31)
recs = json.load(gzip.open("../data/hawkeye_history/hawkeye_gp_history_2025-06-01_2026-12-07.json.gz"))
by = collections.defaultdict(list); launch = {}
for r in recs:
    s = Satrec(); omm.initialize(s, r)
    by[r["NORAD_CAT_ID"]].append((s.jdsatepoch + s.jdsatepochF, s))
    if r.get("LAUNCH_DATE"):
        y, m, d = map(int, r["LAUNCH_DATE"].split("-"))
        launch[r["NORAD_CAT_ID"]] = 367 * y - (7 * (y + (m + 9) // 12)) // 4 + (275 * m) // 9 + d + 1721013.5
for k in by:
    by[k].sort(key=lambda e: e[0]); launch.setdefault(k, by[k][0][0])


def state(s, jd):
    j0 = np.floor(jd - 0.5) + 0.5
    e, r, v = s.sgp4(j0, jd - j0)
    return (np.array(r), np.array(v)) if e == 0 else (None, None)


def tau(stale, fresh, jd):
    r1, v1 = state(fresh, jd); r0, _ = state(stale, jd)
    if r1 is None or r0 is None:
        return np.nan
    h = np.cross(r1, v1); h /= np.linalg.norm(h)
    ang = np.arctan2(np.cross(r1, r0) @ h, r1 @ r0)
    return ang / (np.linalg.norm(v1) / np.linalg.norm(r1))


rows = []   # (recent, age, tau_raw, tau_corrected)
for k, L in by.items():
    eps = np.array([e for e, _ in L])
    E0 = eps[0] + 30
    while E0 < eps[-1]:
        i0 = min(int(np.searchsorted(eps, E0)), len(L) - 1); e0, s0 = L[i0]
        tb, yb = [], []
        for a in BACK:
            j = int(np.argmin(np.abs(eps - (e0 - a))))
            if abs(eps[j] - (e0 - a)) <= 0.6:
                y = tau(s0, L[j][1], eps[j])
                if np.isfinite(y):
                    tb.append(eps[j] - e0); yb.append(y)
        coef = np.polyfit(tb, yb, 2) if len(tb) >= 8 else None
        for a in AGES:
            j = int(np.argmin(np.abs(eps - (e0 + a))))
            if abs(eps[j] - (e0 + a)) > 1.0:
                continue
            y = tau(s0, L[j][1], eps[j])
            yc = y - np.polyval(coef, eps[j] - e0) if coef is not None else np.nan
            rows.append(((e0 - launch[k]) < 90, a, y, yc))
        E0 += 7
rows = np.array(rows, float)
out = {}
for grp, g in (("mature", 0), ("recent", 1)):
    print(f"--- {grp}: |tau| p50 / p90 / p95 (s), raw SGP4 vs trend-corrected")
    for a in AGES:
        m = (rows[:, 0] == g) & (rows[:, 1] == a) & np.isfinite(rows[:, 3])
        if m.sum() < 5:
            continue
        R = np.percentile(np.abs(rows[m, 2]), [50, 90, 95]); C = np.percentile(np.abs(rows[m, 3]), [50, 90, 95])
        out.setdefault(grp, {})[a] = dict(n=int(m.sum()), raw=R.round(1).tolist(), corrected=C.round(1).tolist())
        print(f"age {a:4d} d n={m.sum():5d}  raw {R[0]:7.1f} {R[1]:7.1f} {R[2]:7.1f}   corrected {C[0]:7.1f} {C[1]:7.1f} {C[2]:7.1f}")
json.dump(out, open("../results/s12b_result.json", "w"), indent=1)

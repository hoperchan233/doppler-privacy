"""Scenario 12: measured ephemeris ageing of HawkEye 360 from Space-Track GP history (2025-06-01 .. 2026-12-07).

For every satellite, an element set loaded at epoch E0 (every 7 days) is propagated with SGP4 to the epoch of
the element set published closest to E0 + a (within 1 day), for ages a up to 540 days.  The fresh set at its own
epoch is the reference (error well below 1 km).  We report the along-track timing error tau = dr . v / |v|^2
(seconds) and the cross-track error, separately for satellites more than 90 days after launch at E0 ('mature')
and younger ones ('recent': orbit raising and formation acquisition)."""
import gzip, json, collections
import numpy as np
from sgp4.api import Satrec
from sgp4 import omm

AGES = (1, 2, 3, 5, 7, 10, 14, 21, 30, 45, 60, 90, 120, 150, 180, 240, 300, 365, 450, 540)
recs = json.load(gzip.open("../data/hawkeye_history/hawkeye_gp_history_2025-06-01_2026-12-07.json.gz"))
by = collections.defaultdict(list)
launch = {}
for r in recs:
    s = Satrec(); omm.initialize(s, r)
    by[r["NORAD_CAT_ID"]].append((s.jdsatepoch + s.jdsatepochF, s))
    if r.get("LAUNCH_DATE"):
        y, m, d = map(int, r["LAUNCH_DATE"].split("-"))
        launch[r["NORAD_CAT_ID"]] = 367 * y - (7 * (y + (m + 9) // 12)) // 4 + (275 * m) // 9 + d + 1721013.5
for k in by:
    by[k].sort(key=lambda e: e[0])
    launch.setdefault(k, by[k][0][0])          # launched inside the history: first element set ~ launch


def state(s, jd):
    e, r, v = s.sgp4(np.floor(jd - 0.5) + 0.5, jd - (np.floor(jd - 0.5) + 0.5))
    return (np.array(r), np.array(v)) if e == 0 else (None, None)


rows = []   # (norad, E0, age, tau_s, cross_km, recent)
for k, L in by.items():
    eps = np.array([e for e, _ in L])
    E0 = eps[0]
    while E0 < eps[-1]:
        i0 = int(np.searchsorted(eps, E0)); i0 = min(i0, len(L) - 1)
        e0, s0 = L[i0]
        for a in AGES:
            j = int(np.argmin(np.abs(eps - (e0 + a))))
            if abs(eps[j] - (e0 + a)) > 1.0:
                continue
            ej, sj = L[j]
            r1, v1 = state(sj, ej); r0, _ = state(s0, ej)
            if r1 is None or r0 is None:
                continue
            dr = r0 - r1; vn = v1 / np.linalg.norm(v1)
            tau = dr @ vn / np.linalg.norm(v1)
            hn = np.cross(r1, v1); hn /= np.linalg.norm(hn)
            rows.append((k, e0, ej - e0, tau, dr @ hn, (e0 - launch[k]) < 90))
        E0 += 7
rows = np.array([(int(k), e, a, t, c, rc) for k, e, a, t, c, rc in rows])
out = {"n_sets": len(recs), "n_sats": len(by), "ages": {}}
print(f"{len(recs)} element sets, {len(by)} satellites, {len(rows)} comparisons")
for grp, sel in (("mature", rows[:, 5] == 0), ("recent", rows[:, 5] == 1)):
    print(f"--- {grp}: |tau| percentiles (s) and |cross-track| p95 (km)")
    for a in AGES:
        m = sel & (np.abs(rows[:, 2] - a) <= 1.0)
        if m.sum() < 5:
            continue
        T = np.abs(rows[m, 3]); X = np.abs(rows[m, 4])
        q = np.percentile(T, [50, 90, 95, 99]).round(1).tolist()
        out["ages"].setdefault(grp, {})[a] = dict(n=int(m.sum()), p50=q[0], p90=q[1], p95=q[2], p99=q[3], max=float(T.max().round(1)),
                                                cross_p95_km=float(np.percentile(X, 95).round(2)))
        print(f"age {a:4d} d  n={m.sum():5d}  p50 {q[0]:8.1f}  p90 {q[1]:8.1f}  p95 {q[2]:8.1f}  p99 {q[3]:8.1f}  max {T.max():9.1f}  cross p95 {np.percentile(X,95):7.2f} km")
np.save("../results/s12_rows.npy", rows)
json.dump(out, open("../results/s12_result.json", "w"), indent=1)

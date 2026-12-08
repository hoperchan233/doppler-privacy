"""Scenario 11: uplink-only tags (no downlink, so no ephemeris refresh after deployment).

The tag stores HawkEye elements at deployment and never updates them.  We evaluate a 21-day window that starts
A days after deployment (element age A..A+21 d).  Truth = OMM.  Legit = fresh Kineis OMM.
- Ageing: along-track timing error tau_i(age) = k_i * age^2, k_i drawn from the quiescent satellites of Chen's
  snapshot (same list as s8); satellites launched < 3 months before deployment (HAWK-15*, 16*) get 3 k.
- Margin policies: 'grow'  M(age) = max(60 s, Q90(|k|) * age^2) at the end of the window (no leak for ~90% of sats);
                   'cap300' the same but never above 300 s (keeps capacity, accepts leaks).
  Recently launched satellites get max(900 s, 3 M).
- Satellites launched after deployment are unknown to the tag: round(4 / yr * (A + 10.5 d)) new 3-satellite
  clusters (observed rate: 4 clusters in 2024, 4 in 2026).  They are never avoided.
- Attacker: as s7/s8 (CAF of the best pair, non-coherent accumulation of the bursts in a W-day window;
  single-satellite energy detection).  W = 1 d stands for an animal that moves beyond the pair's localisation
  accuracy every day, W = 7 / 21 d for an animal that stays put."""
import json
import numpy as np
from orbit import site_ecef, ecef_states, elevation_deg, start_jd
from constellations import legit_omm, hawkeye_omm, formation_clusters

STEP, DAYS, LEG_EL, BUDGET, DRAWS = 20.0, 21, 10.0, 96, 10
GAMMA_L, D_TH, CAF_TH, BT = 10 ** 1.2, 6.0, 10 ** 1.3, 6e4
AGES = (7, 30, 60, 90, 180)
LAUNCH_PER_YEAR = 4
WINDOWS, DGS = (1, 7, 21), (10, 15)
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
rng = np.random.default_rng(111)

_, kin = legit_omm("../data/kineis/kineis_latest_omm.json")
recs = json.load(open("../data/hawkeye/hawkeye360_latest_omm.json"))
hn, hs, _ = hawkeye_omm("../data/hawkeye/hawkeye360_latest_omm.json")
recent = np.array([r["REV_AT_EPOCH"] < 1500 for r in recs])
ks = np.array(json.load(open("../results/s8_result.json"))["assumptions"]["k_s_per_day2"])
Q90 = float(np.quantile(np.abs(ks), 0.9))
jd0 = start_jd(hs)
t = np.arange(0, DAYS * 86400, STEP); day = (t // 86400).astype(int)
rek, _ = ecef_states(kin, jd0, t)
reh, _ = ecef_states(hs, jd0, t)


def dilate1(v, m):
    k = int(round(m / STEP)); out = v.copy()
    for s in range(1, k + 1):
        out[s:] |= v[:-s]; out[:-s] |= v[s:]
    return out


def runs_gap(allowed):
    idx = np.flatnonzero(allowed)
    if idx.size < 2:
        return float(DAYS * 24)
    return float(max(np.diff(idx).max(), idx[0] + len(allowed) - idx[-1]) * STEP / 3600)


out = {"assumptions": dict(ages_d=AGES, k_s_per_day2=ks.tolist(), q90_abs_k=Q90, launch_per_year=LAUNCH_PER_YEAR,
                           windows_d=WINDOWS, dGs=DGS), "sites": {}}
for A in AGES:
    age = A + t / 86400
    pred = np.empty_like(reh)
    for i in range(len(hs)):
        k = ks[rng.integers(len(ks))] * (3 if recent[i] else 1)
        r2, _ = ecef_states([hs[i]], jd0, t + k * age ** 2)
        pred[i] = np.nan_to_num(r2[0], nan=0.0)
    n_new = int(round(LAUNCH_PER_YEAR * (A + DAYS / 2) / 365))
    if n_new:
        newc, _ = formation_clusters(n_new, jd0, np.random.default_rng(500 + A))
        ren, _ = ecef_states(newc, jd0, t)
        truth = np.concatenate([np.nan_to_num(reh, nan=0.0), np.nan_to_num(ren, nan=0.0)])
    else:
        truth = np.nan_to_num(reh, nan=0.0)
    m_grow = max(60.0, Q90 * (A + DAYS) ** 2)
    for name, la, lo in SITES:
        x = site_ecef(la, lo)
        elk = elevation_deg(np.nan_to_num(rek, nan=0.0), x)
        rk = np.where(elk >= LEG_EL, np.linalg.norm(rek - x, axis=-1), np.inf)
        RL = rk.min(0); lv = np.isfinite(RL)
        ev_true = elevation_deg(truth, x) >= 0
        ev_pred0 = elevation_deg(pred, x) >= 0
        r_e = np.linalg.norm(truth - x, axis=-1)
        rho_dg, ds_dg = {}, {}
        for dG in DGS:
            g = 10 ** (dG / 10)
            with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                SE = np.nan_to_num(np.where(ev_true, GAMMA_L / BT * (RL[None] / r_e) ** 2 * g, 0.0), posinf=0.0)
            srt = np.sort(SE, 0); a, b = srt[-1], srt[-2]
            rho_dg[dG] = BT * a * b / (1 + a + b); ds_dg[dG] = np.sqrt(BT) * SE
        for pol, M in (("grow", m_grow), ("cap300", min(m_grow, 300.0))):
            Mn = max(900.0, 3 * M)
            evp = np.stack([dilate1(ev_pred0[i], Mn if recent[i] else M) for i in range(len(hs))])
            allowed = lv & (evp.sum(0) < 2)
            leak = allowed & (ev_true.sum(0) >= 2)
            res = dict(age_d=A, margin_s=M, margin_recent_s=Mn, unknown_clusters=n_new,
                       allowed_min_per_day=float(allowed.sum() * STEP / 60 / DAYS),
                       max_gap_h=runs_gap(allowed),
                       leak_frac_of_allowed=float(leak.sum() / max(allowed.sum(), 1)), acc={})
            for dG in DGS:
                rho, dsing = rho_dg[dG], ds_dg[dG]
                for W in WINDOWS:
                    loc, det = [], []
                    for start in range(0, DAYS - W + 1, W):
                        for _ in range(DRAWS):
                            kk = []
                            for dd in range(start, start + W):
                                ii = np.flatnonzero(allowed & (day == dd))
                                if ii.size:
                                    kk.append(rng.choice(ii, min(BUDGET, ii.size), replace=False))
                            kk = np.concatenate(kk) if kk else np.zeros(0, int)
                            loc.append(np.sqrt((rho[kk] ** 2).sum()) >= CAF_TH)
                            det.append(kk.size > 0 and np.sqrt((dsing[:, kk] ** 2).sum(1)).max() >= D_TH)
                    res["acc"][f"dG{dG}_W{W}d"] = dict(pair_locate=float(np.mean(loc)), single_detect=float(np.mean(det)))
            out["sites"].setdefault(name, {})[f"A{A}_{pol}"] = res
            print(f"{name:11s} age {A:3d} d {pol:6s} M={M:6.0f}s new={n_new} allowed {res['allowed_min_per_day']:4.0f} min/d "
                  f"gap {res['max_gap_h']:5.1f} h leak {res['leak_frac_of_allowed']*100:5.2f}% | "
                  + " ".join(f"{k}:{v['pair_locate']*100:.0f}%" for k, v in res["acc"].items()), flush=True)
            if pol == "grow" and m_grow <= 300:
                out["sites"][name][f"A{A}_cap300"] = res
                break
json.dump(out, open("../results/s11_result.json", "w"), indent=1)

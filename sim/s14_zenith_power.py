"""Scenario 14: uplink-only design that needs no eavesdropper ephemeris.

The tag transmits only while a legit (Kineis) satellite is above elevation E_min and sets its power for that
satellite (legit SNR after despreading 12 dB).  Every eavesdropper is at least its own altitude away, so its
advantage over the legit link is bounded by geometry.  Truth = real HawkEye element sets (Space-Track history),
evaluated in 7-day windows starting every 30 days from 2025-07-01 (all satellites known or not).
Attacker: best pair, CAF with power control, non-coherent accumulation of the bursts inside a window of
1 burst / 1 h / 6 h / 1 day (the animal must stay within the pair's resolution for that long).
Budget: 96 bursts/day spread over the allowed time."""
import gzip, json, collections, math
import numpy as np
from sgp4.api import Satrec
from sgp4 import omm
from orbit import site_ecef, ecef_states, elevation_deg
from constellations import legit_omm

STEP, WDAYS, BUDGET, DRAWS = 30.0, 7, 96, 20
GAMMA_L, CAF_TH, BT = 10 ** 1.2, 10 ** 1.3, 6e4
EMINS = (10, 30, 50, 70)
ACC = (("1burst", 0), ("1h", 3600), ("6h", 6 * 3600), ("1d", 86400))
DGS = (10, 15)
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
rng = np.random.default_rng(7)

recs = json.load(gzip.open("../data/hawkeye_history/hawkeye_gp_history_2025-06-01_2026-12-07.json.gz"))
by = collections.defaultdict(list)
for r in recs:
    s = Satrec(); omm.initialize(s, r); by[r["NORAD_CAT_ID"]].append((s.jdsatepoch + s.jdsatepochF, s))
ids = sorted(by, key=int)
EPS = {k: np.array(sorted(e for e, _ in by[k])) for k in ids}
for k in ids: by[k].sort(key=lambda e: e[0])
_, kin = legit_omm("../data/kineis/kineis_latest_omm.json")
jd_k0 = math.floor(max(s.jdsatepoch + s.jdsatepochF for s in kin) - 0.5) + 1.5
t = np.arange(0, WDAYS * 86400, STEP); day = (t // 86400).astype(int)
rek, _ = ecef_states(kin, jd_k0, t); rek = np.nan_to_num(rek, nan=0.0)

out = {}
for j in range(17):
    jw = 2460857.5 + 30 * j
    TR = []
    for k in ids:
        rr = np.zeros((len(t), 3)); ok = False
        for dd in range(WDAYS):
            jj = int(np.argmin(np.abs(EPS[k] - (jw + dd + 0.5))))
            if abs(EPS[k][jj] - (jw + dd + 0.5)) > 2: continue
            m = day == dd
            r1, _ = ecef_states([by[k][jj][1]], jw, t[m]); rr[m] = np.nan_to_num(r1[0], nan=0.0); ok = True
        if ok: TR.append(rr)
    TR = np.stack(TR)
    for name, la, lo in SITES:
        x = site_ecef(la, lo)
        elk = elevation_deg(rek, x)
        ev = elevation_deg(TR, x) >= 0
        r_e = np.linalg.norm(TR - x, axis=-1)
        for E in EMINS:
            rk = np.where(elk >= E, np.linalg.norm(rek - x, axis=-1), np.inf)
            RL = rk.min(0); allowed = np.isfinite(RL)
            res = out.setdefault(name, {}).setdefault(str(E), {"allowed": [], "maxgap_h": []})
            res["allowed"].append(float(allowed.sum() * STEP / 60 / WDAYS))
            idx = np.flatnonzero(allowed)
            res["maxgap_h"].append(float(np.diff(idx).max() * STEP / 3600) if idx.size > 1 else 168.0)
            for dG in DGS:
                g = 10 ** (dG / 10)
                with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                    SE = np.nan_to_num(np.where(ev, GAMMA_L / BT * (RL[None] / r_e) ** 2 * g, 0.0), posinf=0.0)
                srt = np.sort(SE, 0); a, b = srt[-1], srt[-2]; rho = BT * a * b / (1 + a + b)
                for lab, Wsec in ACC:
                    hits = []
                    for _ in range(DRAWS):
                        kk = []
                        for dd in range(WDAYS):
                            ii = np.flatnonzero(allowed & (day == dd))
                            if ii.size: kk.append(np.sort(rng.choice(ii, min(BUDGET, ii.size), replace=False)))
                        kk = np.concatenate(kk) if kk else np.zeros(0, int)
                        # per day: does any accumulation window reach the threshold?
                        for dd in range(WDAYS):
                            kd = kk[day[kk] == dd]
                            if lab == "1burst":
                                hits.append(bool((rho[kd] >= CAF_TH).any()))
                            else:
                                tt = t[kd]; best = 0.0
                                for i0 in range(len(kd)):
                                    sel = kd[(tt >= tt[i0]) & (tt < tt[i0] + Wsec)]
                                    best = max(best, np.sqrt((rho[sel] ** 2).sum()))
                                hits.append(best >= CAF_TH)
                    res.setdefault(f"dG{dG}_{lab}", []).append(float(np.mean(hits)))
for name in out:
    for E in out[name]:
        r = out[name][E]
        print(f"{name:11s} Emin {E:>2s} deg  allowed {np.median(r['allowed']):5.0f} min/d  max gap {np.median(r['maxgap_h']):4.1f} h | per-day fix prob: "
              + " ".join(f"{k}:{np.mean(v)*100:.1f}%" for k, v in r.items() if k.startswith("dG")))
json.dump(out, open("../results/s14_result.json", "w"), indent=1)

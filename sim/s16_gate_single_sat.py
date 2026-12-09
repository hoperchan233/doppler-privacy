"""Scenario 16: does an elevation gate with power control stop single-satellite Doppler localisation?

Baseline 'elevation gate': the tag transmits only while a Kineis satellite is above E_min, with power set for that
link (legit SNR 12 dB after processing).  No pre-compensation.  Truth: real HawkEye element sets (history).
A single HawkEye satellite can localise the tag from one pass if it measures the Doppler of at least 3 bursts
in that pass (Argos needs 2-4 messages per pass):
 - narrowband waveform (Argos/Kineis-like, no spreading): burst SNR = 12 dB * (R_L / r_e)^2 * G, needs >= 10 dB;
 - keyed DSSS (code unknown): squaring-based frequency estimate, SNR ~ BT * a^2 with a the per-chip SNR,
   needs >= 13 dB (same threshold as the pair CAF).
Reported: fraction of days on which at least one HawkEye satellite gets such a pass (true-position fix).
For comparison, Mode A of our scheme gives a single satellite only the spoofed position (Proposition 1)."""
import gzip, json, collections, math
import numpy as np
from sgp4.api import Satrec
from sgp4 import omm
from orbit import site_ecef, ecef_states, elevation_deg
from constellations import legit_omm

STEP, WDAYS, BUDGET, DRAWS = 30.0, 7, 96, 10
GAMMA_L, BT = 10 ** 1.2, 6e4
TH_NB, TH_SS = 10 ** 1.0, 10 ** 1.3
EMINS = (30, 50, 70)
DGS = (0, 10, 15)
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
rng = np.random.default_rng(16)
recs = json.load(gzip.open("../data/hawkeye_history/hawkeye_gp_history_2025-06-01_2026-12-07.json.gz"))
by = collections.defaultdict(list)
for r in recs:
    s = Satrec(); omm.initialize(s, r); by[r["NORAD_CAT_ID"]].append((s.jdsatepoch + s.jdsatepochF, s))
ids = sorted(by, key=int)
for k in ids: by[k].sort(key=lambda e: e[0])
EPS = {k: np.array([e for e, _ in by[k]]) for k in ids}
_, kin = legit_omm("../data/kineis/kineis_latest_omm.json")
jd_k0 = math.floor(max(s.jdsatepoch + s.jdsatepochF for s in kin) - 0.5) + 1.5
t = np.arange(0, WDAYS * 86400, STEP); day = (t // 86400).astype(int)
rek, _ = ecef_states(kin, jd_k0, t); rek = np.nan_to_num(rek, nan=0.0)


def pass_ids(v):
    """Label contiguous visibility intervals of one satellite (0 = not visible)."""
    lab = np.zeros(v.size, int); c = 0; prev = False
    for i, x in enumerate(v):
        if x and not prev: c += 1
        if x: lab[i] = c
        prev = x
    return lab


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
        elk = elevation_deg(rek, x); rngk = np.linalg.norm(rek - x, axis=-1)
        ev = elevation_deg(TR, x) >= 0
        r_e = np.linalg.norm(TR - x, axis=-1)
        labs = np.stack([pass_ids(ev[i]) for i in range(len(TR))])
        for E in ("none",) + EMINS:
            RL = np.where(elk >= (10 if E == "none" else E), rngk, np.inf).min(0)
            allowed = np.isfinite(RL)
            for dG in DGS:
                g = 10 ** (dG / 10)
                with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                    snr_nb = np.nan_to_num(np.where(ev, GAMMA_L * (np.where(allowed, RL, 0)[None] / r_e) ** 2 * g, 0.0), posinf=0.0)
                a = snr_nb / BT
                ok_nb = snr_nb >= TH_NB
                ok_ss = BT * a ** 2 >= TH_SS
                for wf, okm in (("narrowband", ok_nb), ("dsss", ok_ss)):
                    hits = []
                    for _ in range(DRAWS):
                        for dd in range(WDAYS):
                            ii = np.flatnonzero(allowed & (day == dd))
                            if not ii.size: hits.append(False); continue
                            kk = rng.choice(ii, min(BUDGET, ii.size), replace=False)
                            hit = False
                            for s in range(len(TR)):
                                good = kk[okm[s, kk]]
                                if good.size >= 3:
                                    cnt = np.bincount(labs[s, good])
                                    if cnt[1:].size and cnt[1:].max() >= 3:
                                        hit = True; break
                            hits.append(hit)
                    out.setdefault(name, {}).setdefault(f"E{E}_{wf}_dG{dG}", []).append(float(np.mean(hits)))
for name in out:
    print(f"== {name}: fraction of days with a single-satellite true-position fix")
    for key, v in out[name].items():
        print(f"  {key:22s} {np.mean(v)*100:5.1f}%")
json.dump(out, open("../results/s16_result.json", "w"), indent=1)

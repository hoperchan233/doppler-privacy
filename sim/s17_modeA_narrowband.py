"""Scenario 17 (built on s15): our Mode A alone with a narrowband (Argos/Kineis-like) waveform.
Scenario 15 docstring follows.
 hybrid operation vs ephemeris refresh interval (e.g. a UAV or ground gateway broadcasting
authenticated elements every R days), replayed on the real HawkEye 360 history.

Mode A (eavesdropper-aware scheduling): Kineis >= 10 deg and fewer than two HawkEye satellites can possibly be in
view given the measured p99 timing/cross-track error at the current element age (s12); power for the link.
Mode B (elevation gate): Kineis >= E_MIN, power capped for that link; used whenever Mode A does not allow.
The tag transmits in A or B.  Mode A is used only while the elements are at most A_MAX days old, because
satellites launched after the last refresh are unknown to the tag (the first run without this rule leaked there).  R = inf: no refresh after deployment (A ages out, only B remains).
Refresh phase is uniform: the window starts phi ~ U[0, R) days after the last refresh.
Truth: element sets actually published (all satellites, including those launched later).
Attacker: best pair, CAF with power control, accumulation over one day (W = 1 d, animal moving)."""
import gzip, json, collections, math
import numpy as np
from sgp4.api import Satrec
from sgp4 import omm
from orbit import site_ecef, ecef_states, elevation_deg
from constellations import legit_omm

STEP, WDAYS, BUDGET, DRAWS = 30.0, 7, 96, 10
GAMMA_L, CAF_TH, BT = 10 ** 1.2, 10 ** 1.3, 6e4
E_MINS = (30.0, 50.0)
A_MAX = 14.0      # Mode A only while the elements are at most this old (later launches are unknown to the tag)
RS = (3, 7, 14, 30, None)
NEVER_AGE = 90
DGS = (10, 15)
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
WE = 7.2921150e-5
rng = np.random.default_rng(15)

recs = json.load(gzip.open("../data/hawkeye_history/hawkeye_gp_history_2025-06-01_2026-12-07.json.gz"))
by = collections.defaultdict(list); launch = {}
for r in recs:
    s = Satrec(); omm.initialize(s, r)
    by[r["NORAD_CAT_ID"]].append((s.jdsatepoch + s.jdsatepochF, s))
    if r.get("LAUNCH_DATE"):
        y, m, d = map(int, r["LAUNCH_DATE"].split("-"))
        launch[r["NORAD_CAT_ID"]] = 367 * y - (7 * (y + (m + 9) // 12)) // 4 + (275 * m) // 9 + d + 1721013.5
ids = sorted(by, key=int)
for k in ids:
    by[k].sort(key=lambda e: e[0]); launch.setdefault(k, by[k][0][0])
EPS = {k: np.array([e for e, _ in by[k]]) for k in ids}
last_jd = max(EPS[k][-1] for k in ids)
rows = np.load("../results/s12_rows.npy")
AG = np.array([1, 2, 3, 5, 7, 10, 14, 21, 30, 45, 60, 90, 120, 150, 180, 240, 300, 365, 450, 540])
def p99_table(col, g):
    out = []
    for a in AG:
        m = (rows[:, 5] == g) & (np.abs(rows[:, 2] - a) <= 1)
        out.append(np.percentile(np.abs(rows[m, col]), 99) if m.sum() >= 5 else np.nan)
    out = np.array(out); good = np.isfinite(out)
    return lambda age: float(np.interp(age, np.r_[0, AG[good]], np.r_[0, np.maximum.accumulate(out[good])]))
U_tab = {g: p99_table(3, g) for g in (0, 1)}
X_tab = {g: p99_table(4, g) for g in (0, 1)}

_, kin = legit_omm("../data/kineis/kineis_latest_omm.json")
jd_k0 = math.floor(max(s.jdsatepoch + s.jdsatepochF for s in kin) - 0.5) + 1.5
t = np.arange(0, WDAYS * 86400, STEP); day = (t // 86400).astype(int)
rek, _ = ecef_states(kin, jd_k0, t); rek = np.nan_to_num(rek, nan=0.0)


def possible(rp, vp, x, U, eps_km):
    r = np.linalg.norm(rp, axis=-1)
    vin = vp + np.cross(np.array([0, 0, WE]), rp)
    h = np.cross(rp, vin); h /= np.linalg.norm(h, axis=-1, keepdims=True)
    p = rp / r[:, None]; q = np.cross(h, p); xs = x / np.linalg.norm(x)
    A, B = p @ xs, q @ xs
    R, phi = np.hypot(A, B), np.arctan2(B, A)
    alpha = np.minimum(np.pi, np.linalg.norm(vin, axis=-1) / r * U)
    maxdot = R * np.cos(np.maximum(0.0, np.abs(phi) - alpha))
    lam = np.arccos(np.clip(np.linalg.norm(x) / r, -1, 1)) + eps_km / 6371.0
    return np.arccos(np.clip(maxdot, -1, 1)) <= lam


def loaded(jd_load):
    """Element sets the tag holds after a refresh at jd_load: latest set <= jd_load per existing satellite."""
    out = []
    for k in ids:
        i0 = int(np.searchsorted(EPS[k], jd_load, side="right")) - 1
        if i0 >= 0 and jd_load - EPS[k][i0] <= 3:
            out.append((k, by[k][i0][0], by[k][i0][1]))
    return out



RS17 = (7, 14)
TH_NB = 10 ** 1.0
res_all = {}
def pass_ids(v):
    lab = np.zeros(v.size, int); c = 0; prev = False
    for i, x in enumerate(v):
        if x and not prev: c += 1
        if x: lab[i] = c
        prev = x
    return lab
for j in range(17):
    jw = 2460857.5 + 30 * j
    if jw + WDAYS > last_jd - 0.5:
        break
    TR, TRk = [], []
    for k in ids:
        if launch[k] > jw + WDAYS: continue
        rr = np.zeros((len(t), 3)); ok = False
        for dd in range(WDAYS):
            jj = int(np.argmin(np.abs(EPS[k] - (jw + dd + 0.5))))
            if abs(EPS[k][jj] - (jw + dd + 0.5)) > 2: continue
            m = day == dd
            r1, _ = ecef_states([by[k][jj][1]], jw, t[m]); rr[m] = np.nan_to_num(r1[0], nan=0.0); ok = True
        if ok: TR.append(rr); TRk.append(k)
    TR = np.stack(TR)
    for R in RS17:
        phi = rng.uniform(0, R); r0 = jw - phi
        refs = [r0 + R * n for n in range(int(np.ceil((WDAYS + phi) / R)) + 1) if r0 + R * n < jw + WDAYS]
        seg = []
        for n, rf in enumerate(refs):
            nxt = refs[n + 1] if n + 1 < len(refs) else jw + WDAYS
            m = (jw + t / 86400 >= rf) & (jw + t / 86400 < nxt)
            if not m.any(): continue
            L = loaded(rf)
            rp, vp = ecef_states([s for _, _, s in L], jw, t[m]); rp = np.nan_to_num(rp, nan=1.0); vp = np.nan_to_num(vp, nan=1.0)
            age_end = nxt - np.array([e for _, e, _ in L])
            g = [int(rf - launch[k] < 90) for k, _, _ in L]
            U = [U_tab[gi](a) if U_tab[gi](a) <= 800 else 1e6 for gi, a in zip(g, age_end)]
            X = [X_tab[gi](a) for gi, a in zip(g, age_end)]
            seg.append((m, rp, vp, U, X, set(k for k, _, _ in L)))
        for name, la, lo in SITES:
            x = site_ecef(la, lo)
            elk = elevation_deg(rek, x); rngk = np.linalg.norm(rek - x, axis=-1)
            RA = np.where(elk >= 10, rngk, np.inf).min(0)
            okA = np.zeros(len(t), bool); unknown = np.zeros((len(TR), len(t)), bool)
            ev = elevation_deg(TR, x) >= 0
            for m, rp, vp, U, X, known in seg:
                cnt = np.zeros(m.sum(), int)
                for i in range(len(U)):
                    cnt += possible(rp[i], vp[i], x, U[i], X[i])
                okA[m] = cnt < 2
                for si, k in enumerate(TRk):
                    if k not in known: unknown[si, m] = ev[si, m]
            A_ = np.isfinite(RA) & okA
            r_e = np.linalg.norm(TR - x, axis=-1)
            snr = np.nan_to_num(np.where(ev, GAMMA_L * (np.where(A_, RA, 0)[None] / r_e) ** 2, 0.0), posinf=0.0)
            labs = np.stack([pass_ids(ev[i]) for i in range(len(TR))])
            for dG in (10, 15):
                gg = 10 ** (dG / 10)
                good = (snr * gg >= TH_NB)
                pair_ok = (good.sum(0) >= 2)
                knownmask = ~np.array([[False]*len(t) if True else None for _ in range(1)])
                kn = np.ones((len(TR), len(t)), bool)
                for m, rp, vp, U, X, known in seg:
                    for si, k in enumerate(TRk):
                        if k not in known: kn[si, m] = False
                pair_known = ((good & kn).sum(0) >= 2)
                pair_days, single_days, pk_days = [], [], []
                for _ in range(DRAWS):
                    for dd in range(WDAYS):
                        ii = np.flatnonzero(A_ & (day == dd))
                        if not ii.size: pair_days.append(False); single_days.append(False); pk_days.append(False); continue
                        kk = rng.choice(ii, min(BUDGET, ii.size), replace=False)
                        pair_days.append(bool(pair_ok[kk].any())); pk_days.append(bool(pair_known[kk].any()))
                        hit = False
                        for si in range(len(TR)):
                            gk = kk[good[si, kk] & unknown[si, kk]]
                            if gk.size >= 3 and np.bincount(labs[si, gk])[1:].max(initial=0) >= 3:
                                hit = True; break
                        single_days.append(hit)
                res_all.setdefault(name, {}).setdefault(f"R{R}_dG{dG}", []).append(
                    dict(modeA=float(A_.sum() * STEP / 60 / WDAYS), pair=float(np.mean(pair_days)), pair_known_only=float(np.mean(pk_days)), single_unknown=float(np.mean(single_days))))
for name in res_all:
    for key, L in res_all[name].items():
        print(f"{name:11s} {key:9s} mode A {np.median([r['modeA'] for r in L]):4.0f} min/d  narrowband pair fix/day {np.mean([r['pair'] for r in L])*100:4.1f}% (known sats only {np.mean([r['pair_known_only'] for r in L])*100:4.1f}%)  "
              f"single fix by a satellite unknown to the tag {np.mean([r['single_unknown'] for r in L])*100:4.1f}%")
json.dump(res_all, open("../results/s17_result.json", "w"), indent=1)

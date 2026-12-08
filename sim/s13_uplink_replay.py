"""Scenario 13: uplink-only tags replayed on the real HawkEye 360 history (Space-Track GP, 2025-06 .. 2026-12).

A tag deployed on day D stores the latest HawkEye element set of every satellite that exists on D and never
updates it.  We evaluate a 7-day window starting A days later against the element sets actually published then
(truth), so ageing, manoeuvres and the satellites launched after D are all real.
Scheduling with phase uncertainty: satellite i may be anywhere within +-U_i(age) seconds of its predicted
along-track position (U = measured p99 timing error at that age, s12) and its orbital plane may be off by the
measured p99 cross-track error.  The tag transmits only when fewer than two satellites can possibly be in view.
When U reaches half an orbit this becomes scheduling by orbital plane (local time), which stays valid because the
planes remain predictable for months.  Legit = Kineis OMM 2026-11 shifted by whole days (sun-synchronous, so the
Earth-fixed plane orientation at a given UTC time is kept).  Attacker as s11: best pair, CAF with power control,
non-coherent accumulation over W days (W = 1: animal moving; W = 3: short stay)."""
import gzip, json, collections, math
import numpy as np
from sgp4.api import Satrec
from sgp4 import omm
from orbit import site_ecef, ecef_states, elevation_deg
from constellations import legit_omm

STEP, WDAYS, LEG_EL, BUDGET, DRAWS = 30.0, 7, 10.0, 96, 10
GAMMA_L, CAF_TH, BT = 10 ** 1.2, 10 ** 1.3, 6e4
AGES = (0, 7, 14, 30, 60, 90, 180, 365)
ACC_W, DGS = (1, 3), (10, 15)
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
WE = 7.2921150e-5
rng = np.random.default_rng(2026)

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

# measured p99 errors vs age (s12)
rows = np.load("../results/s12_rows.npy")
AG = np.array([1, 2, 3, 5, 7, 10, 14, 21, 30, 45, 60, 90, 120, 150, 180, 240, 300, 365, 450, 540])
def p99_table(col, g):
    out = []
    for a in AG:
        m = (rows[:, 5] == g) & (np.abs(rows[:, 2] - a) <= 1)
        out.append(np.percentile(np.abs(rows[m, col]), 99) if m.sum() >= 5 else np.nan)
    out = np.array(out); good = np.isfinite(out)
    return lambda age: float(np.interp(age, AG[good], np.maximum.accumulate(out[good])))
U_tab = {g: p99_table(3, g) for g in (0, 1)}        # timing, s (projection metric saturates: beyond ~800 s use full orbit)
X_tab = {g: p99_table(4, g) for g in (0, 1)}        # cross-track, km

_, kin = legit_omm("../data/kineis/kineis_latest_omm.json")
jd_k0 = math.floor(max(s.jdsatepoch + s.jdsatepochF for s in kin) - 0.5) + 1.5
t = np.arange(0, WDAYS * 86400, STEP); day = (t // 86400).astype(int)
rek, _ = ecef_states(kin, jd_k0, t); rek = np.nan_to_num(rek, nan=0.0)


def possible(rp, vp, x, U, eps_km):
    """True where the satellite could be in view if its along-track position is off by up to U seconds."""
    r = np.linalg.norm(rp, axis=-1)
    vin = vp + np.cross(np.array([0, 0, WE]), rp)
    h = np.cross(rp, vin); h /= np.linalg.norm(h, axis=-1, keepdims=True)
    p = rp / r[:, None]; q = np.cross(h, p)
    xs = x / np.linalg.norm(x)
    A, B = p @ xs, q @ xs
    R, phi = np.hypot(A, B), np.arctan2(B, A)
    alpha = np.minimum(np.pi, np.linalg.norm(vin, axis=-1) / r * U)
    maxdot = R * np.cos(np.maximum(0.0, np.abs(phi) - alpha))
    lam = np.arccos(np.clip(np.linalg.norm(x) / r, -1, 1)) + eps_km / 6371.0
    return np.arccos(np.clip(maxdot, -1, 1)) <= lam


def nearest(k, jd):
    j = int(np.argmin(np.abs(EPS[k] - jd)))
    return by[k][j][1] if abs(EPS[k][j] - jd) <= 2.0 else None


deploy0 = 2460857.5                       # 2025-07-01 00:00 UTC
out = {"ages_d": AGES, "window_d": WDAYS, "results": {}}
for A in AGES:
    for j in range(40):
        D = deploy0 + 30 * j
        jw = D + A
        if jw + WDAYS > last_jd - 0.5:
            break
        known, pred_s, Ui, Xi = [], [], [], []
        for k in ids:
            i0 = int(np.searchsorted(EPS[k], D, side="right")) - 1
            if i0 < 0 or D - EPS[k][i0] > 3:
                continue
            e0, s0 = by[k][i0]; g = int(D - launch[k] < 90)
            age_end = jw + WDAYS - e0
            known.append(k); pred_s.append(s0)
            U = U_tab[g](age_end); Ui.append(1e6 if U > 800 else U); Xi.append(X_tab[g](age_end))
        rp, vp = ecef_states(pred_s, jw, t); rp = np.nan_to_num(rp, nan=1.0); vp = np.nan_to_num(vp, nan=1.0)
        truth = []
        for k in ids:
            if launch[k] > jw + WDAYS:
                continue
            rr = np.zeros((len(t), 3)); ok = False
            for dd in range(WDAYS):
                s = nearest(k, jw + dd + 0.5)
                if s is None:
                    continue
                m = day == dd
                r1, _ = ecef_states([s], jw, t[m]); rr[m] = np.nan_to_num(r1[0], nan=0.0); ok = True
            if ok:
                truth.append((k, rr))
        n_unknown = sum(k not in known for k, _ in truth)
        TR = np.stack([r for _, r in truth])
        for name, la, lo in SITES:
            x = site_ecef(la, lo)
            elk = elevation_deg(rek, x)
            rk = np.where(elk >= LEG_EL, np.linalg.norm(rek - x, axis=-1), np.inf)
            RL = rk.min(0); lv = np.isfinite(RL)
            poss = np.stack([possible(rp[i], vp[i], x, Ui[i], Xi[i]) for i in range(len(known))])
            allowed = lv & (poss.sum(0) < 2)
            ev = elevation_deg(TR, x) >= 0
            leak = allowed & (ev.sum(0) >= 2)
            single = allowed & (ev.sum(0) == 1)
            r_e = np.linalg.norm(TR - x, axis=-1)
            res = dict(D_jd=D, unknown_sats=n_unknown, allowed_min_per_day=float(allowed.sum() * STEP / 60 / WDAYS),
                       leak_frac=float(leak.sum() / max(allowed.sum(), 1)),
                       single_frac=float(single.sum() / max(allowed.sum(), 1)), acc={})
            for dG in DGS:
                g = 10 ** (dG / 10)
                with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                    SE = np.nan_to_num(np.where(ev, GAMMA_L / BT * (RL[None] / r_e) ** 2 * g, 0.0), posinf=0.0)
                srt = np.sort(SE, 0); a, b = srt[-1], srt[-2]; rho = BT * a * b / (1 + a + b)
                for W in ACC_W:
                    loc = []
                    for start in range(0, WDAYS - W + 1, W):
                        for _ in range(DRAWS):
                            kk = [rng.choice(np.flatnonzero(allowed & (day == dd)), min(BUDGET, int((allowed & (day == dd)).sum())), replace=False)
                                  for dd in range(start, start + W)]
                            kk = np.concatenate(kk).astype(int)
                            loc.append(np.sqrt((rho[kk] ** 2).sum()) >= CAF_TH)
                    res["acc"][f"dG{dG}_W{W}d"] = float(np.mean(loc))
            out["results"].setdefault(name, {}).setdefault(str(A), []).append(res)
    for name, _, _ in SITES:
        L = out["results"][name][str(A)]
        f = lambda key: np.median([r[key] for r in L])
        acc = {k: np.median([r["acc"][k] for r in L]) for k in L[0]["acc"]}
        accmax = {k: np.max([r["acc"][k] for r in L]) for k in L[0]["acc"]}
        print(f"{name:11s} age {A:3d} d  n={len(L):2d}  allowed {f('allowed_min_per_day'):5.0f} min/d (min {min(r['allowed_min_per_day'] for r in L):4.0f})  "
              f"leak {f('leak_frac')*100:5.2f}% (max {max(r['leak_frac'] for r in L)*100:5.2f}%)  unknown sats {f('unknown_sats'):.0f}  | "
              + " ".join(f"{k}:{v*100:.0f}%(max {accmax[k]*100:.0f}%)" for k, v in acc.items()), flush=True)
json.dump(out, open("../results/s13_result.json", "w"), indent=1)

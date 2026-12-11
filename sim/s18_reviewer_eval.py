"""Scenario 18: reviewer-style evaluation with one definition of localization success, paired per site.

Common to every row (same dates, same load, same reception requirement):
 - Dates: 17 seven-day windows, one per month from 2025-07-01 (as s13-s17).  Truth: the HawkEye element sets
   actually published (all satellites, including ones launched later).  Legit receiver: Kineis.
 - Load: 96 or 480 bursts per day, placed uniformly at random in the slots (30 s) the scheme allows.  If a day has fewer
   allowed slots, the tag sends what it can and the day counts as 'load not met'.
 - Reception requirement: every burst is sent with the power that gives 12 dB at the legit Kineis receiver it uses
   (nearest one at >= 10 deg, or >= E_min for a gate; fixed power for a 10 deg link in the 'no protection' row).
 - Waveform: narrowband (Argos/Kineis-like) for every row.
 - Eavesdroppers: real HawkEye satellites at elevation >= 0 deg with antenna margin dG over the legit receiver.
   A satellite measures a burst if its SNR = 12 dB * (R_legit / r_e)^2 * dG >= 10 dB.

Localization success (one day of observation, animal static within the day; denominator = deployment-days x draws):
 - Stage 1 'pair exposure': at least one burst sent while >= 2 HawkEye satellites are geometrically in view.
 - Stage 2 'pair capture': at least one burst measured by >= 2 satellites (SNR >= 10 dB at both).
 - Stage 3 'located': an attacker estimate within D_th of the true position (D_th = 5 km; 1 and 20 km also stored).
   Attacks: (a) single-satellite Doppler (Argos-like: unknowns lat, lon, transmit offset), run for every satellite
   with >= 3 measured bursts in one pass, plus a joint fit over all such satellites;  (b) pair TDOA/FDOA over all
   bursts measured by >= 2 satellites (transmit offsets cancel).  Fits start at the true position (attacker best case).
   An estimate counts only if the attacker's own 1-sigma semi-major axis (from the fit) is <= D_th, i.e. the attacker
   would trust it; the day counts as located if ANY trusted estimate is within D_th (upper bound for the attacker).
   'Confident but wrong': the attacker trusts an estimate that is more than D_th away (it was misled).
   Noise: Doppler 2.2 Hz per burst (calibrated, includes transmitter jitter), TOA 10 us, FDOA 1 Hz per satellite.

Scheduling is evaluated for the whole grid cell (a legit satellite sees all four corners; an eavesdropper counts
if it can see any point of the cell, i.e. the cross-track margin is widened by half the cell diagonal).
Rows: none (fixed power), power control, random offset U[-250, 250] Hz (+ power control), elevation gate 30/50 deg
(+ power control), scheduling only, pre-compensation only, ours (scheduling + pre-compensation), ours with an extra
update after each launch.  Scheduling and pre-compensation use the elements the tag holds (weekly update, random phase),
so ephemeris error is included.  Pre-compensation targets the known satellite highest in the sky (per the tag's
elements) and spoofs a keyed point d_c of a 50 km cell (x uniform in its cell).  Random transmit delay is not a row:
it changes neither Doppler nor TDOA (Lemma 2), so it equals 'power control' here."""
import gzip, json, collections, math, sys
from multiprocessing import Pool
import numpy as np
from scipy.optimize import least_squares
from sgp4.api import Satrec
from sgp4 import omm
from orbit import site_ecef, ecef_states, elevation_deg, C_KM_S, F0_HZ
from constellations import legit_omm

STEP, WDAYS, DRAWS = 30.0, 7, 5
LOADS = (96, 480)
GAMMA_L, TH_NB = 10 ** 1.2, 10 ** 1.0
SIG_F, SIG_T, SIG_FD = 2.2, 10e-6, 1.0
import os
CELL_KM, B_RAND = float(os.environ.get("CELL_KM", 50.0)), 250.0
DTHS = (1.0, 5.0, 20.0)
DGS = (10, 15)
UPD = float(os.environ.get("UPD", 7))
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
ROWS = tuple(os.environ["ROWS"].split(",")) if os.environ.get("ROWS") else (
    "none", "power_ctrl", "rand_offset", "gate30", "gate50", "sched_only", "precomp_only", "ours", "ours_launch")
TAG = os.environ.get("TAG", "")
WE = 7.2921150e-5
NWIN = int(sys.argv[1]) if len(sys.argv) > 1 else 17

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
FIRST = {k: EPS[k][0] for k in ids}
last_jd = max(EPS[k][-1] for k in ids)
rows_age = np.load("../results/s12_rows.npy")
AG = np.array([1, 2, 3, 5, 7, 10, 14, 21, 30, 45, 60, 90, 120, 150, 180, 240, 300, 365, 450, 540])


def p99_table(col, g):
    out = []
    for a in AG:
        m = (rows_age[:, 5] == g) & (np.abs(rows_age[:, 2] - a) <= 1)
        out.append(np.percentile(np.abs(rows_age[m, col]), 99) if m.sum() >= 5 else np.nan)
    out = np.array(out); good = np.isfinite(out)
    return lambda age: float(np.interp(age, np.r_[0, AG[good]], np.r_[0, np.maximum.accumulate(out[good])]))


U_tab = {g: p99_table(3, g) for g in (0, 1)}
X_tab = {g: p99_table(4, g) for g in (0, 1)}
_, kin = legit_omm("../data/kineis/kineis_latest_omm.json")
jd_k0 = math.floor(max(s.jdsatepoch + s.jdsatepochF for s in kin) - 0.5) + 1.5
t = np.arange(0, WDAYS * 86400, STEP); day = (t // 86400).astype(int); T = len(t)
rek, _ = ecef_states(kin, jd_k0, t); rek = np.nan_to_num(rek, nan=0.0)
RE, H_K = 6371.0, 650.0
R10 = math.sqrt((RE + H_K) ** 2 - (RE * math.cos(math.radians(10))) ** 2) - RE * math.sin(math.radians(10))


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
    """Element sets an update at jd_load carries: the latest published set of every satellite, if at most 30 days old.
    (s13-s17 used a 3-day cutoff, which wrongly left out mature satellites whose latest set was 3-4 days old.)"""
    out = []
    for k in ids:
        i0 = int(np.searchsorted(EPS[k], jd_load, side="right")) - 1
        if i0 >= 0 and jd_load - EPS[k][i0] <= 30:
            out.append((k, by[k][i0][0], by[k][i0][1]))
    return out


def gfac(r, v, x):
    d = r - x
    return 1 - np.einsum("...k,...k->...", d, v) / np.linalg.norm(d, axis=-1) / C_KM_S


def pass_ids(v):
    lab = np.zeros(v.size, int); c = 0; prev = False
    for i, xx in enumerate(v):
        if xx and not prev: c += 1
        if xx: lab[i] = c
        prev = xx
    return lab


def enu(la, lo):
    la, lo = math.radians(la), math.radians(lo)
    return np.array([-math.sin(lo), math.cos(lo), 0.0]), np.array([-math.sin(la) * math.cos(lo), -math.sin(la) * math.sin(lo), math.cos(la)])


def to_x(la, lo, e, n):
    return site_ecef(la + n / 111.2, lo + e / (111.2 * math.cos(math.radians(la))))


def rrate(r, v, x):
    d = r - x
    return np.einsum("...k,...k->...", d, v) / np.linalg.norm(d, axis=-1)


def fit_doppler(la, lo, Rs, Vs, f):
    """Argos-like fit of (east km, north km, transmit offset Hz).  Works on f - F0 (Hz), so the finite-difference
    Jacobian does not lose precision against the 401 MHz carrier."""
    y = f - F0_HZ
    def res(p):
        rr = rrate(Rs, Vs, to_x(la, lo, p[0], p[1]))
        return (-F0_HZ * rr / C_KM_S + p[2] * (1 - rr / C_KM_S) - y) / SIG_F
    r = least_squares(res, [0.0, 0.0, 0.0], x_scale=[5.0, 5.0, 50.0], method="lm", max_nfev=300, diff_step=1e-3)
    return math.hypot(r.x[0], r.x[1]), sigma_major(r.jac)


def sigma_major(J):
    """Attacker's own 1-sigma semi-major axis (km) of the position estimate, from the fit's Jacobian."""
    try:
        C = np.linalg.inv(J.T @ J)[:2, :2]
        return float(np.sqrt(max(np.linalg.eigvalsh(C).max(), 0.0)))
    except np.linalg.LinAlgError:
        return np.inf


def fit_pair(la, lo, R1, V1, R2, V2, tdoa, fdoa):
    def res(p):
        xx = to_x(la, lo, p[0], p[1])
        mt = (np.linalg.norm(R1 - xx, axis=-1) - np.linalg.norm(R2 - xx, axis=-1)) / C_KM_S
        mf = F0_HZ * (rrate(R2, V2, xx) - rrate(R1, V1, xx)) / C_KM_S
        return np.r_[(mt - tdoa) / (SIG_T * 1.414), (mf - fdoa) / (SIG_FD * 1.414)]
    r = least_squares(res, [0.0, 0.0], x_scale=[5.0, 5.0], method="lm", max_nfev=300, diff_step=1e-3)
    return math.hypot(r.x[0], r.x[1]), sigma_major(r.jac)


def refresh_times(jw, phi, with_launch):
    r0 = jw - phi
    refs = [r0 + UPD * n for n in range(int(np.ceil((WDAYS + phi) / UPD)) + 1) if r0 + UPD * n < jw + WDAYS]
    if with_launch:
        for k in ids:
            tl = FIRST[k] + 1.0
            if jw - 14 < tl < jw + WDAYS:
                refs.append(tl)
    refs = sorted(set(refs))
    # keep the last refresh at or before the window start, then all inside
    before = [r for r in refs if r <= jw]
    return ([before[-1]] if before else []) + [r for r in refs if r > jw]


def run_window(j):
    rng = np.random.default_rng(1800 + j)
    jw = 2460857.5 + 30 * j
    TR, TV, TRk = [], [], []
    for k in ids:
        if launch[k] > jw + WDAYS: continue
        rr = np.zeros((T, 3)); vv = np.zeros((T, 3)); ok = False
        for dd in range(WDAYS):
            jj = int(np.argmin(np.abs(EPS[k] - (jw + dd + 0.5))))
            if abs(EPS[k][jj] - (jw + dd + 0.5)) > 2: continue
            m = day == dd
            r1, v1 = ecef_states([by[k][jj][1]], jw, t[m])
            rr[m] = np.nan_to_num(r1[0], nan=0.0); vv[m] = np.nan_to_num(v1[0], nan=0.0); ok = True
        if ok: TR.append(rr); TV.append(vv); TRk.append(k)
    TR, TV = np.stack(TR), np.stack(TV); nS = len(TRk); kidx = {k: i for i, k in enumerate(TRk)}
    phi = rng.uniform(0, UPD)
    stored = {}
    for wl in (False, True):
        refs = refresh_times(jw, phi, wl)
        SR = np.full((nS, T, 3), np.nan); SV = np.full((nS, T, 3), np.nan); segs = []
        for n, rf in enumerate(refs):
            nxt = refs[n + 1] if n + 1 < len(refs) else jw + WDAYS
            m = (jw + t / 86400 >= max(rf, jw)) & (jw + t / 86400 < nxt)
            if not m.any(): continue
            L = loaded(rf)
            rp, vp = ecef_states([s for _, _, s in L], jw, t[m])
            rp = np.nan_to_num(rp, nan=1.0); vp = np.nan_to_num(vp, nan=1.0)
            age_end = nxt - np.array([e for _, e, _ in L])
            g = [int(rf - launch[k] < 90) for k, _, _ in L]
            U = [U_tab[gi](a) if U_tab[gi](a) <= 800 else 1e6 for gi, a in zip(g, age_end)]
            X = [X_tab[gi](a) for gi, a in zip(g, age_end)]
            for i, (k, _, _) in enumerate(L):
                if k in kidx:
                    SR[kidx[k], m] = rp[i]; SV[kidx[k], m] = vp[i]
            segs.append((m, rp, vp, U, X))
        stored[wl] = (SR, SV, segs)
    out = {}
    for name, la, lo in SITES:
        x = site_ecef(la, lo)
        elk = elevation_deg(rek, x); rngk = np.linalg.norm(rek - x, axis=-1)
        ev = elevation_deg(TR, x) >= 0
        r_e = np.linalg.norm(TR - x, axis=-1)
        g_true = gfac(TR, TV, x)
        labs = np.stack([pass_ids(ev[i]) for i in range(nS)])
        covis = ev.sum(0) >= 2
        RL10 = np.where(elk >= 10, rngk, np.inf).min(0)
        # Grid cell of side CELL_KM; the terminal lies uniformly in its cell, a new cell each day (animal moves).
        ux = rng.uniform(0, 1, (WDAYS, 2))
        HALF_DIAG = CELL_KM / math.sqrt(2)
        cell_leg = np.zeros(T, bool)          # some Kineis satellite >= 10 deg over the whole cell
        for dd in range(WDAYS):
            md = day == dd
            ok_all = np.ones((rek.shape[0], md.sum()), bool)
            for cx in (0.0, 1.0):
                for cy in (0.0, 1.0):
                    xc = to_x(la, lo, (cx - ux[dd, 0]) * CELL_KM, (cy - ux[dd, 1]) * CELL_KM)
                    ok_all &= elevation_deg(rek[:, md], xc) >= 10
            cell_leg[md] = ok_all.any(0)
        sched = {}
        for wl in (False, True):
            SR, SV, segs = stored[wl]
            okA = np.zeros(T, bool)
            for m, rp, vp, U, X in segs:
                cnt = np.zeros(m.sum(), int)
                dseg = day[m]
                for dd in np.unique(dseg):
                    xc = to_x(la, lo, (0.5 - ux[dd, 0]) * CELL_KM, (0.5 - ux[dd, 1]) * CELL_KM)
                    sel = dseg == dd
                    for i in range(len(U)):
                        cnt[sel] += possible(rp[i][sel], vp[i][sel], xc, U[i], X[i] + HALF_DIAG)
                okA[m] = (cnt < 2) & cell_leg[m]
            with np.errstate(invalid="ignore"):
                el_st = elevation_deg(np.nan_to_num(SR, nan=0.0), x)
            el_st[np.isnan(SR[..., 0])] = -999
            sched[wl] = (okA, SR, SV, np.argmax(el_st, axis=0))
        res = {}
        for row in ROWS:
            if row.startswith("gate"):
                E = int(row[4:]); RL = np.where(elk >= E, rngk, np.inf).min(0)
            else:
                RL = RL10.copy()
            allowed = np.isfinite(RL)
            wl = row == "ours_launch"
            okA, SR, SV, tgt = sched[wl]
            if row in ("sched_only", "ours", "ours_launch"):
                allowed &= okA
            Rpow = np.where(allowed, np.full(T, R10) if row == "none" else RL, 0.0)
            snr0 = np.where(ev, GAMMA_L * (Rpow[None] / r_e) ** 2, 0.0)
            precomp = row in ("precomp_only", "ours", "ours_launch")
            for dG, LOAD in [(a, b) for a in DGS for b in LOADS]:
                good = snr0 * 10 ** (dG / 10) >= TH_NB
                recs_d = []
                for _ in range(DRAWS):
                    for dd in range(WDAYS):
                        ii = np.flatnonzero(allowed & (day == dd))
                        rec = dict(slots=int(ii.size))
                        if not ii.size:
                            recs_d.append(dict(rec, exp=False, cap=False, cd=[], cp=[], dc=np.nan)); continue
                        kk = np.sort(rng.choice(ii, min(LOAD, ii.size), replace=False))
                        b = rng.uniform(-100, 100)
                        if precomp:
                            off = (rng.uniform(0, 1, 2) - ux[dd]) * CELL_KM      # keyed point of the cell minus x
                            dvec = to_x(la, lo, off[0], off[1]); dc = float(np.hypot(*off))
                            k_t = tgt[kk]
                            Rt, Vt = SR[k_t, kk], SV[k_t, kk]
                            p = np.where(np.isfinite(Rt[:, 0]), F0_HZ * (gfac(Rt, Vt, dvec) / gfac(Rt, Vt, x) - 1), 0.0)
                        elif row == "rand_offset":
                            p = rng.uniform(-B_RAND, B_RAND, kk.size); dc = np.nan
                        else:
                            p = np.zeros(kk.size); dc = np.nan
                        G = good[:, kk]
                        rr_kk = (1 - g_true[:, kk]) * C_KM_S
                        f_meas = F0_HZ + (-F0_HZ * rr_kk / C_KM_S + (b + p)[None] * g_true[:, kk])
                        exp_ = bool(covis[kk].any()); cap_b = G.sum(0) >= 2; cap = bool(cap_b.any())
                        # (a) Doppler attacks
                        errs_d = []
                        sats_ok = []
                        for s in range(nS):
                            gs = kk[G[s]]
                            if gs.size >= 3 and np.bincount(labs[s, gs])[1:].max(initial=0) >= 3:
                                sats_ok.append(s)
                        noise = rng.normal(0, SIG_F, G.shape)
                        for s in sats_ok:
                            sel = G[s]
                            errs_d.append(fit_doppler(la, lo, TR[s, kk[sel]], TV[s, kk[sel]], f_meas[s, sel] + noise[s, sel]))
                        if len(sats_ok) >= 2:
                            Rs = np.concatenate([TR[s, kk[G[s]]] for s in sats_ok]); Vs = np.concatenate([TV[s, kk[G[s]]] for s in sats_ok])
                            fs = np.concatenate([f_meas[s, G[s]] + noise[s, G[s]] for s in sats_ok])
                            errs_d.append(fit_doppler(la, lo, Rs, Vs, fs))
                        # (b) pair TDOA/FDOA
                        errs_p = []
                        if cap:
                            R1, V1, R2, V2, td, fd = [], [], [], [], [], []
                            for c in np.flatnonzero(cap_b):
                                sl = np.flatnonzero(G[:, c]); i_ref = sl[np.argmax(snr0[sl, kk[c]])]
                                for s in sl:
                                    if s == i_ref: continue
                                    R1.append(TR[i_ref, kk[c]]); V1.append(TV[i_ref, kk[c]]); R2.append(TR[s, kk[c]]); V2.append(TV[s, kk[c]])
                                    td.append((r_e[i_ref, kk[c]] - r_e[s, kk[c]]) / C_KM_S + rng.normal(0, SIG_T * 1.414))
                                    fd.append(F0_HZ * (rr_kk[s, c] - rr_kk[i_ref, c]) / C_KM_S
                                              + (b + p[c]) * (g_true[i_ref, kk[c]] - g_true[s, kk[c]]) + rng.normal(0, SIG_FD * 1.414))
                            errs_p.append(fit_pair(la, lo, np.array(R1), np.array(V1), np.array(R2), np.array(V2), np.array(td), np.array(fd)))
                        recs_d.append(dict(rec, exp=exp_, cap=cap, cd=errs_d, cp=errs_p, dc=dc))
                res[f"{row}_dG{dG}_L{LOAD}"] = recs_d
        out[name] = res
    print(f"window {j} done", flush=True)
    return out


if __name__ == "__main__":
    wins = [j for j in range(NWIN) if 2460857.5 + 30 * j + WDAYS <= last_jd - 0.5]
    with Pool(4) as pool:
        parts = pool.map(run_window, wins)
    allr = {}
    for part in parts:
        for site, res in part.items():
            for key, L in res.items():
                allr.setdefault(site, {}).setdefault(key, []).extend(L)
    summary = {}
    for site in allr:
        print(f"== {site}")
        for key, L in allr[site].items():
            n = len(L)
            LOAD = int(key.rsplit("_L", 1)[1])
            mins = np.mean([r["slots"] for r in L]) * STEP / 60
            met = np.mean([r["slots"] >= LOAD for r in L])
            row = dict(days=n, tx_min_per_day=float(mins), load_met=float(met),
                       pair_exposure=float(np.mean([r["exp"] for r in L])), pair_capture=float(np.mean([r["cap"] for r in L])))
            hit = lambda C, D: any(e <= D and sg <= D for e, sg in C)
            fooled = lambda C, D: any(e > D and sg <= D for e, sg in C) and not hit(C, D)
            for D in DTHS:
                row[f"located_{D:g}km"] = float(np.mean([hit(r["cd"] + r["cp"], D) for r in L]))
                row[f"located_doppler_{D:g}km"] = float(np.mean([hit(r["cd"], D) for r in L]))
                row[f"located_pair_{D:g}km"] = float(np.mean([hit(r["cp"], D) for r in L]))
                row[f"confident_wrong_{D:g}km"] = float(np.mean([fooled(r["cd"] + r["cp"], D) for r in L]))
            dcs = np.array([r["dc"] for r in L if np.isfinite(r["dc"])])
            if dcs.size:
                for D in DTHS:
                    row[f"chance_{D:g}km"] = float(np.mean(dcs <= D))
            summary.setdefault(site, {})[key] = row
            print(f"  {key:26s} {mins:4.0f} min/d load met {met*100:3.0f}% | exposure {row['pair_exposure']*100:3.0f}% capture {row['pair_capture']*100:3.0f}% | "
                  + " | ".join(f"{D:g} km: loc {row[f'located_{D:g}km']*100:4.1f}% (Dop {row[f'located_doppler_{D:g}km']*100:4.1f}, pair {row[f'located_pair_{D:g}km']*100:4.1f}) misled {row[f'confident_wrong_{D:g}km']*100:4.1f}%"
                               + (f" chance {row[f'chance_{D:g}km']*100:4.1f}%" if f'chance_{D:g}km' in row else "") for D in (5.0, 20.0)), flush=True)
    json.dump(summary, open(f"../results/s18{TAG}_result.json" if NWIN >= 17 else "../results/s18_test.json", "w"), indent=1)

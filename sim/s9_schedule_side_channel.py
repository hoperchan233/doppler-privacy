"""Scenario 9: does the transmission schedule itself reveal the terminal position?

The tag transmits only when a Kineis satellite is >= 10 deg and at most one HawkEye satellite is in view
within +-M.  An attacker that hears burst k on HawkEye satellite A at time t_k then knows, for the true
position x:
  (i)   A is in view of x at t_k,
  (ii)  some Kineis satellite is >= 10 deg above x at t_k,
  (iii) no other HawkEye satellite is in view of x during [t_k - M_lo, t_k + M_lo],
with M_lo the smallest margin the protocol allows (Kerckhoffs: the policy is public, the key is not).
We intersect these constraints over a grid of candidate positions (positive evidence only) and report the
feasible area after 1, 7 and 21 days.  The spoofed Doppler position is ignored here: this isolates what the
schedule alone reveals.

Policies
  P0  fixed public margin M = 60 s; Kineis windows used as they are.
  P1  keyed random margins: every pass edge of every HawkEye satellite gets its own margin U[60, 180] s and
      every Kineis window edge is trimmed by U[0, 120] s.  The attacker knows only the bounds (M_lo = 60 s).
Fresh ephemerides (threat model T1).  Worst case for the tag: the attacker hears every burst that a HawkEye
satellite has in view, and knows which satellite heard it."""
import json
import sys
import numpy as np
from orbit import site_ecef, ecef_states, elevation_deg, start_jd, haversine_km
from constellations import legit_omm, hawkeye_omm

STEP, DAYS, LEG_EL, BUDGET = 10.0, 21, 10.0, 96
M_FIX, M_LO, M_HI, TRIM_HI = 60.0, 60.0, 180.0, 120.0
CHECK = (1, 7, 21)
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
SEEDS = [int(a) for a in sys.argv[1:]] or [41]
SIN_LEG = np.sin(np.radians(LEG_EL))

_, kin = legit_omm("../data/kineis/kineis_latest_omm.json")
hn, hs, _ = hawkeye_omm("../data/hawkeye/hawkeye360_latest_omm.json")
jd0 = start_jd(hs)
t = np.arange(0, DAYS * 86400, STEP)
day = (t // 86400).astype(int)
rek, _ = ecef_states(kin, jd0, t)
reh, _ = ecef_states(hs, jd0, t)
rek = np.nan_to_num(rek, nan=0.0); reh = np.nan_to_num(reh, nan=0.0)   # failed propagation: never in view
m_lo = int(round(M_LO / STEP))


def runs(v):
    """Start and end indices (inclusive) of the True runs of a 1-D bool array."""
    d = np.diff(np.concatenate([[0], v.astype(np.int8), [0]]))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1


def widen(v, rng, lo, hi):
    """Extend every run by its own margin, drawn per edge from U[lo, hi] seconds (lo == hi: fixed)."""
    out = np.zeros_like(v)
    for a, b in zip(*runs(v)):
        ea = int(round(rng.uniform(lo, hi) / STEP)); eb = int(round(rng.uniform(lo, hi) / STEP))
        out[max(0, a - ea):b + eb + 1] = True
    return out


def trim(v, rng, hi):
    out = np.zeros_like(v)
    for a, b in zip(*runs(v)):
        a2 = a + int(round(rng.uniform(0, hi) / STEP)); b2 = b - int(round(rng.uniform(0, hi) / STEP))
        if b2 >= a2:
            out[a2:b2 + 1] = True
    return out


def grid(lat, lon, half_km, step_km, box=None):
    """Candidate positions on a local east/north grid: returns (ECEF (G,3), up (G,3), east_km, north_km)."""
    if box is None:
        e = n = np.arange(-half_km, half_km + 1e-9, step_km)
    else:
        e = np.arange(box[0], box[1] + 1e-9, step_km); n = np.arange(box[2], box[3] + 1e-9, step_km)
    E, N = np.meshgrid(e, n)
    la = lat + N / 111.2
    lo = lon + E / (111.2 * np.cos(np.radians(la)))
    Y = site_ecef(la.ravel(), lo.ravel())
    U = Y / np.linalg.norm(Y, axis=1, keepdims=True)
    return Y, U, E.ravel(), N.ravel(), la.ravel(), lo.ravel()


def feasible(Y, U, bursts, upto_day):
    """Positive-evidence feasible set after the bursts of days 0..upto_day-1."""
    yu = (Y * U).sum(1)
    y2 = (Y * Y).sum(1)
    ok = np.ones(len(Y), bool)
    for k, a, dd in bursts:
        if dd >= upto_day:
            break
        sa = reh[a, k]
        ok &= (sa @ U.T - yu) >= 0                                     # (i) A in view
        sk = rek[:, k]                                                 # (ii) a Kineis satellite >= 10 deg
        up = sk @ U.T - yu
        rng2 = (sk * sk).sum(1)[:, None] - 2 * sk @ Y.T + y2[None]
        ok &= ((up >= SIN_LEG * np.sqrt(np.maximum(rng2, 0))) & (up > 0)).any(0)
        lo, hi = max(0, k - m_lo), min(len(t), k + m_lo + 1)          # (iii) no other HawkEye in view
        others = np.delete(np.arange(len(hs)), a)
        S = reh[others, lo:hi].reshape(-1, 3)
        ok &= ~(((S @ U.T) - yu[None]) >= 0).any(0)
        if not ok.any():
            break
    return ok


def summary(ok, E, N, la, lo, lat, lon, cell):
    if not ok.any():
        return dict(area_km2=0.0, r_eff_km=0.0, centroid_err_km=None, max_dist_km=None, hits_edge=False)
    area = ok.sum() * cell ** 2
    ce, cn = E[ok].mean(), N[ok].mean()
    dist = haversine_km(lat, lon, la[ok], lo[ok])
    edge = bool((np.abs(E[ok]) >= np.abs(E).max() - 1e-6).any() or (np.abs(N[ok]) >= np.abs(N).max() - 1e-6).any())
    return dict(area_km2=float(area), r_eff_km=float(np.sqrt(area / np.pi)), centroid_err_km=float(np.hypot(ce, cn)),
                max_dist_km=float(dist.max()), hits_edge=edge)


out = {"assumptions": dict(step_s=STEP, days=DAYS, budget=BUDGET, M_fix=M_FIX, M_rand=[M_LO, M_HI], trim_hi=TRIM_HI,
                           attacker="positive evidence only; hears every burst a HawkEye satellite sees; knows which one",
                           grid="coarse 25 km over +-1250 km, refined to 2.5 km when the feasible set is small"),
       "sites": {}}
for name, lat, lon in SITES:
    x = site_ecef(lat, lon)
    evis = elevation_deg(reh, x) >= 0
    lvis = (elevation_deg(rek, x) >= LEG_EL).any(0)
    for seed in SEEDS:
        for pol in ("P0_fixed60", "P1_keyed60to180"):
            rng = np.random.default_rng(seed)
            if pol.startswith("P0"):
                dil = np.stack([widen(evis[i], rng, M_FIX, M_FIX) for i in range(len(hs))]); lv = lvis
            else:
                dil = np.stack([widen(evis[i], rng, M_LO, M_HI) for i in range(len(hs))]); lv = trim(lvis, rng, TRIM_HI)
            allowed = lv & (dil.sum(0) < 2)
            assert not (allowed & (evis.sum(0) >= 2)).any()
            ks = np.sort(np.concatenate([rng.choice(np.flatnonzero(allowed & (day == d)), BUDGET, replace=False)
                                         for d in range(DAYS)]))
            heard = [(k, int(np.flatnonzero(evis[:, k])[0]), int(day[k])) for k in ks if evis[:, k].sum() == 1]
            res = dict(allowed_min_per_day=float(allowed.sum() * STEP / 60 / DAYS),
                       heard_per_day=len(heard) / DAYS, checks={})
            Y, U, E, N, la, lo = grid(lat, lon, 1250.0, 25.0)
            for W in CHECK:
                ok = feasible(Y, U, heard, W)
                s = summary(ok, E, N, la, lo, lat, lon, 25.0)
                if ok.any() and s["r_eff_km"] < 150:
                    box = (E[ok].min() - 25, E[ok].max() + 25, N[ok].min() - 25, N[ok].max() + 25)
                    Yf, Uf, Ef, Nf, laf, lof = grid(lat, lon, 0, 2.5, box)
                    okf = feasible(Yf, Uf, heard, W)
                    s = summary(okf, Ef, Nf, laf, lof, lat, lon, 2.5) | {"refined": True}
                res["checks"][f"{W}d"] = s
                print(f"{name:11s} seed {seed} {pol:16s} allowed {res['allowed_min_per_day']:4.0f} min/d heard {res['heard_per_day']:4.1f}/d "
                      f"| {W:2d} d: r_eff {s['r_eff_km']:7.1f} km centroid err {s['centroid_err_km'] if s['centroid_err_km'] is None else round(s['centroid_err_km'],1)} km"
                      f" edge {s['hits_edge']}", flush=True)
            out["sites"].setdefault(name, {}).setdefault(pol, {})[str(seed)] = res
json.dump(out, open("../results/s9_result.json", "w"), indent=1)

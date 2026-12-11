"""CRB of single-satellite Doppler localisation for the unprotected case (Section IV-A),
same geometry as s1_single (one synthetic eavesdropper at 550 km, one burst per minute, 24 h).
Unknowns: latitude, longitude, oscillator offset beta.  Also gives the bound with keyed
random offsets U[-B, B] treated as extra white noise (Lemma 1)."""
import json
import numpy as np
from orbit import site_ecef, ecef_states, elevation_deg, range_rate, start_jd, C_KM_S, F0_HZ
from constellations import legit, independent

SIG_F, REP, MIN_EL = 2.2, 60.0, 5.0
SITES = [("Kenya", 0.0, 37.0), ("Fuji", 35.2, 138.8), ("North Slope", 70.2, -148.3)]
names, kin = legit("argos.tle")
jd0 = start_jd(kin)
eav = independent(1, jd0, np.random.default_rng(3))
t = np.arange(0, 86400, REP)
re, ve = ecef_states(eav, jd0, t)
re, ve = re[0], ve[0]
KM_PER_DEG = 111.195

out = {}
for name, la, lo in SITES:
    x = site_ecef(la, lo)
    vis = elevation_deg(re, x) > MIN_EL
    R, V = re[vis], ve[vis]

    def h(p):  # frequency minus F0, in Hz
        xx = site_ecef(p[0], p[1])
        return (F0_HZ + p[2]) * (1 - range_rate(R, V, xx) / C_KM_S) - F0_HZ

    p0 = np.array([la, lo, 0.0]); step = np.array([1e-4, 1e-4, 1e-2])
    J = np.stack([(h(p0 + np.eye(3)[i] * step[i]) - h(p0 - np.eye(3)[i] * step[i])) / (2 * step[i])
                  for i in range(3)], axis=1)
    # convert lat/lon columns from per-degree to per-km
    J[:, 0] /= KM_PER_DEG; J[:, 1] /= KM_PER_DEG * np.cos(np.radians(la))
    res = {"n": int(vis.sum())}
    for B in [0, 30, 100, 300, 1000, 3000]:
        var = SIG_F ** 2 + B ** 2 / 3
        C = np.linalg.inv(J.T @ J / var)
        res[str(B)] = float(np.sqrt(C[0, 0] + C[1, 1]))
    out[name] = res
    print(name, res, flush=True)
json.dump(out, open("../results/s19_crb.json", "w"), indent=1)

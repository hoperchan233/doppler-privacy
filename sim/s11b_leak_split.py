"""Scenario 11b: split the uplink-only leak (s11, cap300 policy) into ageing of known satellites vs satellites launched after deployment."""
import sys
sys.argv = ["x"]; sys.path.insert(0, ".")
src = open('s11_uplink_only.py').read()
head = src.split('out = {"assumptions"')[0]
exec(head)
for A in (60, 90, 180):
    age = A + t / 86400
    pred = np.empty_like(reh)
    for i in range(len(hs)):
        k = ks[rng.integers(len(ks))] * (3 if recent[i] else 1)
        r2, _ = ecef_states([hs[i]], jd0, t + k * age ** 2)
        pred[i] = np.nan_to_num(r2[0], nan=0.0)
    n_new = int(round(LAUNCH_PER_YEAR * (A + DAYS / 2) / 365))
    newc, _ = formation_clusters(n_new, jd0, np.random.default_rng(500 + A))
    ren, _ = ecef_states(newc, jd0, t); ren = np.nan_to_num(ren, nan=0.0)
    for name, la, lo in SITES:
        x = site_ecef(la, lo)
        elk = elevation_deg(np.nan_to_num(rek, nan=0.0), x); lv = (elk >= LEG_EL).any(0)
        evk = elevation_deg(np.nan_to_num(reh, nan=0.0), x) >= 0
        evn = elevation_deg(ren, x) >= 0
        ev0 = elevation_deg(pred, x) >= 0
        for M in (min(300.0, max(60.0, Q90 * (A + DAYS) ** 2)),):
            Mn = max(900.0, 3 * M)
            evp = np.stack([dilate1(ev0[i], Mn if recent[i] else M) for i in range(len(hs))])
            al = lv & (evp.sum(0) < 2)
            lk_known = al & (evk.sum(0) >= 2)
            lk_any = al & ((evk.sum(0) + evn.sum(0)) >= 2)
            print(f"{name:11s} A={A:3d} M={M:.0f} allowed {al.sum()*STEP/60/DAYS:4.0f} leak known-only {lk_known.sum()/al.sum()*100:5.2f}%  with new clusters {lk_any.sum()/al.sum()*100:5.2f}%")

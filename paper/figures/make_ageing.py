"""Fig.: measured ageing of stored HawkEye 360 elements (s12 rows). Run from paper/figures."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = np.load("../../results/s12_rows.npy")          # norad, E0, age, tau, cross, recent
mature = rows[rows[:, 5] == 0]
ages = np.array([1, 2, 3, 5, 7, 10, 14, 21, 30, 45, 60, 90, 120, 180, 240, 365])
def q(col, a, p):
    m = np.abs(mature[:, 2] - a) <= 1
    return np.percentile(np.abs(mature[m, col]), p) if m.sum() >= 20 else np.nan
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})
fig, axs = plt.subplots(1, 2, figsize=(3.5, 1.75), constrained_layout=True)
ax = axs[0]
import json
b = json.load(open("../../results/s12b_result.json"))["mature"]   # unwrapped along-track timing error, no saturation
ag = np.array(sorted(int(k) for k in b)); ag = ag[ag <= 90]
ramp = {0: "#84b9f3", 1: "#257de0", 2: "#0f4a96"}
for i, name in ((0, "median"), (2, "95th")):
    y = np.array([b[str(a)]["raw"][i] for a in ag])
    ax.plot(ag, y, color=ramp[i], lw=1.2, marker="o", ms=2.5)
    ax.annotate(name, (ag[-1], y[-1]), xytext=(3, 0), textcoords="offset points", va="center", fontsize=7, color="#333333")
ax.set_yscale("log"); ax.set_xlabel("Element age (days)"); ax.set_ylabel("Pass-time error (s)")
ax.set_xlim(0, 115); ax.grid(True, which="major", lw=0.3, color="#dddddd")
ax.set_title("(a)", fontsize=8)
ax = axs[1]
y = np.array([q(4, a, 99) for a in ages])
ax.plot(ages, y, color="#0f4a96", lw=1.2, marker="o", ms=2.5)
ax.set_xlabel("Element age (days)"); ax.set_ylabel("Cross-track error,\n99th pct. (km)")
ax.grid(True, lw=0.3, color="#dddddd"); ax.set_title("(b)", fontsize=8)
for a in axs:
    a.spines[["top", "right"]].set_visible(False)
fig.savefig("ageing.pdf"); fig.savefig("/tmp/ageing.png", dpi=200)
print("pass-time p95 at 7/14/30 d:", [round(q(3, a, 95)) for a in (7, 14, 30)], "cross p99 180 d:", round(q(4, 180, 99)))

"""Fig.: transmission time and localization versus update interval (s18 sweeps, row 'ours', 96 bursts/day,
dG 10 dB, D = 5 km, weekly-only updates, i.e. without the extra update after launches). Run from paper/figures."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = "../../results/"
runs = {3: json.load(open(R + "s18_upd3_result.json")), 7: json.load(open(R + "s18_result.json")),
        14: json.load(open(R + "s18_upd14_result.json")), 30: json.load(open(R + "s18_upd30_result.json"))}
U = sorted(runs)
SITES = [("Kenya", "#257de0", "o"), ("Fuji", "#f47230", "s"), ("North Slope", "#00b894", "^")]
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})
fig, axs = plt.subplots(1, 2, figsize=(3.5, 1.8), constrained_layout=True)
for s, col, mk in SITES:
    tx = [runs[u][s]["ours_dG10_L96"]["tx_min_per_day"] for u in U]
    loc = [runs[u][s]["ours_dG10_L96"]["located_5km"] * 100 for u in U]
    axs[0].plot(U, tx, color=col, marker=mk, ms=3.5, lw=1.2, label=s, mec="white", mew=0.6)
    axs[1].plot(U, loc, color=col, marker=mk, ms=3.5, lw=1.2, label=s, mec="white", mew=0.6)
    print(s, [round(v) for v in tx], [round(v, 1) for v in loc],
          [round(runs[u][s]["ours_dG10_L96"]["pair_exposure"] * 100, 1) for u in U],
          [round(runs[u][s]["ours_dG10_L96"]["load_met"] * 100) for u in U])
axs[0].set_ylabel("Transmission (min/day)"); axs[0].set_ylim(0, 480)
axs[1].set_ylabel("Located, $D=5$ km (% days)"); axs[1].set_ylim(0, 14)
for a, t in zip(axs, ("(a)", "(b)")):
    a.set_xscale("log"); a.set_xticks(U); a.set_xticklabels([str(u) for u in U]); a.minorticks_off()
    a.set_xlabel("Update interval (days)"); a.set_title(t, fontsize=8)
    a.grid(True, lw=0.3, color="#dddddd"); a.spines[["top", "right"]].set_visible(False)
axs[0].legend(frameon=False, fontsize=6.5, loc="lower left", handlelength=1.6)
fig.savefig("update.pdf"); fig.savefig("/tmp/update.png", dpi=220)

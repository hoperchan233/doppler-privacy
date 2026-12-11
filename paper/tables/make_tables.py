"""Generate LaTeX tables for the paper from simulation results (run from paper/tables)."""
import json

S = json.load(open("../../results/s18_result.json"))
SITES = [("Kenya", "Kenya"), ("Fuji", "Fuji"), ("North Slope", "North Slope")]
ROWS = [("none", "No protection"), ("power_ctrl", "Power control"), ("rand_offset", "Random offset"),
        ("gate30", "Mask $30^\\circ$"), ("gate50", "Mask $50^\\circ$"),
        ("sched_only", "Sched.\\ only"), ("precomp_only", "Pre-comp.\\ only"), ("ours_launch", "Proposed")]


def pct(v):
    return f"{v*100:.1f}" if v < 0.995 or v == 1.0 and False else ("100" if v >= 0.9995 else f"{v*100:.1f}")


def main_table(dG=10, L=96):
    out = ["\\begin{table}[!t]", "\\centering",
           f"\\caption{{Transmission time and localization success per site (load {L} bursts/day, $\\delta G={dG}$~dB, $D=5$~km, one day of observation, 595 deployment-days per entry). A dagger marks a scheme that cannot carry the load on some days.}}",
           "\\label{tab:main}", "\\setlength{\\tabcolsep}{3pt}", "\\begin{tabular}{lcccccc}", "\\toprule",
           " & \\multicolumn{2}{c}{Kenya} & \\multicolumn{2}{c}{Fuji} & \\multicolumn{2}{c}{North Slope} \\\\",
           "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
           "Scheme & min/day & located & min/day & located & min/day & located \\\\", "\\midrule"]
    for key, name in ROWS:
        cells = []
        for s, _ in SITES:
            x = S[s][f"{key}_dG{dG}_L{L}"]
            dag = "$^\\dagger$" if x["load_met"] < 0.999 else ""
            cells += [f"{x['tx_min_per_day']:.0f}{dag}", f"{pct(x['located_5km'])}\\%"]
        out.append(f"{name} & " + " & ".join(cells) + " \\\\")
    ch = [S[s][f"ours_launch_dG{dG}_L{L}"]["chance_5km"] for s, _ in SITES]
    out += ["\\midrule", "Chance level$^\\ddagger$ & & " + " & & ".join(f"{c*100:.1f}\\%" for c in ch) + " \\\\",
            "\\bottomrule", "\\end{tabular}", "",
            "\\vspace{2pt}\\footnotesize $^\\ddagger$Fraction of days on which the spoofed position itself lies within $D$ of the true position ($a=50$~km).",
            "\\end{table}"]
    return "\n".join(out)


def stage_table():
    rows = [("none", "No protection"), ("rand_offset", "Random offset"), ("gate30", "Elevation mask $30^\\circ$"),
            ("sched_only", "Scheduling only"), ("precomp_only", "Pre-compensation only"), ("ours", "Proposed, weekly updates only"), ("ours_launch", "Proposed")]
    def rng_(key, field, dG, L):
        v = [S[s][f"{key}_dG{dG}_L{L}"][field] * 100 for s, _ in SITES]
        lo, hi = min(v), max(v)
        f = lambda z: "100" if z >= 99.95 else f"{z:.1f}"
        return f(lo) if abs(hi - lo) < 0.05 else f"{f(lo)}--{f(hi)}"
    out = ["\\begin{table*}[!t]", "\\centering",
           "\\caption{Attack stages across the three sites (range over sites, \\% of days, $D=5$~km). Exposure: two known eavesdroppers in view during a burst; capture: one burst received by two eavesdroppers with SNR $\\ge 10$~dB; located by a single satellite or by a pair: a trusted estimate within $D$.}",
           "\\label{tab:stages}", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{lcccccccc}", "\\toprule",
           " & \\multicolumn{4}{c}{96 bursts/day, $\\delta G=10$~dB} & \\multicolumn{4}{c}{480 bursts/day, $\\delta G=15$~dB} \\\\",
           "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}",
           "Scheme & exposure & capture & single & pair & exposure & capture & single & pair \\\\", "\\midrule"]
    for key, name in rows:
        c = []
        for dG, L in ((10, 96), (15, 480)):
            c += [rng_(key, "pair_exposure", dG, L), rng_(key, "pair_capture", dG, L), rng_(key, "located_doppler_5km", dG, L), rng_(key, "located_pair_5km", dG, L)]
        out.append(f"{name} & " + " & ".join(c) + " \\\\")
    out += ["\\bottomrule", "\\end{tabular}", "\\end{table*}"]
    return "\n".join(out)


open("main_results.tex", "w").write(main_table())
open("stages.tex", "w").write(stage_table())
print(open("main_results.tex").read()); print(open("stages.tex").read())


def cell_table():
    """Cell-size sweep (weekly updates, no extra update after launches; row 'ours' in every run)."""
    runs = [(25, json.load(open("../../results/s18_cell25_result.json"))), (50, S),
            (100, json.load(open("../../results/s18_cell100_result.json")))]
    out = ["\\begin{table}[!t]", "\\centering",
           "\\caption{Effect of the cell side $a$ (96 bursts/day, $\\delta G=10$~dB, weekly updates). Located and chance level in \\% of days, given as located/chance.}",
           "\\label{tab:cell}", "\\setlength{\\tabcolsep}{3pt}", "\\begin{tabular}{lccccc}", "\\toprule",
           "$a$ & Site & min/day & $D=1$~km & $D=5$~km & $D=20$~km \\\\", "\\midrule"]
    for a, R in runs:
        for i, (s, lab) in enumerate(SITES):
            x = R[s]["ours_dG10_L96"]
            c = [f"{x[f'located_{d}km']*100:.1f}/{x[f'chance_{d}km']*100:.1f}" for d in (1, 5, 20)]
            first = f"{a}~km" if i == 0 else ""
            out.append(f"{first} & {lab} & {x['tx_min_per_day']:.0f} & " + " & ".join(c) + " \\\\")
        if a != 100:
            out.append("\\midrule")
    out += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    return "\n".join(out)


open("cell.tex", "w").write(cell_table())
print(open("cell.tex").read())

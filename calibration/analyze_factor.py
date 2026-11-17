"""LOP4P by rejection factor, under the settings of the patch (no local optimization, final polish),
against P3P under the same settings (ransac_factor, library built with measurement_hooks.diff).
Same definitions as analyze_final.py: every statistic is over all scenes; a scene without a pose
counts as 180 degrees.
    python3 analyze_factor.py factor_3sigma.csv factor_8px.csv
"""
import sys
import numpy as np

labels = [("k1", "1"), ("k2", "2"), ("k3", "3 (used)"), ("k5", "5"), ("k10", "10"), ("k1e9", "no rejection"),
          ("P3P_same_route", "P3P, same settings"), ("P3P_default", "P3P, USAC_DEFAULT")]
for fn in sys.argv[1:]:
    D = np.genfromtxt(fn, delimiter=",", names=True, dtype=None, encoding=None)
    rot = np.where(D["ok"] == 0, 180.0, D["rot_err_deg"])
    ref = D["time_ms"][D["method"] == "P3P_same_route"].mean()
    print("\n### %s, %d scenes\n" % (fn, (D["method"] == "k3").sum()))
    print("| factor | mean time | speed against P3P, same settings | rotation error, degrees: median / mean / 95% | above 5 degrees |")
    print("|---|---|---|---|---|")
    for m, label in labels:
        k = D["method"] == m
        print("| %s | %.2f ms | %.2f | %.3f / %.2f / %.2f | %.1f %% |" % (label, D["time_ms"][k].mean(), ref / D["time_ms"][k].mean(),
                                                                         np.median(rot[k]), rot[k].mean(), np.percentile(rot[k], 95), 100 * (rot[k] > 5).mean()))
    print("\nBy object (mean time; speed against P3P with the same settings; rotation error median / mean / 95%; above 5 degrees):\n")
    print("| factor | " + " | ".join(("cube", "square", "two lines", "two planes")) + " |")
    print("|---|---|---|---|---|")
    for m, label in labels:
        cells = []
        for kind in range(4):
            k = (D["method"] == m) & (D["kind"] == kind)
            r = (D["method"] == "P3P_same_route") & (D["kind"] == kind)
            if k.any():
                cells.append("%.2f ms; %.2f; %.3f / %.2f / %.2f; %.1f %%" % (D["time_ms"][k].mean(), D["time_ms"][r].mean() / D["time_ms"][k].mean(),
                             np.median(rot[k]), rot[k].mean(), np.percentile(rot[k], 95), 100 * (rot[k] > 5).mean()))
        print("| %s | %s |" % (label, " | ".join(cells)))
    cs = D["kind"] < 2
    ref = D["time_ms"][cs & (D["method"] == "P3P_same_route")].mean()
    print("\nCube and square only (the scenes of the earlier measurements): mean time; speed against P3P with the same settings; rotation error median / mean / 95%; above 5 degrees\n")
    print("| factor | cube and square |")
    print("|---|---|")
    for m, label in labels:
        k = cs & (D["method"] == m)
        print("| %s | %.2f ms; %.2f; %.3f / %.2f / %.2f; %.1f %% |" % (label, D["time_ms"][k].mean(), ref / D["time_ms"][k].mean(),
              np.median(rot[k]), rot[k].mean(), np.percentile(rot[k], 95), 100 * (rot[k] > 5).mean()))

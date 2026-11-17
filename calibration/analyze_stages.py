"""USAC's stages switched on and off, for both solvers (ransac_stages, library built with
measurement_hooks.diff). Same definitions as analyze_final.py: every statistic is over all scenes;
a scene without a pose counts as 180 degrees.
    python3 analyze_stages.py stages_3sigma.csv stages_8px.csv
"""
import sys
import numpy as np

names = [("1:3", "search + local optimization + final polish (USAC_DEFAULT)"), ("1:0", "search + local optimization"),
         ("0:7", "search + final polish, 7 rounds"), ("0:3", "search + final polish, 3 rounds (SOLVEPNP_LOP4P)"),
         ("0:1", "search + final polish, 1 round"), ("0:0", "search only")]
for fn in sys.argv[1:]:
    D = np.genfromtxt(fn, delimiter=",", names=True, dtype=None, encoding=None)
    rot = np.where(D["ok"] == 0, 180.0, D["rot_err_deg"])
    print("\n### %s, %d scenes\n" % (fn, (D["method"] == "P3P_1:3").sum()))
    print("| USAC stages | P3P: mean time; rotation error median / mean / 95%; above 5 degrees | LOP4P: the same | time ratio |")
    print("|---|---|---|---|")
    for cfg, label in names:
        cells, t = [], {}
        for meth in ("P3P", "LOP4P"):
            k = D["method"] == meth + "_" + cfg
            t[meth] = D["time_ms"][k].mean()
            cells.append("%.2f ms; %.3f / %.2f / %.2f deg; %.1f %%" % (t[meth], np.median(rot[k]), rot[k].mean(), np.percentile(rot[k], 95), 100 * (rot[k] > 5).mean()))
        print("| %s | %s | %s | %.2f |" % (label, cells[0], cells[1], t["P3P"] / t["LOP4P"]))
    print("\nBy object, for the stages of the two methods of the pull request (mean time; rotation error median / mean / 95%; above 5 degrees):\n")
    print("| object | P3P, all stages (USAC_DEFAULT) | P3P, search + polish | LOP4P, search + polish (SOLVEPNP_LOP4P) | LOP4P, all stages |")
    print("|---|---|---|---|---|")
    for kind, kname in enumerate(("cube", "square", "two lines", "two planes")):
        cells = []
        for m in ("P3P_1:3", "P3P_0:3", "LOP4P_0:3", "LOP4P_1:3"):
            k = (D["method"] == m) & (D["kind"] == kind)
            if k.any():
                cells.append("%.2f ms; %.3f / %.2f / %.2f deg; %.1f %%" % (D["time_ms"][k].mean(), np.median(rot[k]), rot[k].mean(), np.percentile(rot[k], 95), 100 * (rot[k] > 5).mean()))
        if cells:
            print("| %s | %s |" % (kname, " | ".join(cells)))
    # paired differences at equal settings
    rng = np.random.default_rng(0)
    for cfg in ("0:3", "1:3"):
        a, b = rot[D["method"] == "P3P_" + cfg], rot[D["method"] == "LOP4P_" + cfg]
        n = len(a); idx = rng.integers(0, n, (2000, n))
        dm = b[idx].mean(1) - a[idx].mean(1)
        print("%s: mean rotation error, LOP4P minus P3P: %+.3f (95%% interval %+.3f to %+.3f)" % (cfg, b.mean() - a.mean(), np.percentile(dm, 2.5), np.percentile(dm, 97.5)))
    a, b = rot[D["method"] == "P3P_1:3"], rot[D["method"] == "P3P_0:3"]
    n = len(a); idx = rng.integers(0, n, (2000, n)); dm = b[idx].mean(1) - a[idx].mean(1)
    print("P3P, effect of dropping local optimization on the mean rotation error: %+.3f (95%% interval %+.3f to %+.3f)" % (b.mean() - a.mean(), np.percentile(dm, 2.5), np.percentile(dm, 97.5)))

    # per object: the two solvers under equal stages, and the effect of local optimization, paired on the same scenes
    print("\nBy object, paired on the same scenes (rotation error, LOP4P minus P3P, or with minus without local optimization; 95% intervals from 2000 resamplings):\n")
    print("| object | stages | time of P3P / time of LOP4P | difference of the means, deg | of the 95% values, deg | of the share above 5 degrees, points |")
    print("|---|---|---|---|---|---|")
    p95 = lambda x: np.percentile(x, 95)
    above = lambda x: 100 * (x > 5).mean()
    for kind, kname in enumerate(("cube", "square", "two lines", "two planes", "cube and square", "all objects")):
        ksel = (D["kind"] == kind) if kind < 4 else (D["kind"] < 2) if kind == 4 else np.ones(len(D), bool)
        for cfg, label, ma, mb in (("0:3", "search + polish, LOP4P against P3P", "P3P_0:3", "LOP4P_0:3"),
                                   ("1:3", "all stages, LOP4P against P3P", "P3P_1:3", "LOP4P_1:3"),
                                   ("P3P", "P3P, search + polish against all stages", "P3P_1:3", "P3P_0:3")):
            ka, kb = ksel & (D["method"] == ma), ksel & (D["method"] == mb)
            a, b = rot[ka], rot[kb]
            n = len(a)
            if n == 0:
                continue
            idx = rng.integers(0, n, (2000, n))
            cells = []
            for st in (np.mean, p95, above):
                v = np.array([st(b[i]) - st(a[i]) for i in idx])
                cells.append("%+.3f (%+.3f to %+.3f)" % (st(b) - st(a), np.percentile(v, 2.5), np.percentile(v, 97.5)))
            print("| %s | %s | %.2f | %s |" % (kname, label, D["time_ms"][ka].mean() / D["time_ms"][kb].mean(), " | ".join(cells)))
    print("\nMean time per call, cube and square only (the scenes of the earlier measurements):\n")
    print("| USAC stages | P3P | LOP4P | ratio |")
    print("|---|---|---|---|")
    cs = D["kind"] < 2
    for cfg, label in names:
        ta, tb = D["time_ms"][cs & (D["method"] == "P3P_" + cfg)].mean(), D["time_ms"][cs & (D["method"] == "LOP4P_" + cfg)].mean()
        print("| %s | %.2f ms | %.2f ms | %.2f |" % (label, ta, tb, ta / tb))

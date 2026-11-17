# Distribution of the value returned by solveLOP4P (m * s^2 * f, in pixels) in units of the pixel noise sigma,
# from samples.csv ('sample_stats 2000 > samples.csv') in the current directory.
# A sample without a pose (all four object points on one line, which happens for two lines) has an
# infinite measure; it counts as rejected and enters the quantiles as +infinity.
import numpy as np
KINDS = ("cube", "square", "two lines", "two planes")   # the shapes of scenes.hpp
D = np.genfromtxt("samples.csv", delimiter=",", names=True)
# the "measure" column is the value solveLOP4P returns, already in pixels (m * s^2 * f); the raw
# measure m of the paper is that value divided by s^2 * f, with s the "spread" column
x = D["measure"] / D["sigma"]
raw = D["measure"] / (D["spread"] ** 2 * D["f"])
g = D["good"] == 1; b = ~g


def summary(sel, label):
    print("%s:" % label)
    print("  correct samples: median %.2f, q75 %.1f, q90 %.1f, q99 %.0f sigma" % tuple(np.quantile(x[sel & g], [.5, .75, .9, .99], method="lower")))
    print("  wrong samples:   q1 %.1f, q5 %.1f, q25 %.0f, median %.0f sigma" % tuple(np.quantile(x[sel & b], [.01, .05, .25, .5])))
    rows = []
    for f in (400, 800, 1600, 3200):
        for d in (3, 6, 12, 24):
            for sg in (0.25, 0.5, 1, 2):
                m = sel & (D["f"] == f) & (D["d"] == d) & (D["sigma"] == sg)
                if m.any():
                    rows.append((2 * f / d / sg, np.median(x[m & g]), (x[m & g] > 9).mean(), (x[m & b] > 9).mean()))
    rows = np.array(rows)
    big = rows[:, 0] >= 100
    print("  median by setting: %.2f to %.2f (%d settings); object >= 100 sigma across: %.2f to %.2f; smaller: %.2f to %.2f" % (
        rows[:, 1].min(), rows[:, 1].max(), len(rows), rows[big, 1].min(), rows[big, 1].max(), rows[~big, 1].min(), rows[~big, 1].max()))
    print("  rule 'measure > 9 sigma' (factor 3, threshold 3 sigma): correct rejected %.1f%% (%.1f%% to %.1f%% by setting); wrong rejected %.1f%% (%.1f%% to %.1f%%)" % (
        100 * (x[sel & g] > 9).mean(), 100 * rows[:, 2].min(), 100 * rows[:, 2].max(), 100 * (x[sel & b] > 9).mean(), 100 * rows[:, 3].min(), 100 * rows[:, 3].max()))
    print("  object >= 100 sigma across: correct rejected %.1f%% to %.1f%%; wrong rejected %.1f%% to %.1f%%" % (
        100 * rows[big, 2].min(), 100 * rows[big, 2].max(), 100 * rows[big, 3].min(), 100 * rows[big, 3].max()))
    nopose = ~np.isfinite(x[sel])
    if nopose.any():
        print("  samples without a pose: %.1f%%" % (100 * nopose.mean()))


summary(D["kind"] < 2, "cube and square (the shapes of the earlier measurements)")
for kind, name in enumerate(KINDS):
    summary(D["kind"] == kind, name)

gg = D[g]
for f, sg in ((800, 0.5), (1600, 1.0)):
    med = [np.median(raw[g][(gg["f"] == f) & (gg["sigma"] == sg) & (gg["d"] == d) & (gg["kind"] == 0)]) for d in (3, 6, 12, 24)]
    print("raw m, median, cube, f=%d sigma=%g: d=3 %.4f, d=12 %.4f (x%.1f); d=6 %.4f, d=24 %.4f (x%.1f)" % (f, sg, med[0], med[2], med[2] / med[0], med[1], med[3], med[3] / med[1]))
for sel, label in ((gg["kind"] < 2, "cube and square"), (gg["kind"] >= 0, "all shapes")):
    t = x[g][sel]; r = gg["rot_err_deg"][sel]; q = np.quantile(t, 0.9)
    print("%s, correct samples above the 90th percentile: own pose within 2 degrees in %.0f%%; below: %.0f%%" % (label, 100 * (r[t > q] < 2).mean(), 100 * (r[t <= q] < 2).mean()))
    rej = t > 9
    print("%s, correct samples rejected by the rule: own pose within 2 degrees in %.0f%%; kept: %.0f%%" % (label, 100 * (r[rej] < 2).mean(), 100 * (r[~rej] < 2).mean()))

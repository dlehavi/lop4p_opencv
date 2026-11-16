# Distribution of the value returned by solveLOP4P (m * s^2 * f, in pixels) in units of the pixel noise sigma,
# from samples.csv ('sample_stats 2000 > samples.csv') in the current directory.
import numpy as np
D = np.genfromtxt("samples.csv", delimiter=",", names=True)
x = D["measure"] * D["spread"] ** 2 * D["f"] / D["sigma"]
g = D["good"] == 1; b = ~g
print("correct samples: median %.2f, q75 %.1f, q90 %.1f, q99 %.0f sigma" % tuple(np.quantile(x[g], [.5, .75, .9, .99])))
print("wrong samples:   q1 %.1f, q5 %.1f, q25 %.0f, median %.0f sigma" % tuple(np.quantile(x[b], [.01, .05, .25, .5])))
rows = []
for kind in (0, 1):
    for f in (400, 800, 1600, 3200):
        for d in (3, 6, 12, 24):
            for sg in (0.25, 0.5, 1, 2):
                m = (D["kind"] == kind) & (D["f"] == f) & (D["d"] == d) & (D["sigma"] == sg)
                rows.append((2 * f / d / sg, np.median(x[m & g]), (x[m & g] > 9).mean(), (x[m & b] > 9).mean(), (x[m & g] > 6).mean(), (x[m & b] > 6).mean()))
rows = np.array(rows)
big = rows[:, 0] >= 100
print("median over the 128 settings: %.2f to %.2f; object >= 100 sigma across (%d settings): %.2f to %.2f; smaller (%d): %.2f to %.2f" % (
    rows[:, 1].min(), rows[:, 1].max(), big.sum(), rows[big, 1].min(), rows[big, 1].max(), (~big).sum(), rows[~big, 1].min(), rows[~big, 1].max()))
print("rule 'measure > 9 sigma' (factor 3, threshold 3 sigma): correct rejected %.1f%% pooled (%.1f%% to %.1f%% by setting); wrong rejected %.1f%% pooled (%.1f%% to %.1f%%)" % (
    100 * (x[g] > 9).mean(), 100 * rows[:, 2].min(), 100 * rows[:, 2].max(), 100 * (x[b] > 9).mean(), 100 * rows[:, 3].min(), 100 * rows[:, 3].max()))
print("  object >= 100 sigma across: correct rejected %.1f%% to %.1f%%; wrong rejected %.1f%% to %.1f%%" % (100 * rows[big, 2].min(), 100 * rows[big, 2].max(), 100 * rows[big, 3].min(), 100 * rows[big, 3].max()))
gg = D[g]
for f, sg in ((800, 0.5), (1600, 1.0)):
    med = [np.median(gg["measure"][(gg["f"] == f) & (gg["sigma"] == sg) & (gg["d"] == d) & (gg["kind"] == 0)]) for d in (3, 6, 12, 24)]
    print("raw m, median, cube, f=%d sigma=%g: d=3 %.4f, d=12 %.4f (x%.1f); d=6 %.4f, d=24 %.4f (x%.1f)" % (f, sg, med[0], med[2], med[2] / med[0], med[1], med[3], med[3] / med[1]))
t = x[g]; q = np.quantile(t, 0.9)
print("correct samples above the 90th percentile: own pose within 2 degrees in %.0f%%; below: %.0f%%" % (100 * (gg["rot_err_deg"][t > q] < 2).mean(), 100 * (gg["rot_err_deg"][t <= q] < 2).mean()))
rej = t > 9
print("correct samples rejected by the rule: own pose within 2 degrees in %.0f%%; kept: %.0f%%" % (100 * (gg["rot_err_deg"][rej] < 2).mean(), 100 * (gg["rot_err_deg"][~rej] < 2).mean()))

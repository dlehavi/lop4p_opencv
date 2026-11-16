"""Tables for the comparison of USAC_DEFAULT (P3P) with SOLVEPNP_LOP4P in solvePnPRansac.

Input: the CSV files written by ransac_final (one line per scene and method).
    python3 analyze_final.py final_eigen_3sigma.csv [more files ...]

Definitions, the same for every number:
  * rotation error: the angle between the estimated and the true rotation, in degrees;
  * translation error: |t - t_true| / |t_true|, in percent;
  * every statistic is over ALL scenes of the file. A scene without a pose would count as 180 degrees
    and 100 percent (none occurred in the files of the pull request);
  * median: half of the scenes are below; 95%: 19 of 20 scenes are below; mean: the average, which
    the few scenes with a grossly wrong pose dominate.
The 95% intervals of the differences come from resampling the scenes (2000 times), keeping the two
methods paired on the same scenes.
"""
import sys
import numpy as np

A, B = "P3P", "LOP4P"
NAMES = {A: "USAC_DEFAULT (P3P)", B: "SOLVEPNP_LOP4P"}


def three(x):
    return "%.3g / %.3g / %.3g" % (np.median(x), x.mean(), np.percentile(x, 95))


def load(fn):
    D = np.genfromtxt(fn, delimiter=",", names=True, dtype=None, encoding=None)
    out = {}
    for m in (A, B):
        d = D[D["method"] == m]
        nopose = d["ok"] == 0
        out[m] = dict(d=d, nopose=nopose, rot=np.where(nopose, 180.0, d["rot_err_deg"]),
                      trans=np.where(nopose, 100.0, 100 * d["trans_rel_err"]), time=d["time_ms"])
    assert (out[A]["d"]["scene"] == out[B]["d"]["scene"]).all()
    return out


def report(fn):
    R = load(fn)
    n = len(R[A]["rot"])
    print("\n### %s, %d scenes\n" % (fn, n))
    print("| | %s | %s |" % (NAMES[A], NAMES[B]))
    print("|---|---|---|")
    rows = [
        ("time per call, ms: median / mean / 95%", lambda r: three(r["time"])),
        ("rotation error, degrees: median / mean / 95%", lambda r: three(r["rot"])),
        ("translation error, %: median / mean / 95%", lambda r: three(r["trans"])),
        ("scenes with rotation error above 1 degree", lambda r: "%.1f %%" % (100 * (r["rot"] > 1).mean())),
        ("scenes with rotation error above 5 degrees", lambda r: "%.2f %%" % (100 * (r["rot"] > 5).mean())),
        ("scenes without a pose", lambda r: "%.2f %%" % (100 * r["nopose"].mean())),
        ("correct matches found, median", lambda r: "%.1f %%" % (100 * np.median(r["d"]["recall"]))),
        ("wrong matches among those returned, mean", lambda r: "%.2f %%" % (100 * (1 - r["d"]["precision"][~r["nopose"]]).mean())),
    ]
    for name, f in rows:
        print("| %s | %s | %s |" % (name, f(R[A]), f(R[B])))
    print("\nmean time ratio: %.2f" % (R[A]["time"].mean() / R[B]["time"].mean()))

    # differences with resampling intervals
    rng = np.random.default_rng(0)
    idx = rng.integers(0, n, (2000, n))
    def interval(stat):
        v = np.array([stat(R[B]["rot"][i]) - stat(R[A]["rot"][i]) for i in idx])
        return stat(R[B]["rot"]) - stat(R[A]["rot"]), np.percentile(v, 2.5), np.percentile(v, 97.5)
    for name, stat in (("mean", np.mean), ("median", np.median), ("95%", lambda x: np.percentile(x, 95)),
                       ("share above 5 degrees, points", lambda x: 100 * (x > 5).mean())):
        print("rotation error, LOP4P minus P3P, %s: %+.3f  (95%% interval %+.3f to %+.3f)" % ((name,) + interval(stat)))

    d = R[A]["d"]
    fa, fb = R[A]["rot"] > 5, R[B]["rot"] > 5
    print("\nscenes above 5 degrees: with both methods %d, only with P3P %d, only with LOP4P %d" % ((fa & fb).sum(), (fa & ~fb).sum(), (~fa & fb).sum()))

    print("\nBy the width of the object in the image, 2 f / distance, in units of the noise sigma")
    print("(rotation error, degrees: median / mean / 95%; share above 5 degrees):\n")
    print("| object across | scenes | %s | %s |" % (NAMES[A], NAMES[B]))
    print("|---|---|---|---|")
    width = 2 * d["f"] / d["d"] / d["sigma"]
    for lo, hi, label in ((0, 100, "below 100 sigma"), (100, 400, "100 to 400 sigma"), (400, 1e99, "above 400 sigma")):
        s = (width >= lo) & (width < hi)
        print("| %s | %d | %s; %.1f %% | %s; %.1f %% |" % (label, s.sum(), three(R[A]["rot"][s]), 100 * fa[s].mean(), three(R[B]["rot"][s]), 100 * fb[s].mean()))

    print("\nBy object and distance (rotation error, degrees: median / mean / 95%; share above 5 degrees):\n")
    print("| object | distance | %s | %s |" % (NAMES[A], NAMES[B]))
    print("|---|---|---|---|")
    for kind, kname in ((0, "cube"), (1, "flat square")):
        for dist in (3, 6, 12, 24):
            s = (d["kind"] == kind) & (d["d"] == dist)
            print("| %s | %d | %s; %.1f %% | %s; %.1f %% |" % (kname, dist, three(R[A]["rot"][s]), 100 * (R[A]["rot"][s] > 5).mean(),
                                                               three(R[B]["rot"][s]), 100 * (R[B]["rot"][s] > 5).mean()))
    print("\nBy noise and by share of wrong matches (rotation error, degrees: median / mean / 95%; mean time):\n")
    print("| scenes | %s | %s |" % (NAMES[A], NAMES[B]))
    print("|---|---|---|")
    for sg in (0.5, 2.0):
        s = d["sigma"] == sg
        print("| noise %.1f px | %s; %.2f ms | %s; %.2f ms |" % (sg, three(R[A]["rot"][s]), R[A]["time"][s].mean(), three(R[B]["rot"][s]), R[B]["time"][s].mean()))
    for o in (0.3, 0.5, 0.7):
        s = np.isclose(d["outliers"], o)
        print("| %.0f %% wrong matches | %s; %.2f ms | %s; %.2f ms |" % (100 * o, three(R[A]["rot"][s]), R[A]["time"][s].mean(), three(R[B]["rot"][s]), R[B]["time"][s].mean()))


for fn in sys.argv[1:]:
    report(fn)

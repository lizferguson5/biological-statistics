"""
Generate every figure used in Statistics for Biologists (companion reader).

Run from the project root:   python scripts/make_figures.py
Requires: numpy, scipy, matplotlib
Figures are written to images/ as PNG files. The rendered site only needs the
PNGs, so you do NOT need Python installed to publish the book.

Data marked "from Dytham" reproduce the example data sets in
Dytham (2011) Choosing and Using Statistics. Data marked "illustrative" were
simulated to match the book's descriptions or created for teaching.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from scipy import stats

OUT = os.path.join(os.path.dirname(__file__), "..", "images")
os.makedirs(OUT, exist_ok=True)

# ---- palette (validated reference palette, light mode) ----
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
VIOLET, RED, GREEN = "#6a4ce2", "#ec4647", "#008a17"
INK, INK2, GRID, LIGHT = "#191919", "#666666", "#e6e6e6", "#cce3fd"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "axes.titlesize": 12,
    "axes.titleweight": "bold", "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "axes.axisbelow": True, "legend.frameon": False,
    "figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight",
})
rng = np.random.default_rng(200)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), facecolor="white")
    plt.close(fig)
    print("wrote", name)


# =====================================================================
# UNIT 1
# =====================================================================

def fig_sampling():
    """Random vs stratified vs systematic vs nearest-individual bias."""
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.6))
    # clumped plant population
    centers = rng.uniform(1, 9, (6, 2))
    pts = np.vstack([c + rng.normal(0, 0.45, (25, 2)) for c in centers])
    pts = np.vstack([pts, rng.uniform(0, 10, (12, 2))])
    pts = pts[(pts >= 0).all(1) & (pts <= 10).all(1)]
    titles = ["Simple random", "Stratified random", "Systematic", "Nearest-plant (biased)"]
    for ax, t in zip(axes, titles):
        ax.scatter(pts[:, 0], pts[:, 1], s=9, color="#b5b5b5", zorder=1)
        ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
        for s in ax.spines.values():
            s.set_visible(True); s.set_color(INK2)
        ax.set_title(t, fontsize=11)
    q = 1.0
    # random
    for x, y in rng.uniform(0, 9, (8, 2)):
        axes[0].add_patch(Rectangle((x, y), q, q, fill=False, ec=BLUE, lw=2))
    # stratified: 4 strata, 2 each
    for sx in (0, 5):
        for sy in (0, 5):
            axes[1].add_patch(Rectangle((sx, sy), 5, 5, fill=False, ec=INK2, lw=1, ls="--"))
            for x, y in rng.uniform(0, 4, (2, 2)):
                axes[1].add_patch(Rectangle((sx + x, sy + y), q, q, fill=False, ec=BLUE, lw=2))
    # systematic grid
    for x in (1, 4, 7):
        for y in (1, 4, 7):
            axes[2].add_patch(Rectangle((x, y), q, q, fill=False, ec=BLUE, lw=2))
    # nearest individual to random points
    for p in rng.uniform(0, 10, (10, 2)):
        d = np.hypot(*(pts - p).T); k = d.argmin()
        axes[3].plot(*p, marker="x", color=INK2, ms=7, mew=2)
        axes[3].plot([p[0], pts[k, 0]], [p[1], pts[k, 1]], color=ORANGE, lw=1.5)
        axes[3].scatter(*pts[k], s=40, color=ORANGE, zorder=3, ec="white", lw=1)
    save(fig, "sampling-strategies.png")


def fig_latin_square():
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    colors = {"A": BLUE, "B": ORANGE, "C": AQUA, "D": VIOLET}
    sq = ["ABCD", "CADB", "DCBA", "BDAC"]
    ax = axes[0]
    for r, row in enumerate(sq):
        for c, l in enumerate(row):
            ax.add_patch(Rectangle((c, 3 - r), 0.94, 0.94, color=colors[l], alpha=0.85))
            ax.text(c + .47, 3 - r + .47, l, ha="center", va="center", color="white",
                    fontsize=16, fontweight="bold")
    ax.set_xlim(-.1, 4); ax.set_ylim(-.1, 4); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Latin square: each treatment once\nin every row and column")
    ax.annotate("", xy=(4.0, -0.35), xytext=(0, -0.35), annotation_clip=False,
                arrowprops=dict(arrowstyle="->", color=INK2))
    ax.text(2, -0.6, "soil-quality gradient", ha="center", color=INK2, fontsize=10)
    # stratified random assignment in batches
    ax = axes[1]
    batches = ["XZXYYZ", "ZXYXZY", "YYZXZX", "XZYZYX", "ZXXZYY"]
    c3 = {"X": BLUE, "Y": ORANGE, "Z": AQUA}
    for b, col in enumerate(batches):
        for i, l in enumerate(col):
            ax.add_patch(Rectangle((b * 1.15, 5 - i), 0.95, 0.9, color=c3[l], alpha=0.85))
            ax.text(b * 1.15 + .475, 5 - i + .45, l, ha="center", va="center",
                    color="white", fontsize=13, fontweight="bold")
        ax.text(b * 1.15 + .475, 6.2, f"Batch {b+1}", ha="center", fontsize=9, color=INK2)
    ax.set_xlim(-.1, 5.8); ax.set_ylim(-.1, 6.6); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Stratified random assignment:\neach treatment twice per batch, order random")
    save(fig, "latin-square-batches.png")


def fig_accuracy_precision():
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.4))
    cases = [("Accurate & precise", 0, 0.15), ("Precise, not accurate", 0.55, 0.12),
             ("Accurate, not precise", 0, 0.45), ("Neither", 0.5, 0.45)]
    for ax, (t, off, sd) in zip(axes, cases):
        for r, c in zip([1, .67, .33], ["#eaf2fd", "#cce3fd", "#9dc8f7"]):
            ax.add_patch(plt.Circle((0, 0), r, color=c, ec=INK2, lw=.8))
        ax.plot(0, 0, "+", color=INK, ms=12, mew=2)
        p = rng.normal([off, off * .6], sd, (8, 2))
        ax.scatter(p[:, 0], p[:, 1], color=ORANGE, s=45, ec="white", lw=1, zorder=3)
        ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.1); ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(t, fontsize=11)
    save(fig, "accuracy-precision.png")


def fig_spatial_patterns():
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    n = 100
    clumped = np.vstack([c + rng.normal(0, .35, (20, 2)) for c in rng.uniform(1.5, 8.5, (5, 2))])
    random = rng.uniform(0, 10, (n, 2))
    g = np.linspace(.5, 9.5, 10)
    uniform = np.array([(x, y) for x in g for y in g]) + rng.normal(0, .12, (n, 2))
    sets = [(clumped, "Clumped (aggregated)", "variance > mean"),
            (random, "Random (Poisson)", "variance ≈ mean"),
            (uniform, "Uniform (ordered)", "variance < mean")]
    for ax, (p, t, sub) in zip(axes, sets):
        counts = np.histogram2d(p[:, 0], p[:, 1], bins=5, range=[[0, 10], [0, 10]])[0]
        for v in np.arange(0, 11, 2):
            ax.axvline(v, color=GRID, lw=1); ax.axhline(v, color=GRID, lw=1)
        ax.scatter(p[:, 0], p[:, 1], s=14, color=BLUE)
        ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
        ax.set_title(f"{t}\n{sub}", fontsize=11)
        ax.set_xlabel(f"25 quadrats: mean = {counts.mean():.1f}, variance = {counts.var(ddof=1):.1f}",
                      fontsize=9, color=INK2)
    save(fig, "spatial-patterns.png")


def fig_thrush():
    k = np.arange(6)[::-1]
    exp = [15, 75, 150, 150, 75, 15]; obs = [21, 76, 138, 142, 80, 23]
    labels = [f"{f}F : {5-f}M" for f in k]
    x = np.arange(6); w = .38
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.bar(x - w/2 - .01, exp, w, color=LIGHT, ec=BLUE, lw=1.5, label="Expected (binomial, p = 0.5)")
    ax.bar(x + w/2 + .01, obs, w, color=BLUE, label="Observed")
    ax.set_xticks(x, labels); ax.set_ylabel("Number of broods")
    ax.set_xlabel("Brood composition (5 fledglings)")
    ax.set_title("Song thrush broods: observed vs. binomial expectation (n = 480)")
    ax.set_ylim(0, 200); ax.legend(loc="upper left", ncol=2)
    save(fig, "thrush-binomial.png")


def fig_normal_rule():
    x = np.linspace(-4, 4, 600); y = stats.norm.pdf(x)
    fig, ax = plt.subplots(figsize=(9, 4.2))
    for k, c, lab in [(3, "#e3eefc", "99.7%"), (2, "#b6d5f8", "95%"), (1, "#6aabf1", "68%")]:
        m = (x >= -k) & (x <= k)
        ax.fill_between(x[m], y[m], color=c)
    ax.plot(x, y, color=INK, lw=2)
    for k, lab, yy in [(1, "68% within ±1 SD", .30), (2, "95% within ±2 SD (±1.96 exactly)", .12),
                       (3, "99.7% within ±3 SD", .035)]:
        ax.annotate("", xy=(k, yy), xytext=(-k, yy), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2))
        ax.text(0, yy + .012, lab, ha="center", fontsize=10, color=INK,
                bbox=dict(fc="white", ec="none", pad=1, alpha=.85))
    ax.set_xticks(range(-3, 4), ["μ−3σ", "μ−2σ", "μ−σ", "μ", "μ+σ", "μ+2σ", "μ+3σ"])
    ax.set_yticks([]); ax.grid(False); ax.spines["left"].set_visible(False)
    ax.set_title("The normal distribution and the 68–95–99.7 rule")
    save(fig, "normal-empirical-rule.png")


def fig_skew():
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharey=False)
    data = [(-stats.gamma.rvs(1.6, size=5000, random_state=1) * 2.5 + 25, "Left (negative) skew"),
            (stats.norm.rvs(12, 3, size=5000, random_state=2), "Symmetric (no skew)"),
            (stats.gamma.rvs(1.6, size=5000, random_state=3) * 2.5 + 1, "Right (positive) skew")]
    for ax, (d, t) in zip(axes, data):
        ax.hist(d, bins=40, color=LIGHT, ec="white")
        mean, med = d.mean(), np.median(d)
        h, e = np.histogram(d, bins=40); mode = (e[h.argmax()] + e[h.argmax() + 1]) / 2
        top = h.max()
        for v, c, lab, ls in [(mode, AQUA, "mode", ":"), (med, ORANGE, "median", "--"), (mean, BLUE, "mean", "-")]:
            ax.axvline(v, color=c, lw=2, ls=ls, label=lab)
        ax.set_title(t); ax.set_yticks([]); ax.grid(False); ax.spines["left"].set_visible(False)
    axes[2].legend(loc="upper right")
    save(fig, "skewness.png")


def fig_t_vs_normal():
    x = np.linspace(-5, 5, 500)
    fig, ax = plt.subplots(figsize=(8.5, 4))
    ax.plot(x, stats.norm.pdf(x), color=INK, lw=2.2, label="Normal (df = ∞)")
    for df, c in [(1, ORANGE), (3, AQUA), (10, BLUE)]:
        ax.plot(x, stats.t.pdf(x, df), color=c, lw=2, label=f"t, df = {df}")
    ax.set_title("The t-distribution has fatter tails when samples are small")
    ax.set_ylabel("Density"); ax.set_xlabel("Standardized value")
    ax.legend()
    save(fig, "t-vs-normal.png")


def fig_clt():
    parent = stats.expon.rvs(scale=4, size=20000, random_state=5)  # e.g. parasite load
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    axes[0].hist(parent, bins=50, color=LIGHT, ec="white")
    axes[0].set_title("Individual hosts\n(strongly right-skewed)"); axes[0].set_xlabel("Parasites per host")
    for ax, n in zip(axes[1:], (5, 30)):
        means = stats.expon.rvs(scale=4, size=(4000, n), random_state=n).mean(1)
        ax.hist(means, bins=45, color=BLUE, ec="white", alpha=.9)
        ax.set_title(f"Means of 4,000 samples, n = {n}"); ax.set_xlabel("Sample mean")
    for ax in axes:
        ax.set_yticks([]); ax.spines["left"].set_visible(False)
    save(fig, "central-limit.png")


def fig_ci_coverage():
    mu, sd, n = 120, 15, 12  # e.g. systolic blood pressure
    fig, ax = plt.subplots(figsize=(8.5, 5))
    rs = np.random.default_rng(6)
    miss = 0
    for i in range(25):
        s = rs.normal(mu, sd, n); m = s.mean(); h = stats.t.ppf(.975, n - 1) * s.std(ddof=1) / np.sqrt(n)
        hit = (m - h <= mu <= m + h); miss += (not hit)
        c = BLUE if hit else RED
        ax.plot([m - h, m + h], [i, i], color=c, lw=2.2, solid_capstyle="round")
        ax.plot(m, i, "o", color=c, ms=6, mec="white")
    ax.axvline(mu, color=INK, lw=1.5, ls="--")
    ax.text(mu + .5, -1.6, "true population mean (μ)", ha="left", fontsize=10)
    ax.set_ylim(-2.3, 25)
    ax.set_yticks([]); ax.set_xlabel("Systolic blood pressure (mmHg)")
    ax.set_title(f"25 samples (n = 12 each) and their 95% CIs: {25-miss} capture μ, {miss} miss (red)")
    save(fig, "ci-coverage.png")


def fig_boxplot_anatomy():
    d = np.array([3, 4, 4, 4, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 7, 7, 7, 8, 8, 8, 8, 8, 8, 9, 9, 10, 10, 11, 14, 15])
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.boxplot(d, widths=.35, patch_artist=True,
               boxprops=dict(facecolor=LIGHT, edgecolor=BLUE, lw=2),
               medianprops=dict(color=INK, lw=3), whiskerprops=dict(color=BLUE, lw=2),
               capprops=dict(color=BLUE, lw=2), flierprops=dict(marker="o", mfc=ORANGE, mec="white", ms=9))
    q1, med, q3 = np.percentile(d, [25, 50, 75])
    notes = [(15, "outliers (> 1.5 × IQR beyond the box)"), (q3, f"upper quartile, Q3 = {q3:g}"),
             (med, f"median = {med:g}"), (q1, f"lower quartile, Q1 = {q1:g}"), (3, "smallest value within 1.5 × IQR")]
    for y, t in notes:
        ax.annotate(t, xy=(1.2, y), xytext=(1.45, y), va="center", fontsize=10,
                    arrowprops=dict(arrowstyle="-", color=INK2))
    ax.text(0.62, (q1 + q3) / 2, "box = IQR\n(middle 50%)", ha="right", va="center", fontsize=10, color=INK2)
    ax.set_xlim(.4, 2.4); ax.set_xticks([]); ax.set_ylabel("Number of bird species seen")
    ax.set_title("Anatomy of a box-and-whisker plot")
    save(fig, "boxplot-anatomy.png")


def fig_bar_hist_pie():
    fig = plt.figure(figsize=(14, 4.2))
    a1 = fig.add_subplot(1, 3, 1)
    birds = rng.negative_binomial(8, .55, 400); birds = birds[birds <= 14]
    v, c = np.unique(birds, return_counts=True)
    a1.bar(v, c, width=.7, color=BLUE)
    a1.set_xticks(range(0, 15)); a1.set_xlabel("Bird species seen in 15 min"); a1.set_ylabel("Frequency")
    a1.set_title("Bar chart: discrete data\n(gaps between bars)")
    a2 = fig.add_subplot(1, 3, 2)
    elytra = np.concatenate([rng.normal(15, 3.2, 480), rng.normal(23, 2.5, 109)])
    a2.hist(elytra, bins=np.arange(4.55, 33.1, 1.5), color=BLUE, ec="white", lw=.5)
    a2.set_xlabel("Elytron length (mm)"); a2.set_ylabel("Frequency")
    a2.set_title("Histogram: continuous data\n(no gaps, ~12–20 classes)")
    a3 = fig.add_subplot(1, 3, 3)
    a3.pie([88, 80, 22, 10], labels=["O", "A", "B", "AB"], colors=[BLUE, ORANGE, AQUA, VIOLET],
           startangle=90, counterclock=False, wedgeprops=dict(ec="white", lw=2),
           textprops=dict(fontsize=12))
    a3.set_title("Pie chart: categories with no order\n(blood groups, n = 200)")
    save(fig, "bar-hist-pie.png")


def fig_modality():
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.4))
    ds = [rng.normal(50, 8, 3000),
          np.concatenate([rng.normal(35, 5, 1500), rng.normal(65, 5, 1500)]),
          np.concatenate([rng.normal(20, 4, 1000), rng.normal(45, 5, 1200), rng.normal(72, 6, 800)])]
    for ax, d, t in zip(axes, ds, ["Unimodal", "Bimodal (e.g., two sexes or species)",
                                   "Multimodal (e.g., three age cohorts)"]):
        ax.hist(d, bins=45, color=BLUE, ec="white", lw=.4)
        ax.set_title(t); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xticks([])
        ax.grid(False)
    save(fig, "modality.png")


def fig_moth():
    m = rng.normal(1.28, .08, 40); f = rng.normal(1.55, .10, 40)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
    axes[0].boxplot([m, f], widths=.45, patch_artist=True,
                    boxprops=dict(facecolor=LIGHT, edgecolor=BLUE, lw=2), medianprops=dict(color=INK, lw=2.5),
                    whiskerprops=dict(color=BLUE, lw=1.5), capprops=dict(color=BLUE, lw=1.5),
                    flierprops=dict(marker="o", mfc=ORANGE, mec="white"))
    axes[0].set_xticks([1, 2], ["Male", "Female"]); axes[0].set_title("Box plots: median, IQR, range")
    axes[0].set_ylabel("Wing length (cm)")
    for i, d in enumerate([m, f], 1):
        h = stats.t.ppf(.975, len(d) - 1) * stats.sem(d)
        axes[1].errorbar(i, d.mean(), yerr=h, fmt="s", color=BLUE, ms=9, capsize=8, lw=2, mew=2)
        axes[1].scatter(np.full(len(d), i) + rng.uniform(-.18, .18, len(d)) + .35, d, s=10, color="#b5b5b5")
    axes[1].set_xticks([1, 2], ["Male", "Female"]); axes[1].set_xlim(.5, 2.8)
    axes[1].set_title("Mean ± 95% confidence interval")
    for ax in axes:
        ax.set_xlabel("Sex (factor variable)")
    save(fig, "moth-boxplot-ci.png")


def fig_scatter_lessons():
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    # 1 pH vs rainfall two sites
    for site, c, mu in [("Site 1", BLUE, 8.5), ("Site 2", ORANGE, 5.5)]:
        axes[0].scatter(rng.uniform(98, 132, 18), rng.normal(mu, .9, 18), color=c, s=45,
                        ec="white", lw=1, label=site)
    axes[0].set_xlabel("Rainfall (mm)"); axes[0].set_ylabel("Stream pH"); axes[0].legend()
    axes[0].set_title("Multiple scatterplot: two sites")
    # 2 misleading trend line
    x = rng.uniform(1, 3, 20); y = 112 + 3 * x + rng.normal(0, 11, 20)
    axes[1].scatter(x, y, color=BLUE, s=45, ec="white", lw=1)
    b, a = np.polyfit(x, y, 1); xx = np.array([1, 3])
    axes[1].plot(xx, a + b * xx, color=RED, lw=2)
    r, p = stats.pearsonr(x, y)
    axes[1].set_title(f"A trend line draws the eye…\n(r = {r:.2f}, P = {p:.2f}, not significant)")
    axes[1].set_xlabel("Diversity index before event"); axes[1].set_ylabel("Biomass recovery (%)")
    # 3 truncated axis
    yr = np.arange(2015, 2025); nit = 2.00 + .012 * (yr - 2015) + rng.normal(0, .004, 10)
    axes[2].plot(yr, nit, color=BLUE, lw=2, marker="o")
    axes[2].set_ylim(1.99, 2.12); axes[2].set_title("…and so does a truncated y-axis\n(a 5% change looks huge)")
    axes[2].set_xlabel("Year"); axes[2].set_ylabel("Lake nitrate (mg/L)")
    save(fig, "scatter-lessons.png")


# =====================================================================
# UNIT 3
# =====================================================================

def fig_transform():
    # right-skewed bacterial counts (CFU) -> log10
    d = stats.lognorm.rvs(s=.9, scale=2000, size=300, random_state=8)
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    axes[0].hist(d, bins=30, color=LIGHT, ec=BLUE)
    axes[0].set_title("Raw: bacterial colony counts (CFU/mL)"); axes[0].set_xlabel("CFU/mL")
    axes[1].hist(np.log10(d), bins=30, color=BLUE, ec="white")
    axes[1].set_title("After log₁₀ transformation"); axes[1].set_xlabel("log₁₀(CFU/mL)")
    for ax in axes:
        ax.set_ylabel("Frequency")
    save(fig, "log-transform.png")


def fig_ranks():
    a = np.array([3.1, 3.8, 4.0, 4.4, 5.2]); b = np.array([4.6, 5.9, 6.3, 7.0, 41.0])
    allv = np.concatenate([a, b]); ranks = stats.rankdata(allv)
    fig, ax = plt.subplots(figsize=(10, 2.8))
    for i, (v, r) in enumerate(zip(allv, ranks)):
        c = BLUE if i < 5 else ORANGE
        ax.scatter(r, 0, s=600, color=c, ec="white", lw=2, zorder=3)
        ax.text(r, 0, f"{int(r)}", ha="center", va="center", color="white", fontweight="bold")
        ax.text(r, .5, f"{v:g}", ha="center", fontsize=10, color=INK2)
    ax.text(.2, .5, "value:", ha="right", fontsize=10, color=INK2)
    ax.text(.2, 0, "rank:", ha="right", va="center", fontsize=10, color=INK2)
    ax.set_xlim(-.6, 11); ax.set_ylim(-.6, 1); ax.axis("off")
    ax.set_title("Ranking tames the outlier: 41.0 simply becomes rank 10", fontsize=12)
    ax.scatter([], [], color=BLUE, s=80, label="Control wells"); ax.scatter([], [], color=ORANGE, s=80, label="Treated wells")
    ax.legend(loc="lower right", ncol=2)
    save(fig, "ranking.png")


GRAIN = {"Premier": [24.5, 23.4, 22.1, 25.3, 23.4], "Super": [26.4, 27.0, 25.2, 25.8, 27.1],
         "Dupa": [25.5, 25.7, 26.8, 27.3, 26.0]}


def fig_anova_partition():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    cols = [BLUE, ORANGE, AQUA]
    allv = np.concatenate(list(GRAIN.values())); gm = allv.mean()
    for ax, mode in zip(axes, ["within", "between"]):
        xpos = 0
        for (name, v), c in zip(GRAIN.items(), cols):
            xs = xpos + np.arange(5) * .3
            m = np.mean(v)
            ax.scatter(xs, v, color=c, s=55, ec="white", lw=1, zorder=3)
            ax.plot([xs[0] - .15, xs[-1] + .15], [m, m], color=c, lw=2.5)
            if mode == "within":
                for x, y in zip(xs, v):
                    ax.plot([x, x], [m, y], color=c, lw=1.2, alpha=.8)
            else:
                ax.annotate("", xy=(xs[2], m), xytext=(xs[2], gm),
                            arrowprops=dict(arrowstyle="->", color=c, lw=2))
            ax.text(xs[2], 21.6, name, ha="center", fontsize=11)
            xpos += 2
        ax.axhline(gm, color=INK2, ls="--", lw=1.3)
        ax.set_xticks([]); ax.set_ylim(21.3, 28)
    axes[0].text(5.6, gm + .1, "grand mean", fontsize=9, color=INK2, ha="right")
    axes[0].set_title("Within-group variation\n(scatter around each group's own mean)")
    axes[1].set_title("Between-group variation\n(group means vs. the grand mean)")
    axes[0].set_ylabel("Grain size (mg)")
    save(fig, "anova-partition.png")


def fig_anova_letters():
    names = ["Premier", "Super", "Dupa"]
    means = [np.mean(GRAIN[n]) for n in names]
    cis = [stats.t.ppf(.975, 4) * stats.sem(GRAIN[n]) for n in names]
    fig, ax = plt.subplots(figsize=(6.5, 4.4))
    ax.bar(range(3), means, width=.55, color=[LIGHT, BLUE, BLUE], ec=BLUE, lw=1.5)
    ax.errorbar(range(3), means, yerr=cis, fmt="none", ecolor=INK, capsize=8, lw=1.5)
    for i, (m, h, l) in enumerate(zip(means, cis, ["a", "b", "b"])):
        ax.text(i, m + h + .25, l, ha="center", fontsize=15, fontweight="bold")
    ax.set_ylim(20, 29); ax.set_xticks(range(3), names)
    ax.set_ylabel("Mean grain size (mg) ± 95% CI"); ax.set_xlabel("Cultivar (factor variable)")
    ax.set_title("Same letter = not significantly different\n(Tukey HSD after one-way ANOVA)")
    ax.text(2.45, 20.3, "y-axis starts at 20 mg", fontsize=8, color=INK2, ha="right")
    save(fig, "anova-letters.png")


def fig_f_dist():
    x = np.linspace(0, 15, 600); y = stats.f.pdf(x, 2, 12)
    crit = stats.f.ppf(.95, 2, 12)
    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    ax.plot(x, y, color=INK, lw=2); ax.fill_between(x[x >= crit], y[x >= crit], color=ORANGE, alpha=.6)
    ax.axvline(11.88, color=BLUE, lw=2.5)
    ax.text(11.88, .5, " our F = 11.88\n P = 0.0014", color=BLUE, fontsize=10, va="top")
    ax.text(crit + .2, .12, f"top 5%\n(F > {crit:.2f})", color=INK, fontsize=9)
    ax.set_title("F-distribution with 2 and 12 degrees of freedom")
    ax.set_xlabel("F-ratio = (between-group variance) ÷ (within-group variance)"); ax.set_yticks([])
    save(fig, "f-distribution.png")


def fig_correlation_gallery():
    fig, axes = plt.subplots(1, 6, figsize=(15, 2.8))
    for ax, r in zip(axes, [-.95, -.6, 0, .3, .7, .97]):
        cov = [[1, r], [r, 1]]
        d = np.random.default_rng(int((r + 1) * 100)).multivariate_normal([0, 0], cov, 120)
        ax.scatter(d[:, 0], d[:, 1], s=10, color=BLUE)
        ax.set_title(f"r = {r:+.2f}".replace("+0.00", "0"), fontsize=12)
        ax.set_xticks([]); ax.set_yticks([])
    # nonlinear trap
    save(fig, "correlation-gallery.png")


def fig_corr_traps():
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    x = np.linspace(-3, 3, 60); y = x ** 2 + rng.normal(0, .6, 60)
    axes[0].scatter(x, y, color=BLUE, s=20)
    axes[0].set_title(f"Strong relationship, r ≈ {stats.pearsonr(x, y)[0]:.2f}\n(curved, not linear)")
    axes[0].set_xlabel("Water temperature (deviation from optimum, °C)"); axes[0].set_ylabel("Metabolic stress")
    x2 = np.concatenate([rng.normal(5, 1, 25), [14]]); y2 = np.concatenate([rng.normal(5, 1, 25), [14]])
    r_all = stats.pearsonr(x2, y2)[0]; r_no = stats.pearsonr(x2[:-1], y2[:-1])[0]
    axes[1].scatter(x2[:-1], y2[:-1], color=BLUE, s=20); axes[1].scatter(x2[-1], y2[-1], color=ORANGE, s=60)
    axes[1].set_title(f"One outlier: r = {r_all:.2f} with it,\nr = {r_no:.2f} without it")
    axes[1].set_xlabel("Variable X"); axes[1].set_ylabel("Variable Y")
    save(fig, "correlation-traps.png")


def fig_penguins():
    f = np.array([17.1, 18.5, 19.7, 16.2, 21.3, 19.6]); m = np.array([16.5, 17.4, 17.3, 16.8, 19.5, 18.3])
    fig, ax = plt.subplots(figsize=(6, 4.6))
    ax.scatter(f, m, s=80, color=BLUE, ec="white", lw=1.5, zorder=3)
    for i, (a, b) in enumerate(zip(f, m), 1):
        ax.text(a + .12, b + .05, f"pair {i}", fontsize=9, color=INK2)
    ax.set_xlabel("Female leg-bone length (mm)"); ax.set_ylabel("Male leg-bone length (mm)")
    ax.set_title("Adélie penguin pairs (n = 6)\nPearson r = 0.88, P = 0.020")
    save(fig, "penguins.png")


PH = np.repeat([0.6, 0.8, 1.0, 1.2, 1.4, 1.6], 4)
UPTAKE = np.array([[11.32, 11.31, 11.22, 11.23], [11.29, 11.22, 11.18, 11.21], [11.37, 11.40, 11.38, 11.37],
                   [11.32, 11.31, 11.35, 11.32], [11.32, 11.36, 11.40, 11.35], [11.49, 11.52, 11.38, 11.49]]).ravel()


def fig_regression():
    res = stats.linregress(PH, UPTAKE)
    n = len(PH); xx = np.linspace(.6, 1.6, 100); yhat = res.intercept + res.slope * xx
    resid = UPTAKE - (res.intercept + res.slope * PH); s = np.sqrt((resid ** 2).sum() / (n - 2))
    sxx = ((PH - PH.mean()) ** 2).sum(); tq = stats.t.ppf(.975, n - 2)
    ci = tq * s * np.sqrt(1 / n + (xx - PH.mean()) ** 2 / sxx)
    pi = tq * s * np.sqrt(1 + 1 / n + (xx - PH.mean()) ** 2 / sxx)
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    ax.fill_between(xx, yhat - pi, yhat + pi, color="#eef4fd", label="95% prediction interval")
    ax.fill_between(xx, yhat - ci, yhat + ci, color="#b6d5f8", label="95% confidence band for the line")
    ax.plot(xx, yhat, color=BLUE, lw=2.5, label="best-fit line")
    ax.scatter(PH, UPTAKE, color=INK, s=30, zorder=3, label="observations")
    ax.set_xlabel("Stomach pH (set by researcher)"); ax.set_ylabel("Drug uptake (mg/h)")
    ax.set_title(f"uptake = {res.intercept:.3f} + {res.slope:.3f} × pH     r² = {res.rvalue**2:.3f}, P < 0.001")
    ax.legend(loc="upper left", fontsize=9)
    save(fig, "regression-uptake.png")


def fig_residual_anatomy():
    x = np.array([1, 2, 3, 4, 5, 6, 7, 8]); y = np.array([2.1, 3.9, 3.6, 5.8, 6.1, 7.9, 7.2, 9.6])
    b, a = np.polyfit(x, y, 1)
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.plot([.5, 8.5], [a + b * .5, a + b * 8.5], color=BLUE, lw=2.5)
    for xi, yi in zip(x, y):
        ax.plot([xi, xi], [a + b * xi, yi], color=ORANGE, lw=2)
    ax.scatter(x, y, color=INK, s=45, zorder=3)
    ax.annotate("residual = observed − predicted", xy=(3, (3.6 + a + b * 3) / 2), xytext=(3.6, 2.4),
                arrowprops=dict(arrowstyle="->", color=ORANGE), fontsize=10)
    ax.set_xlabel("Predictor (x)"); ax.set_ylabel("Response (y)"); ax.set_title("Residuals are vertical distances to the line")
    save(fig, "residuals-anatomy.png")


def fig_residual_patterns():
    x = np.linspace(1, 10, 80)
    cases = [("Good: random scatter", rng.normal(0, 1, 80)),
             ("Curvature: try a curve", (x - 5.5) ** 2 / 3 - 2.5 + rng.normal(0, .6, 80)),
             ("Heteroskedasticity: fan shape", rng.normal(0, 1, 80) * x / 3)]
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.5), sharey=True)
    for ax, (t, r) in zip(axes, cases):
        ax.scatter(x, r, s=16, color=BLUE); ax.axhline(0, color=INK, lw=1.2)
        ax.set_title(t); ax.set_xlabel("Predicted value (or x)")
    axes[0].set_ylabel("Residual")
    save(fig, "residual-patterns.png")


def fig_extrapolation():
    x = np.linspace(0, 40, 200); y = 40 * x / (12 + x)  # saturating enzyme kinetics
    xs = np.array([2, 3, 4, 5, 6, 7, 8]); ys = 40 * xs / (12 + xs) + rng.normal(0, .5, 7)
    b, a = np.polyfit(xs, ys, 1)
    fig, ax = plt.subplots(figsize=(7.5, 4))
    ax.plot(x, y, color=INK2, lw=1.5, ls=":", label="true (unknown) relationship")
    ax.plot(xs, a + b * xs, color=BLUE, lw=2.5, label="fitted line, within data")
    ax.plot([8, 40], [a + b * 8, a + b * 40], color=RED, lw=2, ls="--", label="extrapolated (wrong!)")
    ax.scatter(xs, ys, color=INK, zorder=3)
    ax.set_xlabel("Substrate concentration (mM)"); ax.set_ylabel("Reaction rate (µmol/min)")
    ax.set_title("Don't predict beyond the range of your data"); ax.legend(fontsize=9)
    save(fig, "extrapolation.png")


# =====================================================================
# UNIT 4
# =====================================================================
STREAM = np.array([[10, 8, 2, 7], [2, 6, 10, 5]])
BEDS = ["Weed-choked", "Some weeds", "Shingle", "Silt"]


def fig_chisq_dist():
    x = np.linspace(0, 20, 500)
    fig, ax = plt.subplots(figsize=(8.5, 3.8))
    for df, c in [(1, ORANGE), (3, BLUE), (5, AQUA), (9, VIOLET)]:
        ax.plot(x, stats.chi2.pdf(x, df), color=c, lw=2, label=f"df = {df}")
    crit = stats.chi2.ppf(.95, 3); m = x >= crit
    ax.fill_between(x[m], stats.chi2.pdf(x[m], 3), color=BLUE, alpha=.25)
    ax.text(crit + .3, .05, f"top 5% for df = 3\n(χ² > {crit:.2f})", fontsize=9)
    ax.set_ylim(0, .5); ax.set_yticks([]); ax.set_xlabel("χ² value"); ax.legend()
    ax.set_title("Chi-square distributions are right-skewed and start at 0")
    save(fig, "chisq-distribution.png")


def fig_stream_obs_exp():
    E = stats.chi2_contingency(STREAM).expected_freq
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
    x = np.arange(4); w = .38
    for ax, i, t in zip(axes, [0, 1], ["Slow-flowing sections", "Fast-flowing sections"]):
        ax.bar(x - w/2 - .01, E[i], w, color=LIGHT, ec=BLUE, lw=1.5, label="Expected if independent")
        ax.bar(x + w/2 + .01, STREAM[i], w, color=BLUE, label="Observed")
        ax.set_xticks(x, BEDS); ax.set_title(t)
    axes[0].set_ylabel("Number of stream sections"); axes[0].legend(loc="upper right")
    save(fig, "stream-obs-exp.png")


def fig_gof():
    labels = ["Purple, long", "Purple, round", "Red, long", "Red, round"]
    obs = [284, 21, 21, 55]; ratio = np.array([9, 3, 3, 1]); exp = ratio / 16 * sum(obs)
    x = np.arange(4); w = .38
    fig, ax = plt.subplots(figsize=(8.5, 4))
    ax.bar(x - w/2 - .01, exp, w, color=LIGHT, ec=BLUE, lw=1.5, label="Expected (9:3:3:1)")
    ax.bar(x + w/2 + .01, obs, w, color=BLUE, label="Observed")
    ax.set_xticks(x, labels); ax.set_ylabel("Number of F₂ plants"); ax.legend()
    ax.set_title("Sweet pea F₂ (flower color × pollen shape): does it match 9:3:3:1?")
    save(fig, "gof-dihybrid.png")


def fig_contingency_bars():
    # Sea star wasting: warm vs cool sites
    t = np.array([[18, 32], [6, 44]])
    prop = t / t.sum(1, keepdims=True)
    fig, ax = plt.subplots(figsize=(8, 3.2))
    for i, (lab, p) in enumerate(zip(["Warm sites", "Cool sites"], prop)):
        ax.barh(i, p[0], color=ORANGE, height=.55, ec="white", lw=2)
        ax.barh(i, p[1], left=p[0], color=LIGHT, height=.55, ec="white", lw=2)
        ax.text(p[0] / 2, i, f"wasting\n{p[0]:.0%}", ha="center", va="center", fontsize=10)
        ax.text(p[0] + p[1] / 2, i, f"healthy {p[1]:.0%}", ha="center", va="center", fontsize=10)
    ax.set_yticks([0, 1], ["Warm sites (n = 50)", "Cool sites (n = 50)"]); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xticks([0, .25, .5, .75, 1], ["0%", "25%", "50%", "75%", "100%"])
    ax.set_title("Row percentages make the comparison fair"); ax.grid(axis="y", visible=False)
    save(fig, "seastar-proportions.png")


def fig_residual_heatmap():
    E = stats.chi2_contingency(STREAM).expected_freq
    R = (STREAM - E) / np.sqrt(E)
    fig, ax = plt.subplots(figsize=(8, 3.2))
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("div", [BLUE, "#efefef", RED])
    im = ax.imshow(R, cmap=cmap, vmin=-2.2, vmax=2.2)
    for i in range(2):
        for j in range(4):
            ax.text(j, i, f"obs {STREAM[i, j]} / exp {E[i, j]:.1f}\nresidual {R[i, j]:+.2f}",
                    ha="center", va="center", fontsize=9)
    ax.set_xticks(range(4), BEDS); ax.set_yticks([0, 1], ["Slow", "Fast"]); ax.grid(False)
    cb = fig.colorbar(im, ax=ax, shrink=.85); cb.set_label("Pearson residual")
    ax.set_title("Where is the association? Pearson residuals = (O − E) / √E")
    save(fig, "stream-residuals.png")


# =====================================================================
# UNIT 2 (added)
# =====================================================================
BODYTEMP = np.array([36.6, 36.9, 36.8, 37.1, 36.7, 36.5, 36.9, 36.8, 37.0, 36.6, 36.9, 36.7])


def fig_qq():
    rs = np.random.default_rng(4)
    sets = [(rs.normal(70, 9, 60), "Roughly normal: points follow the line"),
            (rs.lognormal(1, .7, 60), "Right-skewed: points curve upward")]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for ax, (d, t) in zip(axes, sets):
        (osm, osr), (slope, inter, _) = stats.probplot(d, dist="norm")
        ax.scatter(osm, osr, s=22, color=BLUE)
        ax.plot(osm, inter + slope * osm, color=ORANGE, lw=2)
        ax.set_title(t); ax.set_xlabel("Theoretical normal quantiles"); ax.set_ylabel("Observed values")
    save(fig, "qq-plots.png")


def fig_one_sample():
    d = BODYTEMP; m = d.mean(); h = stats.t.ppf(.975, len(d) - 1) * stats.sem(d)
    fig, ax = plt.subplots(figsize=(8.5, 3.4))
    ax.scatter(d, rng.uniform(-.15, .15, len(d)), s=60, color=BLUE, ec="white", lw=1, zorder=3)
    ax.errorbar(m, -.45, xerr=h, fmt="s", color=INK, capsize=8, ms=8, lw=2)
    ax.text(m, -.68, f"sample mean {m:.2f} °C, 95% CI {m-h:.2f}–{m+h:.2f}", ha="center", fontsize=10)
    ax.axvline(37.0, color=ORANGE, lw=2.5, ls="--")
    ax.text(37.005, .38, "textbook value\n37.0 °C (H₀)", color=ORANGE, fontsize=10, va="top")
    ax.set_ylim(-.85, .45); ax.set_yticks([]); ax.set_xlabel("Oral body temperature (°C)")
    ax.set_title("12 healthy adults vs. the textbook value"); ax.grid(axis="y", visible=False)
    save(fig, "one-sample-temps.png")


def fig_paired_vs_independent():
    before = np.array([34.6, 38.2, 37.6]); after = np.array([41.3, 39.6, 41.0])
    d1 = np.array([268, 260, 243, 290, 294, 270, 268]); d2 = np.array([236, 241, 239, 285, 282, 273, 258])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axes[0]
    for a, b in zip(d1, d2):
        ax.plot([0, 1], [a, b], color=INK2, lw=1.2, zorder=1)
    ax.scatter(np.zeros(7), d1, color=BLUE, s=55, zorder=3); ax.scatter(np.ones(7), d2, color=ORANGE, s=55, zorder=3)
    ax.set_xticks([0, 1], ["Day 1", "Day 2"]); ax.set_xlim(-.4, 1.4); ax.set_ylabel("River flow (L/s)")
    ax.set_title("Paired: the same 7 stations measured twice\n(lines join each station)")
    ax = axes[1]
    P = np.array(GRAIN["Premier"]); S = np.array(GRAIN["Super"])
    ax.scatter(np.zeros(5) + rng.uniform(-.06, .06, 5), P, color=BLUE, s=55)
    ax.scatter(np.ones(5) + rng.uniform(-.06, .06, 5), S, color=ORANGE, s=55)
    for i, d in enumerate([P, S]):
        ax.plot([i - .2, i + .2], [d.mean()] * 2, color=INK, lw=3)
    ax.set_xticks([0, 1], ["Premier", "Super"]); ax.set_xlim(-.5, 1.5); ax.set_ylabel("Grain mass (mg)")
    ax.set_title("Independent: different grains in each group\n(nothing links one point to another)")
    save(fig, "paired-vs-independent.png")


def fig_lice():
    obs = np.array([37, 32, 16, 9, 4]); m = (32 + 2 * 16 + 3 * 9 + 4 * 2 + 6 + 7) / 98
    p = stats.poisson.pmf(range(4), m); p = np.append(p, 1 - p.sum()); exp = 98 * p
    x = np.arange(5); w = .38
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(x - w/2 - .01, exp, w, color=LIGHT, ec=BLUE, lw=1.5, label=f"Expected (Poisson, mean = {m:.2f})")
    ax.bar(x + w/2 + .01, obs, w, color=BLUE, label="Observed")
    ax.set_xticks(x, ["0", "1", "2", "3", "4+"]); ax.set_xlabel("Lice per fish"); ax.set_ylabel("Number of fish")
    ax.set_title("Lice on 98 char (fish): random attachment?"); ax.legend()
    save(fig, "lice-poisson.png")


if __name__ == "__main__":
    for f in [fig_sampling, fig_latin_square, fig_accuracy_precision, fig_spatial_patterns, fig_thrush,
              fig_normal_rule, fig_skew, fig_t_vs_normal, fig_clt, fig_ci_coverage, fig_boxplot_anatomy,
              fig_bar_hist_pie, fig_modality, fig_moth, fig_scatter_lessons, fig_transform, fig_ranks,
              fig_anova_partition, fig_anova_letters, fig_f_dist, fig_correlation_gallery, fig_corr_traps,
              fig_penguins, fig_regression, fig_residual_anatomy, fig_residual_patterns, fig_extrapolation,
              fig_chisq_dist, fig_stream_obs_exp, fig_qq, fig_one_sample, fig_paired_vs_independent, fig_lice, fig_gof, fig_contingency_bars, fig_residual_heatmap]:
        f()

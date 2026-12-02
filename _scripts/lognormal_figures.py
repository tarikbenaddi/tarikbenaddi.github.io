"""Figures for the post "The Log-normal Distribution" (xkcd style).

Usage (needs numpy and matplotlib):
    python _scripts/lognormal_figures.py

Writes PNG files to assets/posts/lognormal/. Colors match the site's dark
theme (_sass/_variables.scss).
"""

import logging
from math import erf, log, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import patheffects  # noqa: E402

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

OUT = Path(__file__).resolve().parent.parent / "assets" / "posts" / "lognormal"

BG = "#161718"  # $brand-color
INK = "#D5D5D6"  # $text-color
BLUE, ORANGE, GREEN, PINK = "#6CB4EE", "#F5A623", "#7ED69A", "#F27E9B"

plt.xkcd(scale=1, length=100, randomness=2)
plt.rcParams.update({
    "figure.facecolor": BG,
    "axes.facecolor": BG,
    "savefig.facecolor": BG,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "legend.frameon": False,
    "font.size": 15,
    "axes.titlesize": 17,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Comic Sans MS",
    "mathtext.it": "Comic Sans MS",
    "mathtext.bf": "Comic Sans MS:bold",
    # plt.xkcd() outlines every line in white; use the background instead.
    "path.effects": [patheffects.withStroke(linewidth=4, foreground=BG)],
})

_erf = np.vectorize(erf)


def normal_pdf(x, mu, s):
    return np.exp(-((x - mu) ** 2) / (2 * s**2)) / (s * np.sqrt(2 * np.pi))


def lognormal_pdf(x, mu, s):
    return normal_pdf(np.log(x), mu, s) / x


def lognormal_cdf(x, mu, s):
    return 0.5 * (1 + _erf((np.log(x) - mu) / (np.sqrt(2) * s)))


def clean(ax):
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / name, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote", OUT / name)


def fig_normal_pdf():
    x = np.linspace(-5, 5, 600)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    curves = [(0, 0.2, BLUE), (0, 1.0, ORANGE), (0, 5.0, GREEN), (-2, 0.5, PINK)]
    for mu, var, c in curves:
        ax.plot(x, normal_pdf(x, mu, sqrt(var)), color=c, lw=2.5,
                label=rf"$\mu={mu},\ \sigma^2={var:g}$")
    neg = x <= 0
    ax.fill_between(x[neg], normal_pdf(x[neg], 0, sqrt(5)), color=GREEN, alpha=0.25)
    ax.annotate("negative heights??", xy=(-2.6, 0.06), xytext=(-4.9, 0.42),
                arrowprops=dict(arrowstyle="->", color=INK))
    ax.set_xlabel("x")
    ax.set_ylabel(r"$f_Y(x)$")
    ax.set_title("The Normal PDF")
    ax.legend(loc="upper right")
    clean(ax)
    save(fig, "normal_pdf.png")


def fig_product_clt():
    # Y_i ~ Uniform(a, b), n factors.
    a, b, n = 0.5, 1.5, 10
    rng = np.random.default_rng(1)
    logs = np.log(rng.uniform(a, b, size=(200_000, n))).sum(axis=1)
    m1 = (b * log(b) - a * log(a)) / (b - a) - 1  # E[ln Y_1]

    def prim(t):
        return t * (log(t) ** 2 - 2 * log(t) + 2)

    m2 = (prim(b) - prim(a)) / (b - a)  # E[(ln Y_1)^2]
    mu, s = n * m1, sqrt(n * (m2 - m1**2))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    z = np.linspace(mu - 4 * s, mu + 4 * s, 400)
    counts, edges = np.histogram(logs, bins=60, density=True)
    ax1.stairs(counts, edges, fill=True, color=BLUE, alpha=0.45)
    ax1.plot(z, normal_pdf(z, mu, s), color=ORANGE, lw=2.5, label="Normal")
    ax1.set_title(r"$Z_n = \sum \ln Y_i$")
    ax1.set_xlabel("z")
    ax1.legend(loc="upper right")

    y = np.linspace(0.001, 3, 500)
    prod = np.exp(logs)
    counts, edges = np.histogram(prod, bins=60, range=(0, 3))
    ax2.stairs(counts / (len(prod) * (edges[1] - edges[0])), edges, fill=True,
               color=BLUE, alpha=0.45)
    ax2.plot(y, lognormal_pdf(y, mu, s), color=ORANGE, lw=2.5, label="Log-normal")
    ax2.set_title(r"$Y = \prod Y_i$")
    ax2.set_xlabel("y")
    ax2.legend(loc="upper right")
    for ax in (ax1, ax2):
        ax.set_yticks([])
        clean(ax)
    fig.suptitle(rf"$n={n}$ i.i.d. factors, each uniform on $[{a}, {b}]$", y=1.02)
    save(fig, "product_clt.png")


def fig_lognormal_pdf_cdf():
    x = np.linspace(0.001, 3, 600)
    sigmas = [(0.25, BLUE), (0.5, ORANGE), (1.0, GREEN)]

    fig, ax = plt.subplots(figsize=(9, 5.5))
    for s, c in sigmas:
        ax.plot(x, lognormal_pdf(x, 0, s), color=c, lw=2.5, label=rf"$\sigma={s:g}$")
    ax.set_xlabel("x")
    ax.set_ylabel(r"$f_X(x)$")
    ax.set_title(r"Log-normal PDF, $\mu=0$")
    ax.annotate("long right tail", xy=(2.2, 0.08), xytext=(1.9, 0.6),
                arrowprops=dict(arrowstyle="->", color=INK))
    ax.legend(loc="upper right")
    clean(ax)
    save(fig, "lognormal_pdf.png")

    fig, ax = plt.subplots(figsize=(9, 5.5))
    for s, c in sigmas:
        ax.plot(x, lognormal_cdf(x, 0, s), color=c, lw=2.5, label=rf"$\sigma={s:g}$")
    ax.axhline(0.5, color=INK, lw=1, ls="--")
    ax.annotate(r"they all cross at the median $e^{\mu}=1$", xy=(1, 0.5),
                xytext=(1.35, 0.25), arrowprops=dict(arrowstyle="->", color=INK))
    ax.set_xlabel("x")
    ax.set_ylabel(r"$F_X(x)$")
    ax.set_title(r"Log-normal CDF, $\mu=0$")
    ax.legend(loc="upper left")
    clean(ax)
    save(fig, "lognormal_cdf.png")


def fig_skew():
    mu, s = 0.0, 0.6
    x = np.linspace(0.001, 3.5, 600)
    mode, med, mean = np.exp(mu - s**2), np.exp(mu), np.exp(mu + s**2 / 2)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    f = lognormal_pdf(x, mu, s)
    ax.plot(x, f, color=BLUE, lw=2.5)
    labels = [(mode, "mode", ORANGE, 0.82), (med, "median", GREEN, 0.62),
              (mean, "mean", PINK, 0.42)]
    for v, name, c, h in labels:
        ax.plot([v, v], [0, lognormal_pdf(v, mu, s)], color=c, lw=2)
        ax.annotate(f"{name} = {v:.2f}", xy=(v, 0.5 * h * f.max()),
                    xytext=(2.0, h * f.max()), color=c,
                    arrowprops=dict(arrowstyle="->", color=c))
    ax.set_xlabel("x")
    ax.set_ylabel(r"$f_X(x)$")
    ax.set_title(r"mode $<$ median $<$ mean   ($\mu=0,\ \sigma=0.6$)")
    ax.set_ylim(bottom=0)
    clean(ax)
    save(fig, "lognormal_skew.png")


def fig_entropy():
    s = 0.5
    fig = plt.figure(figsize=(12, 9.5))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.25)
    ax1, ax2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    y = np.linspace(-2, 3, 500)
    x = np.linspace(0.001, 7, 600)
    for mu, c in [(0, BLUE), (1, ORANGE)]:
        ax1.plot(y, normal_pdf(y, mu, s), color=c, lw=2.5, label=rf"$\mu={mu}$")
        ax2.plot(x, lognormal_pdf(x, mu, s), color=c, lw=2.5, label=rf"$\mu={mu}$")
    ax1.set_title(r"Normal: $\mu$ translates")
    ax2.set_title(r"Log-normal: $\mu$ rescales")
    for ax in (ax1, ax2):
        ax.legend(loc="upper right")
        ax.set_yticks([])

    sig = np.linspace(0.05, 2, 300)
    h_norm = 0.5 * np.log(2 * np.pi * np.e * sig**2)
    ax3.plot(sig, h_norm, color=GREEN, lw=2.5, label=r"Normal (any $\mu$)")
    ax3.plot(sig, h_norm + 0, color=BLUE, lw=2.5, ls="--",
             label=r"Log-normal, $\mu=0$")
    ax3.plot(sig, h_norm + 1, color=ORANGE, lw=2.5, label=r"Log-normal, $\mu=1$")
    ax3.axhline(0, color=INK, lw=1, ls=":")
    h12 = 0.5 * log(2 * np.pi * np.e * 1.2**2)
    ax3.annotate("", xy=(1.2, h12 + 1), xytext=(1.2, h12),
                 arrowprops=dict(arrowstyle="<->", color=INK, lw=1.5))
    ax3.text(1.25, h12 + 0.4, r"$+\mu = 1$ nat")
    ax3.set_xlabel(r"$\sigma$")
    ax3.set_ylabel("entropy (nats)")
    ax3.set_title("Differential entropy")
    ax3.legend(loc="lower right")
    for ax in (ax1, ax2, ax3):
        clean(ax)
    save(fig, "lognormal_entropy.png")


def fig_fso():
    i = np.linspace(0.001, 3, 600)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for si2, c in [(0.05, BLUE), (0.2, ORANGE), (0.5, GREEN)]:
        s = sqrt(log(1 + si2))
        ax.plot(i, lognormal_pdf(i, -(s**2) / 2, s), color=c, lw=2.5,
                label=rf"$\sigma_I^2={si2:g}$")
    s = sqrt(log(1.2))
    deep = i <= 0.5
    ax.fill_between(i[deep], lognormal_pdf(i[deep], -(s**2) / 2, s), color=ORANGE, alpha=0.35)
    p = lognormal_cdf(0.5, -(s**2) / 2, s)
    ax.annotate(f"fade below -3 dB\n{100 * p:.0f}% of the time", xy=(0.4, 0.15),
                xytext=(0.0, 1.45), arrowprops=dict(arrowstyle="->", color=INK))
    ax.set_xlabel(r"normalized intensity $I$  ($E[I]=1$)")
    ax.set_ylabel(r"$f_I(I)$")
    ax.set_title("Weak turbulence scintillation")
    ax.legend(loc="upper right")
    clean(ax)
    save(fig, "fso_intensity.png")
    print(f"P(I < 0.5) for sigma_I^2 = 0.2: {p:.4f}")


if __name__ == "__main__":
    fig_normal_pdf()
    fig_product_clt()
    fig_lognormal_pdf_cdf()
    fig_skew()
    fig_entropy()
    fig_fso()

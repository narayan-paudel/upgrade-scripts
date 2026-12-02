#!/usr/bin/env python3
"""
Fit a binned histogram with iminuit: Gaussian, Fisher-Tippett (Gumbel),
exponentially modified Gaussian (EMG), or Gaussian + EMG, using either a
least-squares (chi2) or an extended binned Poisson-likelihood cost.

Models (all fitted with a free yield n = integral of the model over all x)
--------------------------------------------------------------------------
gauss      : N(x; mu, sigma)
ft         : Fisher-Tippett type I / Gumbel(x; mu = mode, beta); long right tail
emg        : Gaussian (x) exponential(tau) convolution, tau > 0 -> right tail
             mean = mu + tau,  var = sigma^2 + tau^2
gauss+emg  : f * N(mu_g, sigma_g) + (1 - f) * EMG(mu_e, sigma_e, tau)
             (seeded from a preliminary EMG fit; 7 parameters, so it needs
              good statistics -- check the covariance / correlations)

Cost functions (--method)
--------------------------------------------------------------------------
ls  : chi2 with Poisson errors sigma_i = sqrt(n_i); empty bins are dropped
      (sigma_i = 0).  The model is integrated over each bin (via the cdf),
      not just evaluated at the bin centre.  Biased for n_i <~ 10.
nll : extended binned Poisson likelihood, also with exact bin integration
      (own Baker-Cousins deviance, minimised by Migrad).  Valid at low counts; empty bins carry
      information.  The reported cost is the Baker-Cousins deviance, which is
      asymptotically chi2 distributed, so cost/ndof and the p-value are usable.

--fit-range LO HI restricts the fit to bins whose centre lies in [LO, HI];
excluded bins are drawn in grey.  Assumes uniform bin widths.

Usage
-----
    python fit_histogram.py data.json --model emg --method nll --fit-range 47 70
    python fit_histogram.py data.json --model all --method ls --fit-range 47 60

JSON layout (entry `--index` of "meas_data", default 0):
    {"meas_data": [{"x_min":..,"x_max":..,"n_bins":..,"y_values":[..],
                    "x_label":"..","y_label":".."}]}

From Python:
    from fit_histogram import fit_histogram, plot_fit
    res = fit_histogram(counts, edges, "emg", "nll", fit_range=(47, 70))
    plot_fit(counts, edges, res, savename="fit.png")
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import matplotlib.pyplot as plt
import numpy as np
from iminuit import Minuit
from iminuit.cost import LeastSquares
from scipy import stats
from scipy.optimize import brentq, minimize_scalar

EULER_GAMMA = 0.5772156649015329


# --------------------------------------------------------------------------- #
# Normalised densities and cdfs (n is added later as the overall yield)
# --------------------------------------------------------------------------- #
def gauss_pdf(x, mu, sigma):
    return stats.norm.pdf(x, mu, sigma)


def gauss_cdf(x, mu, sigma):
    return stats.norm.cdf(x, mu, sigma)


def ft_pdf(x, mu, beta):
    return stats.gumbel_r.pdf(x, mu, beta)


def ft_cdf(x, mu, beta):
    return stats.gumbel_r.cdf(x, mu, beta)


def emg_pdf(x, mu, sigma, tau):
    return stats.exponnorm.pdf(x, tau / sigma, mu, sigma)


def emg_cdf(x, mu, sigma, tau):
    return stats.exponnorm.cdf(x, tau / sigma, mu, sigma)


def gauss_sf(x, mu, sigma):
    return stats.norm.sf(x, mu, sigma)


def ft_sf(x, mu, beta):
    return stats.gumbel_r.sf(x, mu, beta)


def emg_sf(x, mu, sigma, tau):
    return stats.exponnorm.sf(x, tau / sigma, mu, sigma)


def mix_pdf(x, f, mu_g, sigma_g, mu_e, sigma_e, tau):
    return f * gauss_pdf(x, mu_g, sigma_g) + (1 - f) * emg_pdf(x, mu_e, sigma_e, tau)


def mix_cdf(x, f, mu_g, sigma_g, mu_e, sigma_e, tau):
    return f * gauss_cdf(x, mu_g, sigma_g) + (1 - f) * emg_cdf(x, mu_e, sigma_e, tau)


def mix_sf(x, f, mu_g, sigma_g, mu_e, sigma_e, tau):
    return f * gauss_sf(x, mu_g, sigma_g) + (1 - f) * emg_sf(x, mu_e, sigma_e, tau)


# Analytic (mean, std) of each normalised density
def gauss_moments(mu, sigma):
    return mu, sigma


def ft_moments(mu, beta):
    return mu + EULER_GAMMA * beta, np.pi * beta / np.sqrt(6)


def emg_moments(mu, sigma, tau):
    return mu + tau, np.hypot(sigma, tau)


def mix_moments(f, mu_g, sigma_g, mu_e, sigma_e, tau):
    m1, s1 = gauss_moments(mu_g, sigma_g)
    m2, s2 = emg_moments(mu_e, sigma_e, tau)
    mean = f * m1 + (1 - f) * m2
    var = f * (s1**2 + m1**2) + (1 - f) * (s2**2 + m2**2) - mean**2
    return mean, np.sqrt(max(var, 0.0))


# --------------------------------------------------------------------------- #
# Starting values from the (windowed) histogram
# --------------------------------------------------------------------------- #
def _stats(x, y):
    w = y / y.sum()
    mean = np.sum(w * x)
    std = np.sqrt(np.sum(w * (x - mean) ** 2))
    skew = np.sum(w * (x - mean) ** 3) / std**3
    return dict(n=y.sum(), mean=mean, std=std, skew=skew, mode=x[np.argmax(y)])


def _start_gauss(s, _):
    return dict(mu=s["mean"], sigma=s["std"])


def _start_ft(s, _):
    return dict(mu=s["mode"], beta=s["std"] * np.sqrt(6) / np.pi)


def _start_emg(s, _):
    # Method of moments: skew = 2 tau^3 / (sigma^2 + tau^2)^(3/2)
    sk = np.clip(s["skew"], 0.05, 1.8)
    tau = s["std"] * (sk / 2) ** (1 / 3)
    return dict(mu=s["mean"] - tau, sigma=np.sqrt(max(s["std"] ** 2 - tau**2, 1e-4)),
                tau=tau)


def _start_mix(s, prelim):
    # Narrow Gaussian core + broader EMG, both around the preliminary EMG fit
    return dict(f=0.5, mu_g=prelim["mu"], sigma_g=0.7 * prelim["sigma"],
                mu_e=prelim["mu"], sigma_e=1.5 * prelim["sigma"], tau=prelim["tau"])


# --------------------------------------------------------------------------- #
# Model registry
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Model:
    key: str
    label: str
    params: tuple            # shape parameters, excluding the yield "n"
    pdf: Callable
    cdf: Callable
    sf: Callable             # survival function 1 - cdf (accurate in the upper tail)
    moments: Callable
    start: Callable
    limits: dict
    prelim: str | None = None            # model to fit first to seed this one
    components: tuple = ()               # ((label, pdf_part), ...) for plotting


_POS = (1e-6, None)
MODELS = {
    "gauss": Model("gauss", "Gaussian", ("mu", "sigma"), gauss_pdf, gauss_cdf,
                   gauss_sf, gauss_moments, _start_gauss, {"sigma": _POS}),
    "ft": Model("ft", "Fisher-Tippett", ("mu", "beta"), ft_pdf, ft_cdf,
                ft_sf, ft_moments, _start_ft, {"beta": _POS}),
    "emg": Model("emg", "EMG", ("mu", "sigma", "tau"), emg_pdf, emg_cdf,
                 emg_sf, emg_moments, _start_emg, {"sigma": _POS, "tau": _POS}),
    "gauss+emg": Model(
        "gauss+emg", "Gaussian + EMG",
        ("f", "mu_g", "sigma_g", "mu_e", "sigma_e", "tau"), mix_pdf, mix_cdf, mix_sf,
        mix_moments, _start_mix,
        {"f": (0, 1), "sigma_g": _POS, "sigma_e": _POS, "tau": _POS},
        prelim="emg",
        components=(
            ("Gaussian part", lambda x, f, mg, sg, me, se, t: f * gauss_pdf(x, mg, sg)),
            ("EMG part", lambda x, f, mg, sg, me, se, t: (1 - f) * emg_pdf(x, me, se, t)),
        ),
    ),
}

PRETTY = {"n": "n", "f": r"f_G", "mu": r"\mu", "sigma": r"\sigma", "beta": r"\beta",
          "tau": r"\tau", "mu_g": r"\mu_G", "sigma_g": r"\sigma_G",
          "mu_e": r"\mu_E", "sigma_e": r"\sigma_E"}
DERIVED = (("mean", r"\langle x\rangle"), ("rms", r"\mathrm{RMS}"),
           ("peak", r"x_{\rm peak}"), ("fwhm", r"\mathrm{FWHM}"))


# --------------------------------------------------------------------------- #
# I/O
# --------------------------------------------------------------------------- #
def load_histogram(path: str, index: int = 0):
    with open(path) as f:
        d = json.load(f)["meas_data"][index]
    counts = np.asarray(d["y_values"], dtype=float)
    if len(counts) != d["n_bins"]:
        raise ValueError(
            f"y_values has {len(counts)} entries but n_bins = {d['n_bins']}; "
            "refusing to guess where the bin(s) went missing."
        )
    edges = np.linspace(d["x_min"], d["x_max"], d["n_bins"] + 1)
    return counts, edges, d.get("x_label", "x"), d.get("y_label", "Entries")


# --------------------------------------------------------------------------- #
# Derived quantities (mean, RMS, peak position, FWHM) with propagated errors
# --------------------------------------------------------------------------- #
def _peak_and_fwhm(model: Model, p, lo, hi):
    xs = np.linspace(lo, hi, 4001)
    with np.errstate(all="ignore"):
        ys = model.pdf(xs, *p)
    i = int(np.argmax(ys))
    a, b = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    with np.errstate(all="ignore"):
        peak = minimize_scalar(lambda x: -model.pdf(x, *p), bounds=(a, b),
                               method="bounded", options={"xatol": 1e-10}).x
        half = 0.5 * model.pdf(peak, *p)
        g = lambda x: model.pdf(x, *p) - half
        below = np.flatnonzero(ys < half)
        left, right = below[below < i], below[below > i]
        if len(left) == 0 or len(right) == 0:
            return peak, np.nan  # half maximum not reached inside the range
        xl = brentq(g, xs[left[-1]], xs[left[-1] + 1])
        xr = brentq(g, xs[right[0] - 1], xs[right[0]])
    return peak, xr - xl


def derived_quantities(model: Model, m: Minuit, lo, hi) -> dict:
    values = np.array(m.values, dtype=float)

    def f(v):
        p = v[1:]
        mean, rms = model.moments(*p)
        peak, fwhm = _peak_and_fwhm(model, p, lo, hi)
        return np.array([mean, rms, peak, fwhm])

    central = f(values)
    cov = None if m.covariance is None else np.array(m.covariance)
    if cov is None:
        return {k: (central[i], np.nan) for i, (k, _) in enumerate(DERIVED)}

    jac = np.zeros((len(central), len(values)))
    for j in range(len(values)):          # central finite differences
        h = 1e-2 * m.errors[j] if m.errors[j] > 0 else 1e-6
        up, dn = values.copy(), values.copy()
        up[j] += h
        dn[j] -= h
        jac[:, j] = (f(up) - f(dn)) / (2 * h)
    err = np.sqrt(np.diag(jac @ cov @ jac.T))
    return {k: (central[i], err[i]) for i, (k, _) in enumerate(DERIVED)}


# --------------------------------------------------------------------------- #
# Bin probabilities and Poisson deviance
# --------------------------------------------------------------------------- #
def bin_prob(model: Model, lo, hi, *p):
    """P(lo < x < hi). Uses cdf differences in the lower half and survival-function
    differences in the upper half, so far-tail bins keep full relative precision
    (a naive cdf difference there is pure round-off noise)."""
    lo, hi = np.asarray(lo, dtype=float), np.asarray(hi, dtype=float)
    lower = model.cdf(hi, *p) - model.cdf(lo, *p)
    upper = model.sf(lo, *p) - model.sf(hi, *p)
    return np.where(model.cdf(lo, *p) < 0.5, lower, upper)


def poisson_deviance(counts, expected):
    """Baker-Cousins 2*ln(L_sat/L): asymptotically chi2 distributed."""
    mu = np.maximum(expected, 1e-300)
    term = np.zeros_like(mu)
    nz = counts > 0
    term[nz] = counts[nz] * np.log(counts[nz] / mu[nz])
    return 2.0 * np.sum(mu - counts + term)


# --------------------------------------------------------------------------- #
# Fit
# --------------------------------------------------------------------------- #
@dataclass
class FitResult:
    model: Model
    method: str
    minuit: Minuit
    cost: float           # chi2 (ls) or Baker-Cousins deviance (nll)
    ndof: int
    fit_mask: np.ndarray  # bins that entered the cost function
    expected: np.ndarray  # bin-integrated model prediction (all bins)
    derived: dict         # name -> (value, error)

    @property
    def pvalue(self) -> float:
        return float(stats.chi2.sf(self.cost, self.ndof)) if self.ndof > 0 else np.nan


def fit_histogram(counts, edges, model_key="gauss", method="ls",
                  fit_range=None) -> FitResult:
    model = MODELS[model_key]
    counts = np.asarray(counts, dtype=float)
    centers = 0.5 * (edges[1:] + edges[:-1])
    widths = np.diff(edges)
    if not np.allclose(widths, widths[0]):
        raise ValueError("Non-uniform bin widths are not supported.")
    hw = 0.5 * widths[0]

    in_window = np.ones(len(counts), dtype=bool)
    if fit_range is not None:
        in_window = (centers >= fit_range[0]) & (centers <= fit_range[1])
    idx = np.flatnonzero(in_window)
    i0, i1 = idx[0], idx[-1]
    s = _stats(centers[in_window], counts[in_window])

    # Seed from a simpler fit when the model needs it
    prelim = None
    if model.prelim:
        r = fit_histogram(counts, edges, model.prelim, method, fit_range)
        prelim = dict(zip(r.minuit.parameters, r.minuit.values))
    start = model.start(s, prelim)

    names = ("n", *model.params)

    def integrated(x, *par):                      # expected counts in bins of x
        return par[0] * bin_prob(model, x - hw, x + hw, *par[1:])

    if method == "ls":
        mask = in_window & (counts > 0)
        cost = LeastSquares(centers[mask], counts[mask], np.sqrt(counts[mask]),
                            integrated, name=names)
        m = Minuit(cost, s["n"], *[start[k] for k in model.params])
    elif method == "nll":
        mask = in_window
        lo, hi, obs = edges[:-1][mask], edges[1:][mask], counts[mask]

        def nll(*par):                            # Poisson deviance, all bins
            return poisson_deviance(obs, par[0] * bin_prob(model, lo, hi, *par[1:]))

        m = Minuit(nll, *[s["n"], *[start[k] for k in model.params]], name=names)
        m.errordef = Minuit.LEAST_SQUARES         # deviance = -2 ln(lambda)
    else:
        raise ValueError(f"unknown method {method!r}")

    m.limits["n"] = (0, None)
    for k, lim in model.limits.items():
        m.limits[k] = lim
    with np.errstate(all="ignore"):
        m.migrad()
        m.hesse()
    if not m.valid:
        print(f"WARNING [{model.key}/{method}]: no valid minimum found!")

    with np.errstate(all="ignore"):
        expected = m.values["n"] * bin_prob(model, edges[:-1], edges[1:],
                                            *list(m.values)[1:])
        span = edges[-1] - edges[0]
        derived = derived_quantities(model, m, edges[0] - 0.25 * span,
                                     edges[-1] + 0.25 * span)
    ndof = int(mask.sum()) - len(names)
    return FitResult(model, method, m, m.fval, ndof, mask, expected, derived)


# --------------------------------------------------------------------------- #
# Plot
# --------------------------------------------------------------------------- #
def _fmt(v, e):
    """value +- error, error to 2 significant digits."""
    if not np.isfinite(e) or e <= 0:
        return f"{v:.4g} \\pm \\mathrm{{n/a}}"
    dec = max(0, 1 - int(np.floor(np.log10(e))))
    return f"{v:.{dec}f} \\pm {e:.{dec}f}"


def plot_fit(counts, edges, res: FitResult, xlabel="x", ylabel="Entries",
             fit_range=None, xlim=None, savename=None):
    counts = np.asarray(counts, dtype=float)
    centers = 0.5 * (edges[1:] + edges[:-1])
    xerr = 0.5 * np.diff(edges)
    yerr = np.sqrt(counts)
    m, used, model = res.minuit, res.fit_mask, res.model
    bin_width = edges[1] - edges[0]

    sigma = yerr if res.method == "ls" else np.sqrt(np.maximum(res.expected, 1e-12))
    pulls = np.full_like(counts, np.nan)
    pulls[used] = (counts[used] - res.expected[used]) / sigma[used]

    fig, (ax, axr) = plt.subplots(
        2, 1, sharex=True, figsize=(9.5, 6.4),
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})

    if fit_range is not None:
        for a in (ax, axr):
            a.axvspan(*fit_range, color="0.93", zorder=0)

    # --- data ---
    nz = counts > 0
    d_in, d_out = nz & used, nz & ~used
    ax.errorbar(centers[d_in], counts[d_in], yerr=yerr[d_in], xerr=xerr[d_in],
                fmt="o", ms=3.5, color="k", elinewidth=1,
                label="Data (Poisson errors)")
    if d_out.any():
        ax.errorbar(centers[d_out], counts[d_out], yerr=yerr[d_out],
                    xerr=xerr[d_out], fmt="o", ms=3.5, color="0.6",
                    elinewidth=1, label="Data (excluded)")

    # --- model (counts per bin = n * bin_width * pdf) ---
    p = list(m.values)[1:]
    n = m.values["n"]
    xf = np.linspace(edges[0], edges[-1], 4000)
    with np.errstate(all="ignore"):
        ax.plot(xf, n * bin_width * model.pdf(xf, *p), "r-", lw=1.8,
                label=f"{model.label} fit")
        for (lab, part), ls in zip(model.components, ("--", ":")):
            ax.plot(xf, n * bin_width * part(xf, *p), ls, lw=1.2, label=lab)
    ax.set_ylabel(ylabel)
    ax.set_ylim(bottom=0)
    if xlim:
        ax.set_xlim(*xlim)

    # --- annotation box ---
    cname = r"\chi^2" if res.method == "ls" else r"-2\ln\lambda"
    lines = [rf"${cname}/\mathrm{{ndof}} = {res.cost:.1f}/{res.ndof}$",
             rf"$p$-value $= {res.pvalue:.3g}$"]
    for name in m.parameters:
        lines.append(rf"${PRETTY[name]} = {_fmt(m.values[name], m.errors[name])}$")
    lines.append("")
    for key, label in DERIVED:
        lines.append(rf"${label} = {_fmt(*res.derived[key])}$")
    ax.text(1.02, 1.0, "\n".join(lines), transform=ax.transAxes, ha="left",
            va="top", fontsize=9,
            bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    ax.legend(loc="center right", frameon=False, fontsize=9)

    # --- residuals ---
    axr.axhline(0, color="r", lw=1)
    for k in (-2, 2):
        axr.axhline(k, color="0.6", lw=0.8, ls="--")
    axr.errorbar(centers, pulls, yerr=1.0, xerr=xerr, fmt="o", ms=3.5,
                 color="k", elinewidth=1)
    axr.set_ylabel(r"(data $-$ fit)/$\sigma$")
    axr.set_xlabel(xlabel)
    axr.set_ylim(-(lim := max(3.5, np.nanmax(np.abs(pulls)) + 1.0)), lim)

    for a in (ax, axr):
        a.tick_params(direction="in", top=True, right=True)
    ax.tick_params(labelbottom=False)

    if savename:
        fig.savefig(savename, dpi=200, bbox_inches="tight")
        print(f"  saved {savename}")
    return fig


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("json_file")
    p.add_argument("--model", choices=[*MODELS, "all"], default="gauss")
    p.add_argument("--method", choices=["ls", "nll"], default="ls",
                   help="ls = chi2 with sqrt(n) errors, nll = binned Poisson likelihood")
    p.add_argument("--fit-range", type=float, nargs=2, metavar=("LO", "HI"))
    p.add_argument("--xlim", type=float, nargs=2, metavar=("LO", "HI"),
                   help="x-axis limits of the plot")
    p.add_argument("--index", type=int, default=0, help="entry in meas_data")
    p.add_argument("--out", default="fit.png",
                   help="figure name; '_<model>_<method>' is inserted before the suffix")
    p.add_argument("--no-show", action="store_true")
    args = p.parse_args()

    counts, edges, xlabel, ylabel = load_histogram(args.json_file, args.index)
    keys = list(MODELS) if args.model == "all" else [args.model]
    out = Path(args.out)

    rows = []
    for key in keys:
        res = fit_histogram(counts, edges, key, args.method, args.fit_range)
        print(f"\n=== {res.model.label} | {args.method} ===")
        print(res.minuit)
        print(f"cost/ndof = {res.cost:.2f}/{res.ndof}  (p = {res.pvalue:.3g})")
        for k, (v, e) in res.derived.items():
            print(f"  {k:5s} = {v:.4f} +- {e:.4f}")
        fname = out.with_name(f"{out.stem}_{key.replace('+', '_')}_{args.method}{out.suffix}")
        fig = plot_fit(counts, edges, res, xlabel, ylabel, args.fit_range,
                       args.xlim, fname)
        rows.append((res.model.label, res.cost, res.ndof, res.pvalue))
        if len(keys) > 1:
            plt.close(fig)

    if len(rows) > 1:
        print("\nSummary")
        print(f"{'model':16s} {'cost':>9s} {'ndof':>5s} {'cost/ndof':>10s} {'p-value':>10s}")
        for lab, c, nd, pv in rows:
            print(f"{lab:16s} {c:9.1f} {nd:5d} {c / nd:10.2f} {pv:10.2g}")

    if not args.no_show and len(keys) == 1:
        plt.show()


if __name__ == "__main__":
    main()
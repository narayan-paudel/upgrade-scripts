#!/usr/bin/env python3
"""
Fisher-Tippett (Type-I extreme value / Gumbel) fit to a binned histogram
with iminuit.

    pdf(x) = (1/beta) * exp(-(z + exp(-z))),   z = (x - mu) / beta
    cdf(x) = exp(-exp(-z))

Right-skewed (long tail towards large x); mu is the MODE, not the mean.
    mean = mu + gamma_E * beta,   std = pi * beta / sqrt(6)

Parameters: n (yield, integral of the model over all x), mu, beta.

Two cost functions (--method):
  chi2  : chi2 with Poisson errors sqrt(n_i), pdf evaluated at bin centres,
          empty bins dropped.  Fine when all fitted bins have n >~ 10.
  nll   : extended binned Poisson likelihood (Baker-Cousins deviance) with
          exact bin integration via the cdf.  Correct for low counts / tails,
          and empty bins carry information.

--fit-range LO HI restricts the fit to bins whose centre is in [LO, HI];
excluded bins are drawn in grey.

Usage
-----
    python fit_fisher_tippett_hist.py data.json --fit-range 47 70
    python fit_fisher_tippett_hist.py data.json --fit-range 47 70 --method nll

JSON layout (first entry of "meas_data" is used):
    {"meas_data": [{"x_min":..,"x_max":..,"n_bins":..,"y_values":[..],
                    "x_label":"..","y_label":".."}]}
"""
from __future__ import annotations

import argparse
import json
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
from iminuit import Minuit
from iminuit.cost import ExtendedBinnedNLL, LeastSquares
from scipy.optimize import brentq
from scipy.stats import chi2 as chi2_dist

EULER_GAMMA = 0.5772156649015329


# --------------------------------------------------------------------------- #
# Model
# --------------------------------------------------------------------------- #
def ft_pdf(x, mu, beta):
    with np.errstate(over="ignore"):
        z = (np.asarray(x, dtype=float) - mu) / beta
        return np.exp(-(z + np.exp(-z))) / beta


def ft_cdf(x, mu, beta):
    with np.errstate(over="ignore"):
        return np.exp(-np.exp(-(np.asarray(x, dtype=float) - mu) / beta))


def _fwhm_over_beta() -> float:
    """FWHM in units of beta (pdf/pdf_max = exp(1 - z - e^-z) = 1/2)."""
    g = lambda z: np.exp(1.0 - z - np.exp(-z)) - 0.5
    return brentq(g, 0.0, 20.0) - brentq(g, -1.0, 0.0)


FWHM_OVER_BETA = _fwhm_over_beta()  # ~3.5


def make_models(bin_width: float):
    """Return (counts-per-bin model at x, cumulative-counts model at edges)."""
    def counts_model(x, n, mu, beta):
        return n * bin_width * ft_pdf(x, mu, beta)

    def cumulative_model(xe, n, mu, beta):
        return n * ft_cdf(xe, mu, beta)

    return counts_model, cumulative_model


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
# Fit
# --------------------------------------------------------------------------- #
@dataclass
class FitResult:
    minuit: Minuit
    chi2: float          # chi2 or Baker-Cousins deviance (-2 ln L_ratio)
    ndof: int
    fit_mask: np.ndarray  # bins that entered the cost function
    method: str
    expected: np.ndarray  # model prediction per bin, as used in the fit
    derived: dict         # derived quantities {name: (value, error)}

    @property
    def pvalue(self) -> float:
        return float(chi2_dist.sf(self.chi2, self.ndof)) if self.ndof > 0 else np.nan


def _derived_quantities(m: Minuit) -> dict:
    """Mean, std, FWHM with errors propagated through the fit covariance."""
    cov = np.array(m.covariance)
    beta = m.values["beta"]
    grads = {                       # d(quantity)/d(n, mu, beta)
        "mean": ([0, 1, EULER_GAMMA], m.values["mu"] + EULER_GAMMA * beta),
        "std": ([0, 0, np.pi / np.sqrt(6)], np.pi * beta / np.sqrt(6)),
        "FWHM": ([0, 0, FWHM_OVER_BETA], FWHM_OVER_BETA * beta),
    }
    return {k: (v, float(np.sqrt(np.array(g) @ cov @ np.array(g))))
            for k, (g, v) in grads.items()}


def fit_fisher_tippett(counts, edges, fit_range=None, method="chi2") -> FitResult:
    counts = np.asarray(counts, dtype=float)
    centers = 0.5 * (edges[1:] + edges[:-1])
    bin_width = float(np.mean(np.diff(edges)))
    counts_model, cumulative_model = make_models(bin_width)

    in_window = np.ones_like(counts, dtype=bool)
    if fit_range is not None:
        in_window = (centers >= fit_range[0]) & (centers <= fit_range[1])
    idx = np.flatnonzero(in_window)
    i0, i1 = idx[0], idx[-1]

    if method == "chi2":
        mask = in_window & (counts > 0)
        cost = LeastSquares(centers[mask], counts[mask], np.sqrt(counts[mask]),
                            counts_model)
    elif method == "nll":
        mask = in_window
        cost = ExtendedBinnedNLL(counts[i0:i1 + 1], edges[i0:i1 + 2],
                                 cumulative_model)
    else:
        raise ValueError(f"unknown method {method!r}")

    # Start values from the data in the window
    xw, yw = centers[in_window], counts[in_window]
    mean0 = np.average(xw, weights=yw)
    std0 = np.sqrt(np.average((xw - mean0) ** 2, weights=yw))
    beta0 = std0 * np.sqrt(6) / np.pi
    mu0 = centers[in_window][np.argmax(yw)]          # mode ~ highest bin

    m = Minuit(cost, n=yw.sum(), mu=mu0, beta=beta0)
    m.limits["n"] = (0, None)
    m.limits["beta"] = (1e-6, None)
    m.migrad()
    m.hesse()
    if not m.valid:
        print("WARNING: minimisation did not converge to a valid minimum!")

    # Model prediction per bin exactly as seen by the cost function
    if method == "chi2":
        expected = counts_model(centers, *m.values)
    else:
        expected = np.diff(cumulative_model(edges, *m.values))

    return FitResult(m, m.fval, int(m.ndof), mask, method, expected,
                     _derived_quantities(m))


# --------------------------------------------------------------------------- #
# Plot
# --------------------------------------------------------------------------- #
def plot_fit(counts, edges, res: FitResult, xlabel="x", ylabel="Entries",
             fit_range=None, savename=None):
    counts = np.asarray(counts, dtype=float)
    centers = 0.5 * (edges[1:] + edges[:-1])
    xerr = 0.5 * np.diff(edges)
    yerr = np.sqrt(counts)
    m, used = res.minuit, res.fit_mask
    bin_width = float(np.mean(np.diff(edges)))
    counts_model, _ = make_models(bin_width)

    # Pulls: sqrt(n) error for chi2 fit, sqrt(expected) for likelihood fit
    sigma = yerr if res.method == "chi2" else np.sqrt(np.maximum(res.expected, 1e-12))
    pulls = np.full_like(counts, np.nan)
    pulls[used] = (counts[used] - res.expected[used]) / sigma[used]

    fig, (ax, axr) = plt.subplots(
        2, 1, sharex=True, figsize=(7.5, 6.2),
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05},
    )

    # --- main panel ---
    nz = counts > 0
    if fit_range is not None:
        for a in (ax, axr):
            a.axvspan(*fit_range, color="0.93", zorder=0)
    d_in = nz & used
    ax.errorbar(centers[d_in], counts[d_in], yerr=yerr[d_in], xerr=xerr[d_in],
                fmt="o", ms=3.5, color="k", elinewidth=1,
                label="Data (Poisson errors)")
    d_out = nz & ~used
    if d_out.any():
        ax.errorbar(centers[d_out], counts[d_out], yerr=yerr[d_out],
                    xerr=xerr[d_out], fmt="o", ms=3.5, color="0.6",
                    elinewidth=1, label="Data (excluded)")
    xfine = np.linspace(edges[0], edges[-1], 3000)
    ax.plot(xfine, counts_model(xfine, *m.values), "r-", lw=1.8,
            label="Fisher-Tippett fit")
    ax.set_ylabel(ylabel)
    ax.set_ylim(bottom=0)

    cost_name = r"\chi^2" if res.method == "chi2" else r"-2\ln\lambda"
    lines = [rf"${cost_name}/\mathrm{{ndof}} = {res.chi2:.1f}/{res.ndof}$",
             rf"$p$-value $= {res.pvalue:.3g}$",
             rf"$n = {m.values['n']:.5g} \pm {m.errors['n']:.2g}$",
             rf"$\mu_{{\rm mode}} = {m.values['mu']:.4g} \pm {m.errors['mu']:.2g}$",
             rf"$\beta = {m.values['beta']:.4g} \pm {m.errors['beta']:.2g}$"]
    for name, label in (("mean", r"\langle x\rangle"), ("std", r"\sigma"),
                        ("FWHM", r"\mathrm{FWHM}")):
        v, e = res.derived[name]
        lines.append(rf"${label} = {v:.4g} \pm {e:.2g}$")
    ax.legend(loc="center right", frameon=False)
    ax.text(0.97, 0.97, "\n".join(lines), transform=ax.transAxes,
            ha="right", va="top", fontsize=9.5,
            bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))

    # --- residual panel ---
    axr.axhline(0, color="r", lw=1)
    for k in (-2, 2):
        axr.axhline(k, color="0.6", lw=0.8, ls="--")
    axr.errorbar(centers, pulls, yerr=1.0, xerr=xerr, fmt="o", ms=3.5,
                 color="k", elinewidth=1)
    axr.set_ylabel(r"(data $-$ fit)/$\sigma$")
    axr.set_xlabel(xlabel)
    lim = max(3.5, np.nanmax(np.abs(pulls)) + 1.0)
    axr.set_ylim(-lim, lim)

    for a in (ax, axr):
        a.tick_params(direction="in", top=True, right=True)
    ax.tick_params(labelbottom=False)

    if savename:
        fig.savefig(savename, dpi=200, bbox_inches="tight")
        print(f"Saved figure to {savename}")
    return fig


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("json_file")
    p.add_argument("--fit-range", type=float, nargs=2, metavar=("LO", "HI"),
                   help="only fit bins whose centre lies in [LO, HI]")
    p.add_argument("--method", choices=["chi2", "nll"], default="chi2")
    p.add_argument("--out", default="fisher_tippett_fit.png")
    args = p.parse_args()

    counts, edges, xlabel, ylabel = load_histogram(args.json_file)
    res = fit_fisher_tippett(counts, edges, args.fit_range, args.method)
    print(res.minuit)
    print(f"cost/ndof = {res.chi2:.2f}/{res.ndof}, p = {res.pvalue:.3g}")
    for k, (v, e) in res.derived.items():
        print(f"{k:5s} = {v:.4f} +- {e:.4f}")

    plot_fit(counts, edges, res, xlabel, ylabel, args.fit_range, args.out)
    plt.show()


if __name__ == "__main__":
    main()
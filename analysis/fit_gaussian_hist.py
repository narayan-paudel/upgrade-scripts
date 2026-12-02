#!/usr/bin/env python3
"""
Gaussian fit to a binned histogram with iminuit.

- Bin-content uncertainties: Poisson, sigma_i = sqrt(n_i) (empty bins carry no
  weight and are excluded from the chi2).
- Cost function: chi2 (iminuit.cost.LeastSquares), model evaluated at bin centres.
- Optional fit window (--fit-range) so the Gaussian core is not biased by
  sparse, non-Gaussian tails / outliers. Bins outside the window are drawn
  in grey and are not used in the fit.
- Figure: data + fit (top), pulls (bottom), fit parameters / chi2 / p-value
  displayed on the plot.

Usage
-----
    python fit_gaussian_hist.py data.json --fit-range 47 60
    python fit_gaussian_hist.py data.json                 # full range

JSON layout expected (first entry of "meas_data" is used):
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
from iminuit.cost import LeastSquares
from scipy.stats import chi2 as chi2_dist


# --------------------------------------------------------------------------- #
# Model
# --------------------------------------------------------------------------- #
def gaussian(x, amplitude, mu, sigma):
    """Gaussian with peak height `amplitude` (counts per bin)."""
    return amplitude * np.exp(-0.5 * ((x - mu) / sigma) ** 2)


# --------------------------------------------------------------------------- #
# I/O
# --------------------------------------------------------------------------- #
def load_histogram(path: str, index: int = 0):
    """Return counts, edges, x_label, y_label from the JSON format above."""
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
    chi2: float
    ndof: int
    fit_mask: np.ndarray  # bins that entered the chi2

    @property
    def pvalue(self) -> float:
        return float(chi2_dist.sf(self.chi2, self.ndof)) if self.ndof > 0 else np.nan


def fit_gaussian(counts, edges, fit_range=None) -> FitResult:
    """Chi2 fit of a Gaussian with Poisson errors sqrt(n) on non-empty bins."""
    counts = np.asarray(counts, dtype=float)
    centers = 0.5 * (edges[1:] + edges[:-1])

    mask = counts > 0
    if fit_range is not None:
        mask &= (centers >= fit_range[0]) & (centers <= fit_range[1])
    x, y, yerr = centers[mask], counts[mask], np.sqrt(counts[mask])

    cost = LeastSquares(x, y, yerr, gaussian)

    # Data-driven starting values (computed inside the fit window)
    mu0 = np.average(x, weights=y)
    sigma0 = np.sqrt(np.average((x - mu0) ** 2, weights=y))
    m = Minuit(cost, amplitude=y.max(), mu=mu0, sigma=sigma0)
    m.limits["amplitude"] = (0, None)
    m.limits["sigma"] = (1e-9, None)

    m.migrad()
    m.hesse()
    if not m.valid:
        print("WARNING: minimisation did not converge to a valid minimum!")

    return FitResult(m, m.fval, int(m.ndof), mask)


# --------------------------------------------------------------------------- #
# Plot
# --------------------------------------------------------------------------- #
def plot_fit(counts, edges, res: FitResult, xlabel="x", ylabel="Entries",
             savename=None):
    counts = np.asarray(counts, dtype=float)
    centers = 0.5 * (edges[1:] + edges[:-1])
    xerr = 0.5 * np.diff(edges)
    yerr = np.sqrt(counts)
    m, used = res.minuit, res.fit_mask

    pulls = np.full_like(counts, np.nan)
    model = gaussian(centers, *m.values)
    pulls[used] = (counts[used] - model[used]) / yerr[used]

    fig, (ax, axr) = plt.subplots(
        2, 1, sharex=True, figsize=(7.5, 6.2),
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05},
    )

    # --- main panel ---
    nz = counts > 0
    ax.errorbar(centers[used], counts[used], yerr=yerr[used], xerr=xerr[used],
                fmt="o", ms=3.5, color="k", elinewidth=1, label="Data (used in fit)")
    out = nz & ~used
    if out.any():
        ax.errorbar(centers[out], counts[out], yerr=yerr[out], xerr=xerr[out],
                    fmt="o", ms=3.5, color="0.6", elinewidth=1,
                    label="Data (excluded)")
    xfine = np.linspace(edges[0], edges[-1], 2000)
    ax.plot(xfine, gaussian(xfine, *m.values), "r-", lw=1.8, label="Gaussian fit")
    ax.set_ylabel(ylabel)
    ax.set_ylim(bottom=0)

    names = {"amplitude": "A", "mu": r"\mu", "sigma": r"\sigma"}
    lines = [rf"$\chi^2/\mathrm{{ndof}} = {res.chi2:.1f}/{res.ndof}$",
             rf"$p$-value $= {res.pvalue:.3g}$"]
    for n in m.parameters:
        lines.append(rf"${names[n]} = {m.values[n]:.4g} \pm {m.errors[n]:.2g}$")
    ax.legend(loc="upper left", frameon=False)
    ax.text(0.97, 0.97, "\n".join(lines), transform=ax.transAxes,
            ha="right", va="top", fontsize=10,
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
    p.add_argument("--out", default="gaussian_fit.png")
    args = p.parse_args()

    counts, edges, xlabel, ylabel = load_histogram(args.json_file)
    res = fit_gaussian(counts, edges, args.fit_range)
    print(res.minuit)
    print(f"chi2/ndof = {res.chi2:.2f}/{res.ndof}, p = {res.pvalue:.3g}")

    plot_fit(counts, edges, res, xlabel, ylabel, args.out)
    plt.show()


if __name__ == "__main__":
    main()
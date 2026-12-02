#!/usr/bin/env python3
"""Plot histograms of transit_time differences between two JSON files.

Usage:
    python compare_transit_time.py old.json new.json
    python compare_transit_time.py old.json new.json --bins 80 --skip-default -o diff.png

Diff is computed as (second file - first file), matched on (device id, channel).
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np


def load_transit_times(path, skip_default=False, site_str=""):
    """Return {(device_id, channel): transit_time} for a file."""
    with open(path) as f:
        data = json.load(f)

    result = {}
    # print(data.items())
    for device_id, entry in data.items():
        print(device_id)
        if not isinstance(entry, dict):  # skips the "version" key
            continue
        for item in entry.get("transit_time_data", []):
            if skip_default and item.get("default", False):
                continue
            # if site_str and site_str not in device_id:
            #     continue
            result[(device_id, item["channel"])] = item["transit_time"]
    return result


def compute_diffs(a, b):
    """Diffs (b - a) for keys present in both files. Returns dict key -> diff."""
    common = a.keys() & b.keys()
    return {k: b[k] - a[k] for k in common}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file1", help="path to first JSON file (baseline)")
    parser.add_argument("file2", help="path to second JSON file")
    parser.add_argument("site", help="site string to filter on (e.g. 'DESY' or 'MSU')")
    parser.add_argument("--bins", type=int, default=50, help="number of histogram bins")
    parser.add_argument("--skip-default", action="store_true",
                        help="ignore entries where 'default' is true")
    parser.add_argument("-o", "--output", help="save figure to this path instead of showing it")
    args = parser.parse_args()

    site_str_map = {
        "DESY": "_D",
        "MSU": "_M"}

    if site_str_map.get(args.site) is None:
        site_str = ""
    else:
        site_str = site_str_map[args.site]

    t1 = load_transit_times(args.file1, args.skip_default, site_str)
    # print(t1)
    t2 = load_transit_times(args.file2, args.skip_default, site_str)
    diffs = compute_diffs(t1, t2)

    if not diffs:
        raise SystemExit("No matching (device, channel) entries found in both files.")

    print(f"File 1 entries: {len(t1)}, File 2 entries: {len(t2)}, matched: {len(diffs)}")
    print(f"Only in file 1: {len(t1.keys() - t2.keys())}, only in file 2: {len(t2.keys() - t1.keys())}")
    print(f"Only in file 1: {t1.keys() - t2.keys()}, only in file 2: {t2.keys() - t1.keys()}")

    all_diffs = np.array(list(diffs.values()))
    channels = sorted({ch for _, ch in diffs})

    # Layout: overall histogram on top row, then one histogram per channel
    n_plots = 1 + len(channels)
    ncols = min(3, n_plots)
    nrows = int(np.ceil(n_plots / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 3.8 * nrows), squeeze=False)
    axes = axes.ravel()
 
    # Shared bin edges so plots are comparable
    edges = np.histogram_bin_edges(all_diffs, bins=args.bins)

    def draw(ax, values, title):
        ax.hist(values, bins=edges, edgecolor="black", alpha=0.8)
        ax.axvline(0, color="red", linestyle="--", linewidth=1)
        ax.set_title(f"{title}\nn={len(values)}, mean={values.mean():.3f}, "
                     f"std={values.std():.3f}")
        ax.set_xlabel("transit_time diff (file2 - file1)")
        ax.set_ylabel("count")
        ax.set_yscale("log")

    draw(axes[0], all_diffs, "All channels")
    for ax, ch in zip(axes[1:], channels):
        vals = np.array([d for (_, c), d in diffs.items() if c == ch])
        draw(ax, vals, f"Channel {ch}")

    for ax in axes[n_plots:]:
        ax.set_visible(False)

    fig.tight_layout()
    if args.output:
        fig.savefig(args.output, dpi=150)
        print(f"Saved to {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
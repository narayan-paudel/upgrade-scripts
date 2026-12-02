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

from transit_time_file_paths import (geometry_files)


def icm_id_to_prod_id(icm_id,geometry_files) -> str:
    '''
    production id
    '''
    prod_id_list = []
    for ifile in geometry_files:
        with open(ifile, 'r') as f:
            data = json.load(f)
        for idev in data[0]["devices"]:
            if idev["icm_id"] == icm_id:
                prod_id_list.append(idev["production_id"])
    if len(prod_id_list)>1:
        print(f"more than one prod id found for icm id {icm_id} {prod_id_list}")
    return prod_id_list[0]


def load_transit_times(path, skip_default=False):
    """Return {(device_id, channel): transit_time} for a file."""
    with open(path) as f:
        data = json.load(f)

    result = {}
    for device_id, entry in data.items():
        if not isinstance(entry, dict):  # skips the "version" key
            continue
        for item in entry.get("transit_time_data", []):
            if skip_default and item.get("default", False):
                continue
            result[(device_id, item["channel"])] = item["transit_time"]
    return result


def compute_diffs(a, b):
    """Diffs (b - a) for keys present in both files. Returns dict key -> diff."""
    common = a.keys() & b.keys()
    return {k: b[k] - a[k] for k in common}


def print_comparison(t1, t2, diffs, tol=0.0):
    """Print devices/channels with non-zero diffs, then a summary.

    A diff counts as zero when abs(diff) <= tol.
    """
    nonzero = {k: d for k, d in diffs.items() if abs(d) > tol}
    n_zero = len(diffs) - len(nonzero)
    devices_nonzero = sorted({dev for dev, _ in nonzero})
    devices_matched = {dev for dev, _ in diffs}

    print("\n=== Devices with non-zero diffs (diff = file2 - file1) ===")
    if not devices_nonzero:
        print("\n(none)")
    for dev in devices_nonzero:
        channels = sorted(ch for d, ch in nonzero if d == dev)
        print(f"\nDevice {dev}")
        print(f"  {'ch':>3} {'file1':>12} {'file2':>12} {'diff':>12}")
        for ch in channels:
            v1, v2 = t1[(dev, ch)], t2[(dev, ch)]
            print(f"  {ch:>3} {v1:12.6f} {v2:12.6f} {v2 - v1:+12.6f}")

    # ---- Summary ----
    vals = np.array(list(diffs.values()))
    only1 = sorted(t1.keys() - t2.keys())
    only2 = sorted(t2.keys() - t1.keys())

    print("\n=== Summary ===")
    print(f"Devices in file 1:           {len({d for d, _ in t1})}")
    print(f"Devices in file 2:           {len({d for d, _ in t2})}")
    print(f"Entries in file 1:           {len(t1)}")
    print(f"Entries in file 2:           {len(t2)}")
    print(f"Matched entries:             {len(diffs)}")
    print(f"  zero diffs:                {n_zero}")
    print(f"  non-zero diffs:            {len(nonzero)}")
    print(f"Matched devices:             {len(devices_matched)}")
    print(f"  with any non-zero diff:    {len(devices_nonzero)}")
    print(f"  with all diffs zero:       {len(devices_matched) - len(devices_nonzero)}")
    print(f"Only in file 1:              {len(only1)}")
    print(f"Only in file 2:              {len(only2)}")

    devices_zero = sorted(devices_matched - set(devices_nonzero))
    print(f"\nDevices with non-zero diffs ({len(devices_nonzero)}):")
    for dev in devices_nonzero:
        n = sum(1 for d, _ in nonzero if d == dev)
        total = sum(1 for d, _ in diffs if d == dev)
        print(f"  {dev} {icm_id_to_prod_id(dev, geometry_files)}  ({n}/{total} channels differ)")
    if not devices_nonzero:
        print("  (none)")

    print(f"\nDevices with all zero diffs ({len(devices_zero)}):")
    for dev in devices_zero:
        print(f"  {dev} {icm_id_to_prod_id(dev, geometry_files)}")
    if not devices_zero:
        print("  (none)")

    if len(vals):
        print("\nDiff statistics (file2 - file1):")
        print(f"  mean:             {vals.mean():+.6f}")
        print(f"  median:           {np.median(vals):+.6f}")
        print(f"  std:              {vals.std():.6f}")
        print(f"  min:              {vals.min():+.6f}")
        print(f"  max:              {vals.max():+.6f}")
        print(f"  mean |diff|:      {np.abs(vals).mean():.6f}")
        print(f"  increased / decreased / unchanged: "
              f"{(vals > 0).sum()} / {(vals < 0).sum()} / {(vals == 0).sum()}")

        worst = sorted(nonzero.items(), key=lambda kv: abs(kv[1]), reverse=True)[:5]
        if worst:
            print("\nLargest absolute differences:")
        for (dev, ch), d in worst:
            print(f"  {dev} ch{ch}: {d:+.6f}")

        print("\nPer-channel mean diff:")
        for ch in sorted({c for _, c in diffs}):
            cv = np.array([d for (_, c), d in diffs.items() if c == ch])
            print(f"  ch{ch}: mean={cv.mean():+.6f}, std={cv.std():.6f}, n={len(cv)}")

    if only1:
        print("\nEntries only in file 1:", ", ".join(f"{d}/ch{c}" for d, c in only1))
    if only2:
        print("\nEntries only in file 2:", ", ".join(f"{d}/ch{c}" for d, c in only2))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file1", help="path to first JSON file (baseline)")
    parser.add_argument("file2", help="path to second JSON file")
    parser.add_argument("--bins", type=int, default=50, help="number of histogram bins")
    parser.add_argument("--skip-default", action="store_true",
                        help="ignore entries where 'default' is true")
    parser.add_argument("--tol", type=float, default=0.0,
                        help="treat |diff| <= tol as zero (default: exact zero)")
    parser.add_argument("--no-plot", action="store_true",
                        help="only print the comparison, skip the histograms")
    parser.add_argument("-o", "--output", help="save figure to this path instead of showing it")
    args = parser.parse_args()

    t1 = load_transit_times(args.file1, args.skip_default)
    t2 = load_transit_times(args.file2, args.skip_default)
    diffs = compute_diffs(t1, t2)

    print_comparison(t1, t2, diffs, args.tol)

    if not diffs:
        raise SystemExit("No matching (device, channel) entries found in both files.")

    if args.no_plot:
        return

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
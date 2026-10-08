#!/usr/bin/env python3
import sys
import pathlib
import matplotlib.pyplot as plt
import numpy as np

def main(iou_file, outdir, prefix):

    iou_values = []
    with open(iou_file) as f:
        for line in f:
            iou_values.append(float(line.strip()))

    iou_values = np.array(iou_values)

    outdir = pathlib.Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # compute histogram counts first
    bins_main = np.arange(0, 1.05, 0.05)
    bins_zoom = np.arange(0.85, 1.001, 0.01)

    main_counts, _ = np.histogram(iou_values, bins=bins_main)

    high_iou = iou_values[iou_values >= 0.85]
    zoom_counts, _ = np.histogram(high_iou, bins=bins_zoom)

    # global max
    ymax = max(main_counts.max(), zoom_counts.max() + 1) * 1.1  # add 10% padding

    # -------------------------
    # 1. Original histogram (0.05 bins)
    # -------------------------

    fig, ax = plt.subplots(figsize=(10,6))

    ax.hist(iou_values, bins=bins_main, edgecolor='black')

    ax.set_ylim(0, ymax)
    bins = np.arange(0, 1.05, 0.05)

    ax.set_xticks(bins)
    ax.set_xticklabels([f"{x:.2f}" for x in bins], rotation=45)

    ax.set_xlabel("IoU (Jaccard Index)")
    ax.set_ylabel("Number of Pseudogenes")
    ax.set_title("IoU Distribution (0.05 Bin Width)")

    out_plot = outdir / f"{prefix}_iou_histogram.png"
    plt.tight_layout()
    plt.savefig(out_plot, dpi=300)
    plt.close()

    print(f"[INFO] Histogram saved to {out_plot}")

    # -------------------------
    # 2. High-IoU zoom plot
    # -------------------------

    high_iou = iou_values[iou_values >= 0.85]

    fig, ax = plt.subplots(figsize=(10,6))

    ax.hist(high_iou, bins=bins_zoom, edgecolor='black')

    ax.set_ylim(0, ymax)
    bins_zoom = np.arange(0.85, 1.001, 0.01)

    ax.set_xticks(bins_zoom)
    ax.set_xticklabels([f"{x:.2f}" for x in bins_zoom], rotation=45)

    ax.set_xlabel("IoU (Jaccard Index)")
    ax.set_ylabel("Number of Pseudogenes")
    ax.set_title("High IoU Distribution (≥0.85, 0.01 Bin Width)")

    zoom_plot = outdir / f"{prefix}_iou_histogram_high_resolution.png"
    plt.tight_layout()
    plt.savefig(zoom_plot, dpi=300)
    plt.close()

    print(f"[INFO] High-resolution histogram saved to {zoom_plot}")


if __name__ == "__main__":

    if len(sys.argv) < 4:
        print("Usage: plot_ppipe_metrics.py <file.iou.txt> <outdir> <prefix>")
        sys.exit(1)

    main(sys.argv[1], sys.argv[2], sys.argv[3])
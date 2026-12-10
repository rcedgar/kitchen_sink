#!/usr/bin/env python3
"""Histogram of best protein-hit identity for protein-novel ambisense contigs.

Protein-novel: no ORF (>= 50 aa) has a DIAMOND hit to a trusted protein with
identity >= 90% over >= 90% of the ROD ORF (DIAMOND_FILTERED.tsv, run with those
filters). For those contigs that have any hit in DIAMOND_ALL.tsv (unfiltered),
the identity of the best hit (highest bitscore over all ORFs of the contig) is
plotted.

Writes OUT_PREFIX.png and OUT_PREFIX.tsv (bin counts, the table view).

Usage (conda env std):
  assiniboine_novelty_hist.py ORF_COUNTS.tsv DIAMOND_FILTERED.tsv DIAMOND_ALL.tsv OUT_PREFIX
"""

import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SERIES = "#257de0"
SURFACE = "#ffffff"
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"
BIN = 2


def contig_of_orf(label):
    return re.match(r"^(.+)_orf\d+$", label).group(1)


def main():
    counts_path, filtered_path, all_path, prefix = sys.argv[1:5]

    contigs = []
    f = open(counts_path)
    f.readline()
    for line in f:
        contigs.append(line.split("\t")[0])
    f.close()

    known = set()
    for line in open(filtered_path):
        known.add(contig_of_orf(line.split("\t")[0]))

    best = {}
    for line in open(all_path):
        fields = line.rstrip("\n").split("\t")
        c = contig_of_orf(fields[0])
        bits = float(fields[8])
        if c not in best or bits > best[c][0]:
            best[c] = (bits, float(fields[2]))

    novel = [c for c in contigs if c not in known]
    values = [best[c][1] for c in novel if c in best]
    n_no_hit = len(novel) - len(values)

    edges = list(range(0, 100 + BIN, BIN))
    bins = [0] * (len(edges) - 1)
    for v in values:
        i = int(v // BIN)
        if i >= len(bins):
            i = len(bins) - 1
        bins[i] += 1
    f = open(prefix + ".tsv", "w")
    f.write("identity_from\tidentity_to\tcontigs\n")
    for i in range(len(bins)):
        f.write("%d\t%d\t%d\n" % (edges[i], edges[i + 1], bins[i]))
    f.close()

    lo = min(values) if values else 0
    x_min = max(0, int(lo // 10) * 10)

    fig, ax = plt.subplots(figsize=(8, 4.5), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    ax.hist(values, bins=edges, color=SERIES, edgecolor=SURFACE, linewidth=1.5, zorder=2)
    ax.axvline(90, color=TEXT2, linestyle="--", linewidth=1.2, zorder=3)
    ymax = max(bins) if bins else 1
    ax.text(89, ymax * 0.97, "90% identity", color=TEXT2, fontsize=9, ha="right", va="top")
    ax.set_xlim(x_min, 100)
    ax.set_xlabel("Identity of best protein hit to a trusted protein (%)", color=TEXT, fontsize=10)
    ax.set_ylabel("Contigs", color=TEXT, fontsize=10)
    ax.set_title("Protein-novel ambisense ROD contigs: best-hit identity", color=TEXT,
                 fontsize=12, loc="left", pad=22)
    ax.text(0, 1.02, "%d contigs plotted (%d of %d protein-novel have no hit); %d%% bins"
            % (len(values), n_no_hit, len(novel), BIN),
            transform=ax.transAxes, color=TEXT2, fontsize=9, ha="left", va="bottom")
    ax.grid(axis="y", color=GRID, linewidth=0.8, zorder=0)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(TEXT2)
    ax.tick_params(colors=TEXT2, labelsize=9)
    fig.tight_layout()
    fig.savefig(prefix + ".png", facecolor=SURFACE)
    sys.stderr.write("%d protein-novel contigs, %d with a hit, %d without\n"
                     % (len(novel), len(values), n_no_hit))


if __name__ == "__main__":
    main()

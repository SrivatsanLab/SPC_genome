#!/usr/bin/env python3
"""
Generate Lorenz curve from bigwig file for coverage uniformity analysis.

This script reads coverage from a bigwig file, computes the Lorenz curve,
calculates the Gini coefficient, and outputs results to CSV.
"""

import argparse
import re
import numpy as np
import pandas as pd
import pyBigWig
import sys
from pathlib import Path

# Contigs to exclude by default (ALT haplotypes, unplaced/random scaffolds, decoys, viral/mitochondrial)
_NON_PRIMARY_RE = re.compile(
    r"(_alt$|_random$|^chrUn|^Un_|^HLA-|^chrEBV$|^EBV$|^chrM$|^MT$|^MtDNA$|^phiX|decoy)",
    re.IGNORECASE,
)

def filter_primary_contigs(chrom_lengths):
    """Exclude ALT, decoy, unplaced/random, and mitochondrial contigs unless none remain."""
    filtered = {c: l for c, l in chrom_lengths.items() if not _NON_PRIMARY_RE.search(c)}
    return filtered if filtered else chrom_lengths

def extract_binned_coverage(bigwig_file, chrom_lengths, binsize):
    """Extract exact mean coverage per uniform bin using pyBigWig intervals (fast & NaN-safe)."""
    bw = pyBigWig.open(bigwig_file)
    chunks = []
    for chrom, length in chrom_lengths.items():
        n_bins = (length + binsize - 1) // binsize
        bin_sums = np.zeros(n_bins, dtype=np.float64)
        bin_lens = np.full(n_bins, binsize, dtype=np.float64)
        rem = length % binsize
        if rem:
            bin_lens[-1] = rem
        try:
            ivs = bw.intervals(chrom)
        except RuntimeError:
            ivs = None
        if ivs:
            for s, e, v in ivs:
                if v is None or v == 0.0 or np.isnan(v):
                    continue
                b0 = s // binsize
                b1 = (e - 1) // binsize
                if b0 == b1:
                    bin_sums[b0] += v * (e - s)
                else:
                    bin_sums[b0] += v * ((b0 + 1) * binsize - s)
                    if b1 > b0 + 1:
                        bin_sums[b0 + 1:b1] += v * binsize
                    bin_sums[b1] += v * (e - b1 * binsize)
        chunks.append(bin_sums / bin_lens)
    bw.close()
    return np.concatenate(chunks) if chunks else np.array([], dtype=np.float64)

def compute_lorenz_curve(coverage, n_points=100):
    """
    Compute Lorenz curve from coverage data.

    Returns:
        x: x-axis values (cumulative fraction of genome)
        y: y-axis values (cumulative fraction of reads)
        gini: Gini coefficient
    """
    # Compute proportion of total coverage
    total_coverage = coverage.sum()
    if total_coverage == 0:
        raise ValueError("Total coverage is zero - cannot compute Lorenz curve")

    prop = coverage / total_coverage

    # Sort
    prop_sorted = np.sort(prop)

    # Compute cumulative sum
    y = np.cumsum(prop_sorted)

    # Create x-axis (cumulative fraction of bins, spanning 1/N .. 1.0)
    x = np.arange(1, len(prop) + 1) / len(prop)

    # Prepend zeros for proper Lorenz curve starting at (0, 0) and ending at (1, 1)
    x = np.concatenate(([0.0], x))
    y = np.concatenate(([0.0], y))

    # Compute Gini coefficient (NumPy 1.x and 2.x compatible)
    _trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    auc = float(_trapz(y, x))
    gini = 1.0 - 2.0 * auc

    # Interpolate to common scale for consistent output
    common_x = np.linspace(0, 1, n_points)
    common_y = np.interp(common_x, x, y)

    return common_x, common_y, gini

def main():
    parser = argparse.ArgumentParser(
        description='Compute Lorenz curve from bigwig file',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Generate Lorenz curve with default 1kb bins
  %(prog)s sample.bw -o sample_lorenz.csv

  # Use 10kb bins and save to specific directory
  %(prog)s sample.bw -b 10000 -o results/sample_lorenz.csv

  # Change number of output points
  %(prog)s sample.bw -o sample_lorenz.csv -n 200
"""
    )

    parser.add_argument('bigwig', type=str,
                        help='Input bigwig file')
    parser.add_argument('-o', '--output', type=str, required=True,
                        help='Output CSV file for Lorenz curve')
    parser.add_argument('-b', '--binsize', type=int, default=1000,
                        help='Bin size for coverage calculation (default: 1000)')
    parser.add_argument('-n', '--npoints', type=int, default=100,
                        help='Number of points in output Lorenz curve (default: 100)')
    parser.add_argument('--gini-output', type=str,
                        help='Optional file to write Gini coefficient (default: print to stdout)')
    parser.add_argument('--include-all-contigs', action='store_true',
                        help='Include ALT, decoy, unplaced, and mitochondrial contigs (excluded by default)')

    args = parser.parse_args()

    # Validate inputs
    if not Path(args.bigwig).exists():
        print(f"ERROR: Bigwig file not found: {args.bigwig}", file=sys.stderr)
        sys.exit(1)

    # Create output directory if needed
    output_dir = Path(args.output).parent
    if output_dir != Path('.') and not output_dir.exists():
        output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading bigwig: {args.bigwig}")

    # Get chromosome lengths from bigwig
    bw = pyBigWig.open(args.bigwig)
    chrom_lengths = bw.chroms()
    bw.close()

    if not args.include_all_contigs:
        n_before = len(chrom_lengths)
        chrom_lengths = filter_primary_contigs(chrom_lengths)
        print(f"Filtered to {len(chrom_lengths)} primary contigs (excluded {n_before - len(chrom_lengths)} ALT/decoy/unplaced/chrM contigs)")

    # Extract exact binned coverage across selected chromosomes
    n_bins = sum((l + args.binsize - 1) // args.binsize for l in chrom_lengths.values())
    print(f"Extracting {args.binsize}bp coverage for {n_bins:,} bins...")
    coverage = extract_binned_coverage(args.bigwig, chrom_lengths, args.binsize)

    # Compute Lorenz curve
    print("Computing Lorenz curve...")
    x, y, gini = compute_lorenz_curve(coverage, n_points=args.npoints)

    # Save Lorenz curve
    lorenz_df = pd.DataFrame({
        'cumulative_fraction_genome': x,
        'cumulative_fraction_reads': y
    })
    lorenz_df.to_csv(args.output, index=False)
    print(f"Lorenz curve saved to: {args.output}")

    # Output Gini coefficient
    gini_message = f"Gini coefficient: {gini:.6f}"
    print(gini_message)

    if args.gini_output:
        with open(args.gini_output, 'w') as f:
            f.write(f"{gini}\n")
        print(f"Gini coefficient saved to: {args.gini_output}")

    print("Done!")

if __name__ == '__main__':
    main()

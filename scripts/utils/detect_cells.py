#!/usr/bin/env python

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import argparse
import sys

def ordmag_algorithm(df, expected_cells=None):
    """CellRanger-style OrdMag cell calling using exact discrete optimization
    (replaces gradient-based L-BFGS-B on a piecewise-constant step function)."""
    counts = np.sort(df['read_count'].to_numpy(dtype=float))[::-1]
    n = len(counts)
    if n == 0:
        return np.array([], dtype=str), 0

    def ordmag(x):
        xi = max(1, min(n, int(x)))
        # 99th percentile of the top xi barcodes (matches CellRanger OrdMag)
        m = np.quantile(counts[:xi], 0.99)
        return int(np.sum(counts >= m / 10.0))

    if expected_cells is None:
        # Exact discrete scan: all integers 1..200 plus log-spaced grid up to n,
        # then refine locally around the global minimum.
        coarse = sorted(set(
            list(range(1, min(n, 200) + 1)) +
            [int(round(v)) for v in np.geomspace(1, n, num=min(n, 1000))]
        ))
        best_x = coarse[0]
        best_loss = float('inf')
        for x in coarse:
            ox = ordmag(x)
            loss = ((ox - x) ** 2) / float(x)
            if loss < best_loss:
                best_loss = loss
                best_x = x
        # Local integer refinement around best_x
        lo = max(1, int(best_x * 0.8) - 5)
        hi = min(n, int(best_x * 1.2) + 5)
        for x in range(lo, hi + 1):
            ox = ordmag(x)
            loss = ((ox - x) ** 2) / float(x)
            if loss < best_loss:
                best_loss = loss
                best_x = x
        expected_cells = best_x

    # Calculate the threshold using the expected or estimated number of cells
    m = np.quantile(counts[:max(1, min(n, int(expected_cells)))], 0.99)
    threshold = m / 10.0

    # Identify barcodes that are considered cells (readcounts >= threshold)
    cell_barcodes = df[df['read_count'] >= threshold]['barcode'].values

    return cell_barcodes, int(expected_cells)

def main():
    # Parse command line arguments
    parser = argparse.ArgumentParser(description='Knee plot and cell detection using barcode read counts.')
    parser.add_argument('-i', '--input', type=str, help='Path to the input CSV file with barcode read counts. If not specified, reads from stdin.')
    parser.add_argument('-o', '--output', type=str, help='Output file for cell barcodes. If not specified, prints to stdout.')
    parser.add_argument('--plot', type=str, help='File path to save the knee plot image.')

    args = parser.parse_args()

    # Read input file or standard input
    if args.input:
        read_counts = pd.read_csv(args.input)
    else:
        read_counts = pd.read_csv(sys.stdin)

    # Ensure data is sorted by read_count in descending order
    read_counts = read_counts.sort_values(by='read_count', ascending=False)

    cell_barcodes, optimal_cells = ordmag_algorithm(read_counts)

    if args.plot:
        plt.figure(figsize=(8, 6))
        ranks = np.arange(1, len(read_counts) + 1)
        plt.plot(ranks, read_counts['read_count'].to_numpy(), linestyle='-', color='blue')
        plt.yscale('log')
        plt.xscale('log')
        plt.xlim(1, max(2, len(read_counts)))
        plt.axvline(x=len(cell_barcodes), color='red', label=f'called cells: {len(cell_barcodes)} (opt={optimal_cells})', linestyle='--', linewidth=1)
        plt.xlabel('Barcode Rank', fontdict={'weight':'bold'})
        plt.ylabel('Read Count', fontdict={'weight':'bold'})
        plt.legend()
        plt.savefig(args.plot, dpi=300, bbox_inches='tight')

    # Output cell barcodes to file or stdout
    if args.output:
        np.savetxt(args.output, cell_barcodes, fmt='%s')
        # print(f"Cell barcodes saved to {args.output}")
    else:
        print("\n".join(cell_barcodes))
        
if __name__ == "__main__":
    main()
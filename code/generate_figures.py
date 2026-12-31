"""Run the baseline and Round 2 stages and regenerate the manuscript figures.

Use --plot-only to redraw the included data without recomputing dynamics.
Use --compute-only to recompute data without rendering plots.
"""
import argparse
from revision_numerics import compute as base_compute, plot as base_plot
from polish_analysis import compute as polish_compute, plot as polish_plot
from transferability_analysis import compute_all as transfer_compute
from plot_round2_figures import (
    plot_figure1_with_inset,
    plot_figure5_transferability,
    plot_figureS5_bandwidth_and_channel,
)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compute-only", action="store_true")
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if not args.plot_only:
        base_compute()
        polish_compute()
        transfer_compute()
    if not args.compute_only:
        base_plot()
        polish_plot()
        plot_figure1_with_inset()
        plot_figure5_transferability()
        plot_figureS5_bandwidth_and_channel()

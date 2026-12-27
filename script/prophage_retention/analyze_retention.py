#!/usr/bin/env python3
"""Summarize endolysin retention and marker detection across prophage completeness."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.stats import false_discovery_control, linregress, pearsonr, t

ROOT = Path(__file__).resolve().parents[2]
MARKERS = [
    "intact_endolysin", "major_head", "terL", "transcriptional_repressor",
    "integrase", "replication_helicase",
]


def read_cohort(path):
    df = pd.read_csv(path, sep="\t", keep_default_na=False)
    ids = df["prophage_id"].str.strip()
    if ids.eq("").any() or ids.duplicated().any():
        raise ValueError("Expected one record per prophage.")
    if not df[MARKERS].isin([0, 1]).all().all():
        raise ValueError("Marker calls must be 0 or 1.")
    df["length_kb"] = pd.to_numeric(df["length_bp"]) / 1000
    df["checkv_completeness_pct"] = pd.to_numeric(df["checkv_completeness_pct"])
    if not (np.isfinite(df.length_kb) & df.length_kb.gt(0)).all():
        raise ValueError("Prophage lengths must be finite and positive.")
    if not df.checkv_completeness_pct.between(0, 100).all():
        raise ValueError("CheckV completeness must be between 0 and 100.")
    return df


def summarize(df):
    """Use the full cohort for medians and the plotted ranges for densities."""
    rows, profiles = [], []
    for state, group in df.groupby("intact_endolysin", sort=False):
        rows.append(dict(intact_endolysin=state, n=len(group), percent=100*len(group)/len(df),
                         median_length_kb=group.length_kb.median(),
                         median_completeness_pct=group.checkv_completeness_pct.median()))
        for variable in ("length_kb", "checkv_completeness_pct"):
            shown = group.loc[group[variable].between(0, 100), variable]
            hist, edges = np.histogram(shown, bins=300, range=(0, 100), density=True)
            profiles.append(pd.DataFrame(dict(
                intact_endolysin=state, variable=variable, n_displayed=len(shown),
                x=(edges[:-1] + edges[1:]) / 2,
                density=gaussian_filter1d(hist, sigma=2, mode="reflect"))))
    return pd.DataFrame(rows), pd.concat(profiles, ignore_index=True)


def marker_retention(df):
    """Fit detection rates across equally weighted 1-percentage-point bins (Fig. 4e)."""
    eligible = df.loc[df.length_kb.le(100)]
    completeness = eligible.checkv_completeness_pct
    # Half-open bins [k, k+1), with 100% included in the final bin.
    starts = np.minimum(99, np.floor(completeness).astype(int)).rename("bin_start")
    grouped = eligible.groupby(starts, sort=True)
    bins = grouped.size().to_frame("n")
    bins["mean_completeness_pct"] = grouped.checkv_completeness_pct.mean()
    bins = bins.join(grouped[MARKERS].sum().mul(100).div(bins.n, axis=0))
    bins = bins.loc[bins.n >= 30].reset_index()
    n = len(bins)
    if n < 3:
        raise ValueError("At least three bins with 30 or more prophages each are required.")

    # Each retained bin contributes one point irrespective of the bin count.
    x = bins.mean_completeness_pct.to_numpy()
    grid = np.linspace(100, 0, 401)
    leverage = 1/n + (grid - x.mean())**2 / np.sum((x - x.mean())**2)
    critical = t.ppf(0.975, n - 2)
    models, points, curves = [], [], []
    for marker in MARKERS:
        y = bins[marker].to_numpy()
        if np.ptp(y) == 0:
            raise ValueError(f"Cannot compute a Pearson correlation for constant rates: {marker}")
        fit = linregress(x, y)
        r, p = pearsonr(x, y, alternative="two-sided")
        models.append(dict(marker=marker, n_bins=n, n_prophages=bins.n.sum(), df=n-2,
                           beta=fit.slope, intercept=fit.intercept, r=r, p=p))
        local = bins[["bin_start", "n", "mean_completeness_pct"]].copy()
        local.insert(1, "marker", marker)
        local["retention_pct"] = y
        points.append(local)

        fitted = fit.intercept + fit.slope * grid
        resid = y - (fit.intercept + fit.slope * x)
        half_width = critical * np.sqrt(np.dot(resid, resid) / (n - 2) * leverage)
        curves.append(pd.DataFrame(dict(marker=marker, completeness_pct=grid,
                                        fitted_pct=fitted, ci95_low=fitted-half_width,
                                        ci95_high=fitted+half_width)))

    stats = pd.DataFrame(models)
    stats["p_adj_bh"] = false_discovery_control(stats.p.to_numpy(), method="bh")
    return stats.sort_values("beta", ascending=False), pd.concat(points), pd.concat(curves)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data/prophage_retention/prophage_retention.tsv.gz")
    parser.add_argument("--out", type=Path, default=ROOT / "results/prophage_retention")
    args = parser.parse_args()
    cohort = read_cohort(args.input)
    summary, densities = summarize(cohort)
    stats, points, curves = marker_retention(cohort)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, table in [("endolysin_status", summary), ("density_profiles", densities),
                        ("marker_regression", stats), ("marker_bins", points),
                        ("marker_fits", curves)]:
        table.to_csv(args.out / f"{name}.tsv", sep="\t", index=False, float_format="%.15g")
    print(summary.to_string(index=False))
    print(stats[["marker", "n_bins", "n_prophages", "beta", "r", "p_adj_bh"]].to_string(index=False))
    print(f"Results written to {args.out}")


if __name__ == "__main__":
    main()

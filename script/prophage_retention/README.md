# Prophage gene retention across the completeness gradient

[analyze_retention.py](analyze_retention.py) summarizes genome size and CheckV completeness by intact endolysin status and estimates detection rates for endolysin and five phage hallmark genes.

Group medians use all 114,622 [prophages](../../data/prophage_retention/). The length density is displayed up to 100 kb.

For Fig. 4e, we grouped 113,275 prophages of at most 100 kb into one-percentage-point completeness bins. Each bin includes its lower bound and excludes its upper bound, except that the last bin includes 100%. Retaining bins with at least 30 prophages yielded 98 bins covering 113,249 prophages.

Each bin contributes one point to an unweighted linear regression of detection percentage against mean completeness. Two-sided Pearson correlation tests use the same points, with Benjamini–Hochberg adjustment across the six markers.

## Usage

Run from the repository root with Python 3, NumPy, pandas and SciPy 1.11 or later.

```bash
python3 script/prophage_retention/analyze_retention.py
```

The script writes five tables to `results/prophage_retention/`.

- `endolysin_status.tsv` and `density_profiles.tsv` report counts, medians and density profiles.
- `marker_bins.tsv` gives the number of prophages, mean completeness and detection percentage in each retained bin for each marker.
- `marker_regression.tsv` reports slopes, intercepts, Pearson correlations and raw and adjusted P values.
- `marker_fits.tsv` gives fitted detection percentages and pointwise 95% confidence intervals for the mean response.

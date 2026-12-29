# Fig. 6e, f with the full-panel baseline of each classifier

Each row uses the 5-fold accuracy of the full protein panel from one classifier as the "Full" line in all three plots. The River and Random curves are the same in every row.

| Row | "Full" classifier | Fig. 6e | Fig. 6f |
|---|---|---|---|
| Top (published plots) | Logistic regression | 0.67 | 1.00 |
| Middle | Support vector classifier | 0.67 | 0.80 |
| Bottom | Random forest | 0.75 | 0.90 |

The accuracies come from `figure6.ipynb` (Fig. 6e) and `figure7.ipynb` (Fig. 6f). The curve means and standard deviations in `fig6e_values.json` were read from the saved plots of `figure6.ipynb`. In the notebooks, each plot shows the "Full" line of its own classifier.

Redraw from this folder with `python plot_fig6ef.py <output folder>`.

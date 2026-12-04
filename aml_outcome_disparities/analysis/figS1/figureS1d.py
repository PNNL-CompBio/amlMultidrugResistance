"""Plots figure S1d: iScore Comparisons"""

from os.path import abspath, dirname

import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import ttest_ind

from pilot.data_import import import_meta
from pilot.figures.figure_setup import get_setup
from pilot.gene_analysis import get_has_scores, get_iscore

FILE_DIR = dirname(abspath(__file__))
RACE_COLORS = {"Black": "tab:red", "White": "tab:purple"}


def make_figure():
    # Import meta data
    meta = import_meta()

    # Get iScores, HAS
    i_scores = get_iscore()
    has_scores = get_has_scores()

    # Concatenate scores, add race label
    scores = pd.concat([i_scores, has_scores.loc[:, "Weighted HAS"]], axis=1)
    scores.loc[
        meta.index.intersection(scores.index),
        "Race"
    ] = meta.loc[:, "Race"]
    scores = scores.rename(columns={"Weighted HAS": "HAS"})

    # Trim to Black, White patients
    scores = scores.loc[scores.loc[:, "Race"].isin(["White", "Black"]), :]

    # Setup figure
    fig, axes = get_setup(
        1,
        2,
        fig_params={
            "figsize": (6, 3),
        },
    )

    # Iterate through HAS, iScore
    for ax, score_type in zip(axes, scores.columns[:2]):
        # Get score values
        score_set = scores.loc[:, [score_type, "Race"]].dropna()

        # Plot iScores
        sns.stripplot(
            score_set,
            x="Race",
            y=score_type,
            hue="Race",
            palette=RACE_COLORS,
            order=["White", "Black"],
            ax=ax
        )

        # Setup 95% CIs for Black, White patients
        white_scores = score_set.loc[
            score_set.loc[:, "Race"] == "White",
            score_type
        ]
        black_scores = score_set.loc[
            score_set.loc[:, "Race"] == "Black",
            score_type
        ]

        # Plots CIs
        ax.errorbar(
            0,
            white_scores.mean(),
            yerr=1.96 * (white_scores.std() / np.sqrt(len(white_scores))),
            capsize=5,
            markersize=5,
            linewidth=1,
            markeredgewidth=1,
            marker=".",
            color="k",
            zorder=10,
        )
        ax.errorbar(
            1,
            black_scores.mean(),
            yerr=1.96 * (black_scores.std() / np.sqrt(len(black_scores))),
            capsize=5,
            markersize=5,
            linewidth=1,
            markeredgewidth=1,
            marker=".",
            color="k",
            zorder=10,
        )

        # Format ax labels
        ax.set(
            ylabel=score_type,
            xlim=(-0.5, 1.5),
        )
        ax.grid(True)

        # Run t-test
        t_res = ttest_ind(
            black_scores,
            white_scores,
            nan_policy="omit"
        )

        # Add t-test result to plot
        ax.text(
            0.99,
            0.99,
            s=f"t-stat: {round(t_res.statistic, 3)}\n"
            f"p-value: {round(t_res.pvalue, 3)}\n",
            ha="right",
            ma="right",
            va="top",
            transform=ax.transAxes,
        )

    return fig


if __name__ == "__main__":
    make_figure()

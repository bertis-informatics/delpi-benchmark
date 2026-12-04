import numpy as np
import polars as pl
from matplotlib import pyplot as plt

from benchmark.constant import tool_color_map, tool_display_name_map
from benchmark.experiment_result import ExperimentResult

DESIGN_DF = pl.DataFrame(
    {
        "run_name_prefix": [
            "HF_20210521_M050-Y950_DIA",
            "HF_20210521_M100-Y900_DIA",
            "HF_20210830_M133-Y867_DIA",
            "HF_20210517_M200-Y800_DIA",
            "HF_20210927_M200-Y800_DIA",
            "HF_20210523_M300-Y700_DIA",
            "HF_20210523_M400-Y600_DIA",
        ],
        "experiment_design": ["1:4", "1:2", "2:3", "Ref", "1:1", "3:2", "2:1"],
        "ratio": ["5%", "10%", "13%", "Ref", "20%", "30%", "40%"],
        "true_ratio": [1 / 4, 1 / 2, 2 / 3, 1.0, 1.0, 3 / 2, 2 / 1],
    }
)


def add_experiment_info(
    df: pl.DataFrame, run_name_col: str = "run_name"
) -> pl.DataFrame:
    return (
        df.with_columns(
            pl.col(run_name_col).str.replace(r"_\d+$", "").alias("run_name_prefix")
        )
        .join(
            DESIGN_DF,
            on="run_name_prefix",
            how="left",
        )
        .drop("run_name_prefix")
    )


def compute_protein_group_fdp_by_ratio(
    exp_result: ExperimentResult,
    result_dfs: dict[str, pl.DataFrame],
) -> pl.DataFrame:
    """Calculate protein-group FDP for each tool and experimental ratio."""
    protein_ratio = exp_result.estimate_entrapment_ratio().protein
    rows = []

    for tool_name, result_df in result_dfs.items():
        annotated_df = add_experiment_info(result_df)
        missing_designs = annotated_df.filter(pl.col("experiment_design").is_null())[
            "run_name"
        ].n_unique()
        if missing_designs:
            raise ValueError(
                f"{missing_designs} runs from {tool_name} do not match DESIGN_DF."
            )

        for design in DESIGN_DF.iter_rows(named=True):
            ratio_df = annotated_df.filter(
                pl.col("experiment_design") == design["experiment_design"]
            )
            discovery_df = exp_result._prepare_protein_group_discoveries(ratio_df)
            n_target = discovery_df.filter(pl.col("is_target")).height
            n_entrapment = discovery_df.filter(pl.col("is_entrapment")).height
            fdp_lower, fdp_combined = exp_result._estimate_fdp(
                n_target,
                n_entrapment,
                protein_ratio,
            )
            rows.append(
                {
                    "tool": tool_name,
                    "experiment_design": design["experiment_design"],
                    "ratio": design["ratio"],
                    "target_protein_groups": n_target,
                    "entrapment_protein_groups": n_entrapment,
                    "FDP_lb_pg": fdp_lower * 100 if fdp_lower is not None else None,
                    "FDP_comb_pg": (
                        fdp_combined * 100 if fdp_combined is not None else None
                    ),
                }
            )

    return pl.DataFrame(rows)


def _plot_grouped_boxplot(
    data_dfs: dict[str, pl.DataFrame],
    value_col: str,
    save_path,
    xlabel: str,
    ylabel: str,
    figsize: tuple = (5, 4),
    fontsize: int = 11,
    y_max: float = None,
    ylim: tuple[float | None, float | None] | None = None,
):
    """Generic grouped boxplot: one group per experimental ratio, one box per tool."""
    # exp_label_df = get_exp_label_df()
    ratio_order = (
        DESIGN_DF.filter(pl.col("experiment_design") != "Ref")
        .sort("true_ratio")["ratio"]
        .to_list()
    )
    exp_design_order = (
        DESIGN_DF.filter(pl.col("experiment_design") != "Ref")
        .sort("true_ratio")["experiment_design"]
        .to_list()
    )

    tools = list(data_dfs.keys())
    n_tools = len(tools)
    n_groups = len(ratio_order)

    box_width = 0.6 / n_tools
    offsets = np.linspace(-(n_tools - 1) / 2, (n_tools - 1) / 2, n_tools) * box_width

    fig, ax = plt.subplots(figsize=figsize)

    for tool_idx, tool_name in enumerate(tools):
        df = data_dfs[tool_name]
        color = tool_color_map.get(tool_name, "#888888")
        label = tool_display_name_map.get(tool_name, tool_name)

        positions, data = [], []
        for grp_idx, exp_design in enumerate(exp_design_order):
            vals = (
                df.filter(pl.col("experiment_design") == exp_design)[value_col]
                .drop_nulls()
                .to_numpy()
                * 100
            )
            positions.append(grp_idx + 1 + offsets[tool_idx])
            data.append(vals)

        ax.boxplot(
            data,
            positions=positions,
            widths=box_width * 0.85,
            patch_artist=True,
            showfliers=False,
            medianprops=dict(color="white", linewidth=1.5),
            whiskerprops=dict(color=color, linewidth=1.2),
            capprops=dict(color=color, linewidth=1.2),
            boxprops=dict(facecolor=color, color=color),
        )
        ax.plot([], [], color=color, linewidth=4, label=label)

    ax.set_xticks(range(1, n_groups + 1))
    ax.set_xticklabels(ratio_order, fontsize=fontsize)
    ax.set_xlabel(xlabel, fontsize=fontsize)
    ax.set_ylabel(ylabel, fontsize=fontsize)
    ax.tick_params(axis="y", labelsize=fontsize)
    if ylim is not None:
        ax.set_ylim(*ylim)
    elif y_max is not None:
        ax.set_ylim(top=y_max)
    ax.legend(frameon=False, fontsize=fontsize)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(save_path, dpi=300)
    plt.close(fig)


def plot_cv_boxplot(
    cv_dfs: dict[str, pl.DataFrame],
    save_path,
    figsize: tuple = (5, 4),
    fontsize: int = 11,
    cv_max: float = None,
    cv_ylim: tuple[float | None, float | None] | None = None,
):
    """Draw grouped CV (%) boxplots per experimental ratio."""
    _plot_grouped_boxplot(
        cv_dfs,
        value_col="cv",
        save_path=save_path,
        xlabel="Mouse fractions",
        ylabel="CV (%)",
        figsize=figsize,
        fontsize=fontsize,
        y_max=cv_max,
        ylim=cv_ylim,
    )


def plot_absolute_error_boxplot(
    error_dfs: dict[str, pl.DataFrame],
    save_path,
    figsize: tuple = (5, 4),
    fontsize: int = 11,
    error_max: float = None,
    error_ylim: tuple[float | None, float | None] | None = None,
):
    """Draw grouped absolute-error (%) boxplots per experimental ratio.

    Parameters
    ----------
    error_dfs:
        Dict mapping tool name to a DataFrame with columns
        ``experiment_design`` and ``relative_error`` (0–1 scale).
    """
    _plot_grouped_boxplot(
        error_dfs,
        value_col="relative_error",
        save_path=save_path,
        xlabel="Mouse fractions",
        ylabel="Absolute error (%)",
        figsize=figsize,
        fontsize=fontsize,
        y_max=error_max,
        ylim=error_ylim,
    )


def plot_quantifiable_proteins_bar(
    counts_dfs: dict[str, pl.DataFrame],
    save_path,
    figsize: tuple = (5, 4),
    fontsize: int = 11,
    ylim: tuple[float | None, float | None] | None = None,
):
    """Draw a grouped bar chart of quantifiable protein counts per ratio.

    Parameters
    ----------
    counts_dfs:
        Dict mapping tool name to a DataFrame with columns
        ``experiment_design`` and ``quantifiable_proteins``.
    save_path:
        Output file path.
    figsize:
        Figure size passed to ``plt.subplots``.
    fontsize:
        Font size for tick labels and axis labels.
    ylim:
        Optional lower and upper limits for the y-axis.
    """
    design_df = (
        DESIGN_DF.filter(pl.col("experiment_design") != "Ref")
        .sort("true_ratio")
        .select("experiment_design", "ratio")
    )
    ratio_labels = design_df["ratio"].to_list()
    n_groups = len(ratio_labels)
    tools = list(counts_dfs.keys())
    n_tools = len(tools)

    bar_width = 0.7 / n_tools
    offsets = np.linspace(-(n_tools - 1) / 2, (n_tools - 1) / 2, n_tools) * bar_width
    x = np.arange(n_groups)

    fig, ax = plt.subplots(figsize=figsize)

    for tool_idx, tool_name in enumerate(tools):
        color = tool_color_map.get(tool_name, "#888888")
        label = tool_display_name_map.get(tool_name, tool_name)
        values = (
            design_df.join(
                counts_dfs[tool_name].select(
                    "experiment_design", "quantifiable_proteins"
                ),
                on="experiment_design",
                how="left",
            )["quantifiable_proteins"]
            .fill_null(0)
            .to_numpy()
        )
        ax.bar(
            x + offsets[tool_idx],
            values,
            width=bar_width * 0.9,
            color=color,
            # alpha=0.85,
            label=label,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(ratio_labels, fontsize=fontsize)
    ax.set_xlabel("Mouse fractions", fontsize=fontsize)
    ax.set_ylabel("Quantifiable proteins", fontsize=fontsize)
    ax.tick_params(axis="y", labelsize=fontsize)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.legend(frameon=False, fontsize=fontsize)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(save_path, dpi=300)
    plt.close(fig)


def compute_lfq_metrics(q_long_df, min_reps=3):
    # q_long_df = q_long_df.filter(
    #     pl.col("abundance").is_finite() & (pl.col("abundance") > 0)
    # )

    per_ratio_pg_counts = q_long_df.group_by(
        ["experiment_design", "protein_group"]
    ).agg(pl.len().alias("n_quants"))

    counts_df = (
        per_ratio_pg_counts.filter(pl.col("n_quants") >= min_reps)
        .group_by("experiment_design")
        .agg(pl.len().alias("quantifiable_proteins"))
        .sort("experiment_design")
    )

    # 3) Compute per-protein CV within each ratio (only proteins with >= min_reps)
    per_ratio_pg_stats = q_long_df.group_by(["experiment_design", "protein_group"]).agg(
        pl.len().alias("n_reps"),
        pl.col("abundance").mean().alias("mean"),
        pl.col("abundance").std(ddof=1).alias("sd"),
    )

    cv_df = (
        per_ratio_pg_stats.filter((pl.col("n_reps") >= min_reps) & (pl.col("mean") > 0))
        .with_columns((pl.col("sd") / pl.col("mean")).alias("cv"))
        .select("experiment_design", "protein_group", "n_reps", "mean", "sd", "cv")
    )

    # # 4) Summarize CV distribution for boxplots per ratio group
    # box_stats_df = (
    #     cv_df.group_by("experiment_design")
    #     .agg(
    #         pl.col("cv").median().alias("median"),
    #         pl.col("cv").quantile(0.25).alias("q1"),
    #         pl.col("cv").quantile(0.75).alias("q3"),
    #         (pl.col("cv").quantile(0.75) - pl.col("cv").quantile(0.25)).alias("iqr"),
    #         pl.col("cv").min().alias("min"),
    #         pl.col("cv").max().alias("max"),
    #         pl.len().alias("quantifiable_proteins"),
    #     )
    #     .sort("experiment_design")
    # )

    # 5) absolute error
    df = q_long_df.group_by(["experiment_design", "protein_group"]).agg(
        pl.len().alias("n_reps"),
        pl.col("abundance").median().alias("median_ab"),
        pl.col("ratio").first(),
        pl.col("true_ratio").first(),
    )

    ref_df = (
        df.filter(
            (pl.col("experiment_design") == "Ref") & (pl.col("n_reps") >= min_reps)
        )
        .rename({"median_ab": "ref_ab", "n_reps": "ref_n_reps"})
        .select(["protein_group", "ref_ab", "ref_n_reps"])
    )

    abs_quant_error_df = (
        df.filter(
            (pl.col("experiment_design") != "Ref") & (pl.col("n_reps") >= min_reps)
        )
        .join(ref_df, on="protein_group", how="inner")
        .with_columns(
            (pl.col("median_ab") / pl.col("ref_ab")).alias("observed_ratio"),
        )
        .select(
            pl.col("experiment_design", "ratio", "protein_group"),
            (
                (pl.col("observed_ratio") - pl.col("true_ratio")).abs()
                / pl.col("true_ratio")
            ).alias("relative_error"),
        )
    )

    return counts_df, cv_df, abs_quant_error_df


def main():
    lfq_result = ExperimentResult("2023-LFQ")
    lfq_dfs = dict()
    result_dfs = dict()

    for tool_name, tool_reader in lfq_result._tool_readers.items():
        df = tool_reader.read()
        result_dfs[tool_name] = df
        pg_quant_df = tool_reader.get_maxlfq_result()
        pg_quant_df = pg_quant_df.filter(
            pl.col("protein_group")
            .str.split(";")
            .list.eval(pl.element().str.contains("MOUSE"))
            .list.all()
        )
        lfq_dfs[tool_name] = add_experiment_info(pg_quant_df)

    protein_group_fdp_df = compute_protein_group_fdp_by_ratio(lfq_result, result_dfs)
    lfq_result.reports_dir.mkdir(exist_ok=True, parents=True)
    protein_group_fdp_df.write_csv(
        lfq_result.reports_dir / "lfq_protein_group_fdp_by_ratio.tsv",
        separator="\t",
    )

    min_reps = 3
    cv_results = dict()
    counts_results = dict()
    abs_quant_error_results = dict()
    for tool_name, q_long_df in lfq_dfs.items():
        # q_long = lfq_dfs["alphadia"]
        counts_df, cv_df, abs_quant_error_df = compute_lfq_metrics(
            q_long_df, min_reps=min_reps
        )
        counts_results[tool_name] = counts_df
        cv_results[tool_name] = cv_df
        abs_quant_error_results[tool_name] = abs_quant_error_df

    fig_dir = lfq_result.reports_dir.parent / "figures"
    fig_dir.mkdir(exist_ok=True, parents=True)
    plot_cv_boxplot(
        cv_results,
        save_path=fig_dir / "lfq_cv_boxplot.png",
        cv_ylim=(0, 80),
    )
    plot_quantifiable_proteins_bar(
        counts_results,
        save_path=fig_dir / "lfq_quantifiable_proteins_bar.png",
        ylim=(0, 8000),
    )
    plot_absolute_error_boxplot(
        abs_quant_error_results,
        save_path=fig_dir / "lfq_absolute_error_boxplot.png",
        error_ylim=(0, 250),
    )


if __name__ == "__main__":
    main()

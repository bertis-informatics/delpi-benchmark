"""Ablation: multi-scan vs single-scan PmSMs in DDA.

The single-scan searches (DELPI_DDA_RT_WINDOW_RADIUS=0) restrict each PmSM to
its center MS2 scan and the nearest MS1 scan; candidate spectra and the scoring
network are unchanged. Per run, the gain is (multi - single) / single x 100 in
target precursors at 1% precursor FDR.

Global DDA: 10 CPTAC_COAD runs. WWA: 2 replicates per isolation window, at
30K (54 ms) and 60K (118 ms) MS2 resolution.
"""

from pathlib import Path

import numpy as np
import polars as pl
from matplotlib import pyplot as plt

from benchmark import PROJECT_DIR
from benchmark.benchmark_wwa import extract_exp_info
from benchmark.constant import tool_color_map

GLOBAL_DDA_DIR = Path("/data1/benchmark/DDA/CPTAC_COAD")
WWA_DIR = Path("/data1/benchmark/DDA/WWA")
MULTI_DIR, SINGLE_DIR = "delpi", "delpi_single_scan"
GLOBAL_DDA = "Global DDA"
RESOLUTION = {54: "30K", 118: "60K"}  # MS2 injection time (ms) -> resolution
ENTRAPMENT = "_ARATH"  # CPTAC_COAD entrapment; WWA has none
Q_VALUE_CUTOFF = 0.01


def count_precursors(result_dir: Path) -> pl.DataFrame:
    """Target precursors per run at 1% precursor FDR."""
    df = pl.read_parquet(
        result_dir / "pmsm_results.parquet",
        columns=[
            "run_name",
            "precursor_index",
            "precursor_q_value",
            "is_decoy",
            "protein_group",
        ],
    )
    entrapment_only = (
        pl.col("protein_group")
        .str.split(";")
        .list.eval(pl.element().str.contains(ENTRAPMENT))
        .list.all()
    )
    return (
        df.filter(
            (pl.col("precursor_q_value") <= Q_VALUE_CUTOFF)
            & ~pl.col("is_decoy")
            & ~entrapment_only
        )
        .group_by("run_name")
        .agg(count=pl.col("precursor_index").n_unique())
    )


def run_gains(dataset_dir: Path) -> pl.DataFrame:
    """Per-run multi/single precursor counts and the multi-scan gain (%)."""
    multi = count_precursors(dataset_dir / MULTI_DIR).rename({"count": "multi"})
    single = count_precursors(dataset_dir / SINGLE_DIR).rename({"count": "single"})
    df = multi.join(single, on="run_name", how="inner")
    assert df.height == multi.height == single.height, f"run mismatch in {dataset_dir}"
    # counts are unsigned: cast before subtracting (multi can be < single)
    multi_n, single_n = pl.col("multi").cast(pl.Int64), pl.col("single").cast(pl.Int64)
    return df.with_columns(gain=(multi_n - single_n) / single_n * 100)


def collect_gains() -> pl.DataFrame:
    columns = ["group", "isolation_window", "run_name", "multi", "single", "gain"]
    global_dda = run_gains(GLOBAL_DDA_DIR).with_columns(
        group=pl.lit(GLOBAL_DDA),
        isolation_window=pl.lit(None, dtype=pl.Float32),
    )
    wwa = extract_exp_info(run_gains(WWA_DIR), run_column="run_name").with_columns(
        group="WWA "
        + pl.col("injection_time").replace_strict(RESOLUTION, return_dtype=pl.String)
    )
    return pl.concat([global_dda.select(columns), wwa.select(columns)]).sort(
        "group", "isolation_window", "run_name", nulls_last=False
    )


def plot_gains(gain_df: pl.DataFrame, save_path, figsize=(6.5, 4), fontsize=11):
    """Per-run gain dots per category, median bars, groups split by a gap."""
    groups = [GLOBAL_DDA] + [f"WWA {res}" for res in RESOLUTION.values()]
    color = tool_color_map["delpi"]

    fig, ax = plt.subplots(figsize=figsize)
    ax.axhline(0, color="0.4", lw=0.8, zorder=1)

    ticks, tick_labels, x = [], [], 0.0
    for gi, group in enumerate(groups):
        group_df = gain_df.filter(pl.col("group") == group)
        windows = group_df["isolation_window"].unique().sort().to_list()
        start = x
        for window in windows:
            cat_df = (
                group_df
                if window is None
                else group_df.filter(pl.col("isolation_window") == window)
            )
            gains = cat_df["gain"].to_numpy()
            offsets = np.linspace(-0.18, 0.18, len(gains)) if len(gains) > 1 else [0]
            ax.scatter(
                x + np.asarray(offsets),
                gains,
                s=22,
                color=color,
                alpha=0.75,
                linewidths=0,
                zorder=2,
            )
            ax.hlines(np.median(gains), x - 0.3, x + 0.3, color="black", lw=2, zorder=3)
            ticks.append(x)
            tick_labels.append("" if window is None else f"{window:g}")
            x += 1
        center = (start + x - 1) / 2
        ax.text(
            center,
            1.02,
            group,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=fontsize,
        )
        if gi < len(groups) - 1:
            ax.axvline(x, color="0.85", lw=0.8, zorder=0)
            x += 1  # gap between groups

    ax.set_xticks(ticks)
    ax.set_xticklabels(tick_labels, fontsize=fontsize - 1)
    ax.set_xlim(ticks[0] - 0.7, ticks[-1] + 0.7)
    # center the x label under the WWA categories
    wwa_center = (ticks[1] + ticks[-1]) / 2
    ax.set_xlabel("Isolation window (m/z)", fontsize=fontsize)
    ax.xaxis.set_label_coords(
        (wwa_center - ax.get_xlim()[0]) / (ax.get_xlim()[1] - ax.get_xlim()[0]), -0.1
    )
    ax.set_ylabel("Increase over single-scan (%)", fontsize=fontsize)
    ax.tick_params(axis="y", labelsize=fontsize)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(save_path, dpi=300)
    plt.close(fig)


def main():
    gain_df = collect_gains()
    gain_df.write_csv(
        PROJECT_DIR / "reports" / "pmsm_single_scan_gain.tsv", separator="\t"
    )
    plot_gains(gain_df, PROJECT_DIR / "figures" / "pmsm_single_scan_gain.png")

    summary = gain_df.group_by("group", "isolation_window", maintain_order=True).agg(
        n_runs=pl.len(),
        median_gain=pl.col("gain").median(),
        min_gain=pl.col("gain").min(),
        max_gain=pl.col("gain").max(),
    )
    with pl.Config(tbl_rows=-1):
        print(summary)


if __name__ == "__main__":
    main()

import polars as pl
from matplotlib import pyplot as plt
from matplotlib_venn import venn2, venn3

from benchmark.constant import tool_color_map, tool_display_name_map
from benchmark.experiment_result import ExperimentResult
from delpi.utils.fdr import calculate_q_value


def _draw_and_save_venn(
    set_list,
    set_labels,
    set_colors,
    out_path,
    subset_fontsize=16,
    label_fontsize=20,
    fontweight="bold",
):
    plt.figure()
    if len(set_list) == 3:
        v = venn3(set_list, set_labels=set_labels, set_colors=set_colors, alpha=0.8)
        subset_ids = ("100", "010", "110", "001", "101", "011", "111")
    elif len(set_list) == 2:
        v = venn2(set_list, set_labels=set_labels, set_colors=set_colors, alpha=0.8)
        subset_ids = ("10", "01", "11")
    else:
        raise ValueError(
            f"Expected 2 or 3 tool result sets, got {len(set_list)}: {set_labels}"
        )

    # Style the numeric subset labels (inside the venn regions).
    for sid in subset_ids:
        t = v.get_label_by_id(sid)
        if t is not None:
            t.set_fontsize(subset_fontsize)
            t.set_fontweight(fontweight)
            t.set_color("black")

    # Style the set labels (outside, tool names).
    for t in v.set_labels or []:
        if t is not None:
            t.set_fontsize(label_fontsize)
            t.set_fontweight(fontweight)

    plt.savefig(out_path, bbox_inches="tight")
    plt.close()


def _resolve_tool_kind(exp_result: ExperimentResult, exp_name: str) -> str:
    for experiment in exp_result.settings["experiments"]:
        if experiment["name"] == exp_name:
            return experiment["tool"]
    return exp_name


def _venn_plain_pep_by_fdr(exp_result, results_dict, fdr_threshold=0.01):
    """Original FDR-based plain-peptide sets per tool."""
    out = []
    for tool, df in results_dict.items():
        tool_kind = _resolve_tool_kind(exp_result, tool)
        if tool_kind == "diabert":
            continue
        pep_df = df.with_columns(
            pl.col("modified_sequence")
            .str.replace_all(r"\([^)]*\)", "")
            .alias("plain_peptide")
        )
        # if tool_kind.startswith("diann") or tool_kind.startswith("alphadia"):

        if exp_result.settings["acq_method"] == "DIA":
            pep_df = pep_df.filter(
                ~pl.col("is_decoy")
                & (pl.col("global_precursor_q_value") <= fdr_threshold)
            )
        else:
            score_col = "spec_e_value" if tool_kind == "msgf" else "posterior_error"
            pep_df = pep_df.group_by("plain_peptide").agg(
                pl.col(score_col, "is_decoy").sort_by(score_col).first()
            )
            pep_df = calculate_q_value(
                pep_df,
                out_column="global_pep_q_value",
                score_column=score_col,
                score_sort_descending=False,
            )
            pep_df = pep_df.filter(
                ~pl.col("is_decoy") & (pl.col("global_pep_q_value") <= fdr_threshold)
            )
        out.append((tool, tool_kind, set(pep_df["plain_peptide"].unique())))
    return out


def _venn_precursor_by_fdr(exp_result, results_dict, fdr_threshold=0.01):
    """Original FDR-based modified-sequence sets per tool."""

    q_val_col = (
        "global_precursor_q_value"
        if exp_result.settings["acq_method"] == "DIA"
        else "global_peptide_q_value"
    )

    out = []
    for tool, df in results_dict.items():
        tool_kind = _resolve_tool_kind(exp_result, tool)

        tmp_df = df.filter(~pl.col("is_decoy") & (pl.col(q_val_col) <= fdr_threshold))
        out.append((tool, tool_kind, set(tmp_df["modified_sequence"].unique())))
    return out


def _emit_venn(pairs, save_dir, filename, subset_fontsize=14, label_fontsize=18):
    set_list, set_labels, set_colors = [], [], []
    fallback_palette = ["#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F"]
    for idx, (exp_name, tool_kind, s) in enumerate(pairs):
        set_list.append(s)
        set_labels.append(tool_display_name_map.get(exp_name, exp_name))
        set_colors.append(
            tool_color_map.get(tool_kind, fallback_palette[idx % len(fallback_palette)])
        )
    _draw_and_save_venn(
        set_list,
        set_labels,
        set_colors,
        save_dir / filename,
        subset_fontsize=subset_fontsize,
        label_fontsize=label_fontsize,
    )


def generate_venn_diagrams_by_plain_peptide(
    save_dir,
    exp_result: ExperimentResult,
    fdr_threshold=0.01,
    subset_fontsize=14,
    label_fontsize=18,
):
    """Generate an FDR-based plain-peptide Venn diagram."""
    ds_name = exp_result.dataset_name
    results_dict = dict(exp_result.iter_results())

    fdr_pairs = _venn_plain_pep_by_fdr(exp_result, results_dict, fdr_threshold)
    _emit_venn(
        fdr_pairs,
        save_dir,
        f"{ds_name}_venn_diagram_plain_pep.png",
        subset_fontsize=subset_fontsize,
        label_fontsize=label_fontsize,
    )


def generate_venn_diagrams(
    save_dir,
    exp_result: ExperimentResult,
    fdr_threshold=0.01,
    subset_fontsize=14,
    label_fontsize=18,
):
    """Generate an FDR-based precursor (modified-sequence) Venn diagram."""
    ds_name = exp_result.dataset_name
    results_dict = dict(exp_result.iter_results())

    fdr_pairs = _venn_precursor_by_fdr(exp_result, results_dict, fdr_threshold)
    _emit_venn(
        fdr_pairs,
        save_dir,
        f"{ds_name}_venn_diagram.png",
        subset_fontsize=subset_fontsize,
        label_fontsize=label_fontsize,
    )

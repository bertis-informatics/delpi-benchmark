"""
DelPi vs MSFragger-DDA+ on the HeLa NCE series (MSV000090552).
Yu et al., Nat. Commun. 2025 (https://doi.org/10.1038/s41467-025-58728-z),
"""

from pathlib import Path
import shutil

import polars as pl
import yaml

from delpi.search.config import SearchConfig
from delpi.search.search_manager import SearchManager
from delpi.search.search_state import SearchState
from delpi.utils.log_config import configure_logging
from delpi.utils.yaml_file import save_yaml

from benchmark import PROJECT_DIR
from benchmark.constant import tool_display_name_map
from benchmark.experiment_result import ExperimentResult

DATA_DIR = Path("/data1/benchmark/DDA/2022_HeLa")
REPORTS_DIR = PROJECT_DIR / "reports"
RUN_NCES = (22, 27, 32, 37, 42)
RUN_NAME = "2022_09_01_HeLa_500ng_16mzst_DDA_NCE_{}"
MATCHED_NCE_DIR = DATA_DIR / "delpi/cross_run"

Q_CUTOFF = 0.01
TARGET_TAG = "_HUMAN"  # entrapment entries keep it: sp|entrapment__0_P51451|...
ENTRAPMENT_TAG = "entrapment_"
ENTRAPMENT_RATIO = 1.0  # one shuffled copy per target protein

# Each run searched with a library predicted at its own NCE (fragment.nce).
DELPI_RESULTS = {
    "DelPi (matched NCE)": MATCHED_NCE_DIR / "pmsm_results.parquet",
}
FRAGPIPE_RESULTS = {
    tool_display_name_map["fragpipe"]: DATA_DIR / "fragpipe_ddaplus_entrapment",
    "MSFragger-DDA": DATA_DIR / "fragpipe_dda_entrapment",
}


def run_matched_nce_cross_run(device: str = "cuda") -> None:
    """DelPi's cross-run step over the per-run matched-NCE searches.

    The non-MBR part of SearchManager.execute_workflow after the per-run
    searches: rescoring retrained on all five runs (the per-run scores are
    not used), protein inference, global and run-level FDR, quantification.

    The step reads only library tables the NCE libraries share (precursor
    m/z and charge, peptidoforms, peptides, proteins; the NCE changes only
    the predicted spectra), so the NCE 22 library serves all runs. The
    .delpi.h5 files are copied because the step writes the new scores into
    them. The searches ran on another server with /data1 mounted at
    /data/hdd1.
    """
    params = yaml.safe_load(
        (DATA_DIR / "delpi/nce22/params.yaml")
        .read_text()
        .replace("/data/hdd1/", "/data1/")
    )
    params["input_files"] = [
        str(DATA_DIR / f"mzML/{RUN_NAME.format(nce)}.mzML") for nce in RUN_NCES
    ]
    params["output_directory"] = str(MATCHED_NCE_DIR)
    MATCHED_NCE_DIR.mkdir(parents=True, exist_ok=True)
    save_yaml(MATCHED_NCE_DIR / "params.yaml", params)
    for nce in RUN_NCES:
        h5_name = f"{RUN_NAME.format(nce)}.delpi.h5"
        shutil.copyfile(
            DATA_DIR / f"delpi/nce{nce}/{h5_name}", MATCHED_NCE_DIR / h5_name
        )

    config = SearchConfig(MATCHED_NCE_DIR / "params.yaml")
    config.check_params()
    configure_logging(logfile_path=config.log_file_path)

    manager = SearchManager(config, specified_device=device)
    pmsm_df = manager.perform_global_tda(SearchState.FIRST_TDA)
    pmsm_df, pg_quant_df = manager.perform_quantification(pmsm_df)
    manager.save_pmsm_df(pmsm_df, pg_quant_df)


def classify(df: pl.DataFrame, separator: str) -> pl.DataFrame:
    """Label rows by their `proteins` with ExperimentResult's target-priority rule."""
    members = (
        pl.col("proteins")
        .str.split(separator)
        .list.eval(pl.element().str.strip_chars())
    )
    entrapment = pl.element().str.contains(ENTRAPMENT_TAG, literal=True)
    target = pl.element().str.contains(TARGET_TAG, literal=True) & ~entrapment
    return ExperimentResult._classify_membership(
        df.with_columns(
            has_target=members.list.eval(target).list.any(),
            has_entrapment=members.list.eval(entrapment).list.any(),
            has_other=members.list.eval(~(target | entrapment)).list.any(),
        )
    )


# Fig. 2a: peptide sequences per run
def delpi_peptides(tool: str, path: Path) -> pl.DataFrame:
    """Run-level peptide q <= 1%, as in the other benchmarks."""
    df = (
        pl.scan_parquet(path)
        .filter(~pl.col("is_decoy") & (pl.col("peptide_q_value") <= Q_CUTOFF))
        .select(run="run_name", peptide="peptide", proteins="fasta_id")
        .unique()
        .collect()
    )
    return classify(df, ";").with_columns(tool=pl.lit(tool))


def fragpipe_peptides(tool: str, result_dir: Path) -> pl.DataFrame:
    """peptide.tsv per run as reported (philosopher filter --sequential)."""
    frames = [
        pl.read_csv(
            path, separator="\t", columns=["Peptide", "Protein", "Mapped Proteins"]
        ).select(
            run=pl.lit(path.parent.name),
            peptide="Peptide",
            proteins=pl.concat_str(
                "Protein", "Mapped Proteins", separator=",", ignore_nulls=True
            ),
        )
        for path in sorted(result_dir.glob("*/peptide.tsv"))
    ]
    return classify(pl.concat(frames), ",").with_columns(tool=pl.lit(tool))


def peptide_report() -> pl.DataFrame:
    """Target peptide sequences per NCE, one column per tool."""
    return (
        pl.concat(
            [delpi_peptides(*item) for item in DELPI_RESULTS.items()]
            + [fragpipe_peptides(*item) for item in FRAGPIPE_RESULTS.items()]
        )
        .filter("is_target")
        .with_columns(nce=pl.col("run").str.extract(r"_NCE_(\d+)$").cast(pl.Int32))
        .group_by("nce", "tool")
        .agg(pl.col("peptide").n_unique())
        .pivot(on="tool", index="nce", values="peptide")
        .select("nce", *DELPI_RESULTS, *FRAGPIPE_RESULTS)
        .sort("nce")
    )


# Fig. 2d: protein groups at 1% FDR over all runs combined
def delpi_protein_groups(tool: str, path: Path) -> pl.DataFrame:
    df = (
        pl.scan_parquet(path)
        .filter(
            ~pl.col("is_decoy") & (pl.col("global_protein_group_q_value") <= Q_CUTOFF)
        )
        .select(protein_group="protein_group", proteins="protein_group")
        .unique()
        .collect()
    )
    return classify(df, ";").with_columns(tool=pl.lit(tool))


def fragpipe_protein_groups(tool: str, result_dir: Path) -> pl.DataFrame:
    """combined_protein.tsv: one ProteinProphet run over all five runs, 1% FDR."""
    df = pl.read_csv(
        result_dir / "combined_protein.tsv",
        separator="\t",
        columns=["Protein", "Indistinguishable Proteins"],
    ).select(
        protein_group="Protein",
        proteins=pl.concat_str(
            "Protein", "Indistinguishable Proteins", separator=",", ignore_nulls=True
        ),
    )
    return classify(df, ",").with_columns(tool=pl.lit(tool))


def protein_group_report() -> pl.DataFrame:
    """Target / entrapment protein groups and combined FDP (%) per tool."""
    rows = []
    tables = [delpi_protein_groups(*item) for item in DELPI_RESULTS.items()] + [
        fragpipe_protein_groups(*item) for item in FRAGPIPE_RESULTS.items()
    ]
    for df in tables:
        n_target = df.filter("is_target")["protein_group"].n_unique()
        n_entrapment = df.filter("is_entrapment")["protein_group"].n_unique()
        _, fdp = ExperimentResult._estimate_fdp(
            n_target, n_entrapment, ENTRAPMENT_RATIO
        )
        rows.append(
            {
                "tool": df["tool"][0],
                "target_protein_groups": n_target,
                "entrapment_protein_groups": n_entrapment,
                "FDP_comb": fdp * 100,
            }
        )
    return pl.DataFrame(rows)


def main():
    if not DELPI_RESULTS["DelPi (matched NCE)"].exists():
        run_matched_nce_cross_run()
    peptides = peptide_report()
    protein_groups = protein_group_report()
    peptides.write_csv(REPORTS_DIR / "2022_HeLa_peptides_by_NCE.tsv", separator="\t")
    protein_groups.write_csv(
        REPORTS_DIR / "2022_HeLa_protein_groups.tsv", separator="\t"
    )
    print(peptides)
    print(protein_groups)


if __name__ == "__main__":
    main()

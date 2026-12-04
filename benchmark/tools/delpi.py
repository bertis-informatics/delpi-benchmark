import polars as pl
import re

from delpi.search.config import SearchConfig
from benchmark.tools.base import BaseToolReader, get_seq_df
from delpi.chem.modification_param import (
    PROT_C_TERM_AA,
    PROT_N_TERM_AA,
    PEPT_C_TERM_AA,
    PEPT_N_TERM_AA,
)
from benchmark import PROJECT_DIR

terminal_chars = PROT_N_TERM_AA + PEPT_C_TERM_AA + PEPT_N_TERM_AA + PROT_C_TERM_AA


class DelPiReader(BaseToolReader):

    prot_infer_params = PROJECT_DIR / "benchmark/proteininfer/delpi_params.yaml"
    decoy_prefix = "decoy_"

    def __init__(
        self, output_dir, fasta_file, mbr_enabled, use_pyproteininference: bool = False
    ):
        super().__init__(
            output_dir,
            fasta_file,
            mbr_enabled,
            use_pyproteininference=use_pyproteininference,
        )

        if mbr_enabled and use_pyproteininference:
            raise ValueError("When MBR is enabled, cannot use pyproteininference")

    def _read(self) -> pl.DataFrame:

        search_config = SearchConfig(self.output_dir / "params.yaml")
        results_file = search_config.output_dir / "pmsm_results.parquet"

        if results_file.exists():
            df = pl.read_parquet(results_file)
        else:
            df = pl.read_csv(
                search_config.output_dir / "pmsm_results.tsv", separator="\t"
            )

        # add prefix for decoys
        df = df.with_columns(
            pl.when(pl.col("is_decoy"))
            .then(
                pl.col("fasta_id")
                .str.split(";")
                .list.eval(self.decoy_prefix + pl.element())
                .list.join(";")
            )
            .otherwise(pl.col("fasta_id"))
            .alias("fasta_id"),
        )
        df = df.with_columns(
            pl.col("modified_sequence").str.replace_all(
                f"[{re.escape(terminal_chars)}]", ""
            )
        ).with_columns(
            (-pl.col("score").cast(pl.Float64)).alias("protein_infer_score"),
            # DelPi no longer reports posterior_error; derive it here so
            # benchmark code can rank DelPi PmSMs like other tools' PEPs
            # (lower is better). Not a calibrated PEP.
            (1 - 1 / (1 + (-pl.col("score").cast(pl.Float64)).exp())).alias(
                "posterior_error"
            ),
        )

        if self.mbr:
            # For two pass search results, use library q-values instead of global q-values
            df = df.select(
                pl.exclude(
                    [
                        "global_precursor_q_value",
                        "global_peptide_q_value",
                        "global_protein_group_q_value",
                    ]
                )
            ).rename(
                {
                    "library_precursor_q_value": "global_precursor_q_value",
                    "library_peptide_q_value": "global_peptide_q_value",
                    "library_protein_group_q_value": "global_protein_group_q_value",
                }
            )

        return df

    def get_maxlfq_result(self):

        if (not self.use_pyproteininference) or (not self.require_protein_inference):
            maxlfq_results_file = (
                self.output_dir / "protein_group_maxlfq_results.parquet"
            )
            pg_quant_df = pl.read_parquet(maxlfq_results_file)
        else:
            from delpi.search.dia.max_lfq import maxlfq

            ## Run MaxLFQ for protein-groups from PyproteinInference results
            search_config = SearchConfig(self.output_dir / "params.yaml")

            pmsm_df = self.read()
            q_value_cutoff = search_config.q_value_cutoff
            df = (
                pmsm_df.filter(pl.col("is_decoy") == False)
                .filter(pl.col("global_protein_group_q_value") <= q_value_cutoff)
                .filter(
                    pl.col("ms2_quantity_normalized").is_not_null()
                    & (pl.col("ms2_quantity_normalized") > 0)
                )
            )
            # protein-group abundance is computed from run/RT-normalized
            # precursor quantities, not the raw ms2_quantity.
            pg_quant_df = maxlfq(
                df,
                min_peptides_per_protein=1,
                peptide_col="precursor_index",
                intensity_col="ms2_quantity_normalized",
            )

            run_df = pmsm_df.select(["run_index", "run_name"]).unique(
                ["run_index", "run_name"], keep="first"
            )

            pg_quant_df = pg_quant_df.join(run_df, on="run_index", how="left")

        return pg_quant_df


def test():

    reader = DelPiReader(
        r"/data1/benchmark/DIA/2023-LFQ-single-run/delpi_student",
        r"/data1/FASTA/Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta",
        # r"/data1/benchmark/DDA/CPTAC_COAD/delpi-entrap",
        # r"/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta",
        mbr_enabled=False,
        use_pyproteininference=False,
    )

    # df = pl.read_parquet('/data1/benchmark/DIA/2024-NeatPlasma/delpi/pmsm_results.first.parquet')
    # df.filter(pl.col("global_protein_group_q_value") <= 0.01)['protein_group'].n_unique()
    # df = reader._read()

    df = reader.read()
    pg_quant_df = reader.get_maxlfq_result()
    reader.count_protein_groups()
    reader.count_precursors()


# df = pl.read_csv('/data1/benchmark/DIA/2023-LFQ/delpi.bak/protein_inference_output.csv')
# df.filter(pl.col("Q_Value") <= 0.01)['GroupID'].n_unique()

import polars as pl

from benchmark.tools.base import BaseToolReader
from delpi.utils.fdr import calculate_q_value


class DIABertReader(BaseToolReader):

    prot_infer_params = None

    def _read(self) -> pl.DataFrame:

        df = pl.concat(
            [
                pl.read_csv(eval_path)
                for eval_path in self.output_dir.glob("*/*_precursor.csv")
            ]
        )
        df = df.with_columns(
            pl.col("PrecursorID").str.head(-1).alias("modified_sequence"),
            pl.col("PrecursorID").str.tail(1).cast(pl.Int32).alias("precursor_charge"),
            pl.lit(False, dtype=pl.Boolean).alias("is_decoy"),
            pl.col("FileName").str.replace_all(".mzML", "").alias("run_name"),
            pl.lit(0.0, dtype=pl.Float32).alias("global_precursor_q_value"),
            pl.lit(0.0, dtype=pl.Float32).alias("global_peptide_q_value"),
            pl.lit(0.0, dtype=pl.Float32).alias("precursor_q_value"),
            pl.lit(0.0, dtype=pl.Float32).alias("peptide_q_value"),
        ).rename({"ProteinID": "protein_id", "RT": "rt_in_seconds"})

        prot_df = (
            pl.concat(
                [
                    pl.read_csv(eval_path)
                    for eval_path in self.output_dir.glob("*/*_protein.csv")
                ]
            )
            .with_columns(
                pl.lit(0.0, dtype=pl.Float32).alias("global_protein_group_q_value"),
                pl.lit(0.0, dtype=pl.Float32).alias("protein_group_q_value"),
            )
            .rename({"ProteinID": "protein_id"})
            .with_columns(run_name=pl.col("FileName").str.replace_all(".mzML", ""))
        )
        prot_df = prot_df.join(
            self.seq_df.select(pl.col("protein_id", "fasta_id")),
            on="protein_id",
            how="left",
        )

        df = df.join(
            prot_df.select(
                pl.col(
                    "protein_id",
                    "fasta_id",
                    "global_protein_group_q_value",
                    "protein_group_q_value",
                )
            ),
            on="protein_id",
            how="left",
        ).with_columns(pl.col("fasta_id").alias("protein_group"))

        return df

    def __read(self) -> pl.DataFrame:

        seq_df = self.seq_df

        # interim per-precursor scoring file (target + decoy, all scores)
        eval_path = list(self.output_dir.rglob("**/finetune/output/result_*_eval.csv"))[
            0
        ]
        # filename: result_<run>.mzML_eval.csv
        run_name = eval_path.stem[len("result_") : -len(".mzML_eval")]

        df = pl.read_csv(eval_path)
        # decoy transition_group_id is prefixed with "DECOY_"; strip before
        # joining against the lib whose decoy peptides have no such prefix
        df = df.with_columns(
            modified_sequence=pl.col("transition_group_id")
            .str.head(-1)
            .str.strip_prefix("DECOY_"),
            precursor_charge=pl.col("transition_group_id").str.tail(1).cast(pl.Int32),
            is_decoy=(pl.col("label") == 0.0),
            run=pl.lit(run_name, dtype=pl.String),
            rt_in_seconds=pl.col("RT"),
        )

        # peptide -> protein mapping from spectral library (1:1 by design)
        lib_df = self._load_lib_mapping()
        df = df.join(
            lib_df,
            on=["modified_sequence", "precursor_charge"],
            how="left",
        )

        # precursor-level q-value from score (higher = better)
        df = calculate_q_value(
            df,
            score_column="score",
            score_sort_descending=True,
            out_column="precursor_q_value",
        )

        # join seq_df to get fasta_id (null for decoys: lib protein_id is "rev_sp|...")
        df = df.join(
            seq_df.select(pl.col("protein_id", "fasta_id")),
            on="protein_id",
            how="left",
        )

        # single-run: global q-value equals run-specific q-value
        df = df.with_columns(
            global_precursor_q_value=pl.col("precursor_q_value"),
        ).drop(["transition_group_id", "label", "file_name", "iRT", "RT"])

        self.df = df
        return df

    def _load_lib_mapping(self) -> pl.DataFrame:
        """Deduped (modified_sequence, precursor_charge) -> protein_id mapping
        from the DIA-BERT spectral library. Cached as parquet next to the tsv.
        """
        lib_tsv = self.output_dir / "diann-speclib.filtered.tsv"
        lib_pq = lib_tsv.with_suffix(".peptide_protein.parquet")
        if lib_pq.exists():
            return pl.read_parquet(lib_pq)

        lib_df = (
            pl.scan_csv(lib_tsv, separator="\t")
            .select(
                pl.col("FullUniModPeptideName").alias("modified_sequence"),
                pl.col("PrecursorCharge").cast(pl.Int32).alias("precursor_charge"),
                pl.col("ProteinID").alias("protein_id"),
            )
            .unique()
            .collect()
        )
        lib_df.write_parquet(lib_pq)
        return lib_df


def test():

    fasta_file = r"/data1/benchmark/DIA/2023-LFQ/FASTA/Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta"
    reader = DIABertReader(
        r"/data1/benchmark/DIA/2023-LFQ-single-run/diabert",
        fasta_file,
        mbr_enabled=False,
    )
    df = reader.read()
    reader.count_protein_groups()
    reader.count_precursors()

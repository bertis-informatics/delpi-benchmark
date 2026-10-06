import polars as pl

from benchmark.tools.base import BaseToolReader, get_seq_df
from benchmark import PROJECT_DIR
from delpi.utils.fdr import calculate_q_value


class SageReader(BaseToolReader):

    prot_infer_params = PROJECT_DIR / "benchmark/proteininfer/sage_params.yaml"
    decoy_prefix = "rev_"

    def _read(self) -> pl.DataFrame:

        col_map = {
            "filename": "run_name",
            "scannr": "frame_num",
            "charge": "precursor_charge",
            "peptide": "modified_sequence",
            "proteins": "fasta_id",
            "spectrum_q": "psm_q_value",
            "peptide_q": "peptide_q_value",
            "is_decoy": "is_decoy",
            "posterior_error": "posterior_error",
            "sage_discriminant_score": "score",
        }
        file_path = self.output_dir / "results.sage.parquet"
        df = (
            pl.read_parquet(file_path)
            .rename(col_map)
            .with_columns(pl.col("posterior_error").exp())
            .with_columns(pl.col("run_name").str.replace_all(".mzML", ""))
        )

        dfs = []
        for run_name, run_df in df.group_by("run_name"):
            run_name = run_name[0]
            pre_df = run_df.group_by(["modified_sequence", "precursor_charge"]).agg(
                pl.col("score", "is_decoy").sort_by("score").last()
            )
            pre_df = calculate_q_value(
                pre_df,
                out_column="precursor_q_value",
                score_column="score",
                score_sort_descending=True,
            )
            pre_df = pre_df.select(
                pl.col(
                    "modified_sequence",
                    "precursor_charge",
                    "precursor_q_value",
                )
            ).with_columns(pl.lit(run_name).alias("run_name"))
            dfs.append(pre_df)

        df = df.join(
            pl.concat(dfs),
            on=["run_name", "modified_sequence", "precursor_charge"],
            how="left",
        )

        pre_df = df.group_by(["modified_sequence", "precursor_charge"]).agg(
            pl.col("score", "is_decoy").sort_by("score").last()
        )
        pre_df = calculate_q_value(pre_df, out_column="global_precursor_q_value")

        pep_df = df.group_by(["modified_sequence"]).agg(
            pl.col("score", "is_decoy").sort_by("score").last()
        )
        pep_df = calculate_q_value(pep_df, out_column="global_peptide_q_value")

        df = df.join(
            pre_df.select(
                pl.col(
                    "modified_sequence", "precursor_charge", "global_precursor_q_value"
                )
            ),
            on=["modified_sequence", "precursor_charge"],
            how="left",
        ).join(
            pep_df.select(pl.col("modified_sequence", "global_peptide_q_value")),
            on=["modified_sequence"],
            how="left",
        )

        # remove low confidence precursors
        df = df.filter(pl.col("global_precursor_q_value") <= 0.05)

        df = (
            df.with_columns(
                pl.col("modified_sequence")
                .str.replace_all(r"[+15.9949]", "(UniMod:35)", literal=True)
                .str.replace_all(r"[+42.0106]", "(UniMod:1)", literal=True)
                .str.replace_all(r"[+79.9663]", "(UniMod:21)", literal=True)
                .str.replace_all(r"[+57.0215]", "(UniMod:4)", literal=True)
                .str.replace_all(r"[+229.1629]", "(UniMod:737)", literal=True)
                .str.replace_all(r"-", "", literal=True)
            )
            # .with_columns(modified_sequence=("_" + pl.col("modified_sequence") + "."))
            # .with_columns(proteotypic=~pl.col("fasta_id").str.contains(";"))
            # .select(pl.exclude("is_decoy"))
        )

        return df


def test():

    fasta_file = r"/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta"
    reader = SageReader(
        r"/data1/benchmark/DDA/CPTAC_COAD/sage", fasta_file, mbr_enabled=False
    )
    df = reader.read()
    reader.count_precursors()
    reader.count_protein_groups()

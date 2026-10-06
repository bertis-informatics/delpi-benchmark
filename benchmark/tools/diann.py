import polars as pl
from pathlib import Path

from benchmark.tools.base import BaseToolReader, get_seq_df


class DIANNReader(BaseToolReader):

    prot_infer_params = None
    decoy_prefix = None

    def _read(self) -> pl.DataFrame:

        seq_df = self.seq_df
        file_path = self.output_dir / "report.parquet"
        df = pl.read_parquet(file_path)
        num_runs = df["Run"].n_unique()

        col_map = {
            "Run": "run_name",
            "Modified.Sequence": "modified_sequence",
            "Precursor.Charge": "precursor_charge",
            "Protein.Group": "protein_group",
            "Protein.Ids": "fasta_id",
            "Decoy": "is_decoy",
            "Q.Value": "precursor_q_value",
            "PG.Q.Value": "protein_group_q_value",
        }

        if self.mbr:
            col_map.update(
                {
                    "Lib.Q.Value": "global_precursor_q_value",
                    "Lib.PG.Q.Value": "global_protein_group_q_value",
                }
            )
        else:
            col_map.update(
                {
                    "Global.Q.Value": "global_precursor_q_value",
                    "Global.PG.Q.Value": "global_protein_group_q_value",
                }
            )

        df = (
            df.rename(col_map)
            .cast({"is_decoy": pl.Boolean})
            .with_columns(
                pl.col("global_precursor_q_value").alias("global_peptide_q_value"),
            )
        )

        prot_id_to_fasta_id = {
            row[0]: row[1]
            for row in seq_df.select(pl.col("protein_id", "fasta_id")).iter_rows()
        }

        def convert_prot_id(prot_id: str) -> str:
            ids = prot_id.split(";")
            fasta_ids = [
                prot_id_to_fasta_id[id_] if id_ in prot_id_to_fasta_id else id_
                for id_ in ids
            ]
            return ";".join(fasta_ids)

        df = df.with_columns(
            protein_group=pl.col("protein_group").map_elements(convert_prot_id)
        ).with_columns(fasta_id=pl.col("fasta_id").map_elements(convert_prot_id))

        return df

    def get_maxlfq_result(self):
        q_df = (
            self.df.filter(
                (pl.col("is_decoy") == False)
                & (pl.col("global_protein_group_q_value") <= self.q_value_cutoff)
                & (pl.col("protein_group_q_value") <= self.q_value_cutoff)
                & (pl.col("PG.MaxLFQ").is_not_null())
                & (pl.col("PG.MaxLFQ").is_not_nan())
                & (pl.col("PG.MaxLFQ") > 0)
            )
            .group_by("run_name", "protein_group")
            .agg(pl.col("PG.MaxLFQ").first().alias("abundance"))
        )

        return q_df


def test():

    fasta_file = r"/data1/benchmark/DIA/2023-LFQ/FASTA/Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta"

    reader = DIANNReader(
        r"/data1/benchmark/DIA/2023-LFQ/diann-2.6.0", fasta_file, mbr_enabled=True
    )
    df = reader.read()
    pg_df = reader.get_maxlfq_result()

    reader.count_protein_groups()
    reader.count_precursors()

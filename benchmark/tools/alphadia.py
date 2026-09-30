import polars as pl

from delpi.chem.modification import Modification
from benchmark.tools.base import BaseToolReader


class AlphaDIAReader(BaseToolReader):

    prot_infer_params = None
    decoy_prefix = "rev_"

    @staticmethod
    def get_modified_sequence(seq: str, mod_ids: str, mod_sites: str) -> str:
        if mod_ids is None or len(mod_ids) < 1:
            return seq

        seq = list(seq)
        mod_ids = mod_ids.split(";")
        mod_sites = map(int, mod_sites.split(";"))
        for mod_id, pos in zip(mod_ids, mod_sites):
            mod_name = mod_id.split("@")[0]
            unimod_id = Modification.get(mod_name).accession_num
            pos = len(seq) - 1 if pos == -1 else pos - 1
            seq[pos] += f"(UniMod:{unimod_id})"
        return "".join(seq)

    def _read(self) -> pl.DataFrame:

        seq_df = self.seq_df
        output_dir = self.output_dir

        # refer to https://alphadia.readthedocs.io/en/latest/methods/output-format.html
        # file_path = r"/data1/benchmark/DIA/2022-NeatPlasma/alphadia/precursors.tsv"
        col_map = {
            "raw.name": "run_name",
            "precursor.charge": "precursor_charge",
            "modified_sequence": "modified_sequence",
            "pg.proteins": "fasta_id",
            "pg.name": "protein_group",
            "precursor.decoy": "is_decoy",
            "precursor.proba": "posterior_error",
            "precursor.score": "score",
            "precursor.qval": "precursor_q_value",
            "pg.qval": "global_protein_group_q_value",
        }

        df = pl.read_parquet(output_dir / "precursors.parquet")
        num_runs = df["raw.name"].n_unique()
        df = df.with_columns(
            pl.when(pl.col("precursor.mods").is_null())
            .then(pl.col("precursor.sequence"))
            .otherwise(
                pl.struct(
                    ["precursor.sequence", "precursor.mods", "precursor.mod_sites"]
                ).map_elements(
                    lambda x: self.get_modified_sequence(
                        x["precursor.sequence"],
                        x["precursor.mods"],
                        x["precursor.mod_sites"],
                    ),
                    return_dtype=pl.String,
                )
            )
            .alias("modified_sequence")
        )

        if num_runs == 1:
            global_precursor_q_value = pl.col("precursor_q_value").alias(
                "global_precursor_q_value"
            )
            global_peptide_q_value = pl.col("precursor_q_value").alias(
                "global_peptide_q_value"
            )
        else:
            # AlphaDIA does not provide global_precursor_q_value, so we initialize it as None
            global_precursor_q_value = pl.lit(None, dtype=pl.Float32).alias(
                "global_precursor_q_value"
            )
            global_peptide_q_value = pl.lit(None, dtype=pl.Float32).alias(
                "global_peptide_q_value"
            )

        df = (
            df.rename(col_map)
            .cast({"is_decoy": pl.Boolean})
            .with_columns([global_precursor_q_value, global_peptide_q_value])
        )

        ## replace protein_id with fasta_id
        prot_id_to_fasta_id = {
            row[0]: row[1]
            for row in seq_df.select(pl.col("protein_id", "fasta_id")).iter_rows()
        }

        def map_fasta_id(protein_id_str, is_decoy) -> str:
            protein_index_list = protein_id_str.split(";")
            if is_decoy:
                fasta_ids = [
                    f"rev_{prot_id_to_fasta_id[pid]}" for pid in protein_index_list
                ]
            else:
                fasta_ids = [prot_id_to_fasta_id[pid] for pid in protein_index_list]
            return ";".join(fasta_ids)

        df = df.with_columns(
            protein_group=pl.struct(["protein_group", "is_decoy"]).map_elements(
                lambda x: map_fasta_id(
                    x["protein_group"],
                    x["is_decoy"],
                ),
                return_dtype=pl.String,
            ),
        ).with_columns(
            fasta_id=pl.struct(["fasta_id", "is_decoy"]).map_elements(
                lambda x: map_fasta_id(
                    x["fasta_id"],
                    x["is_decoy"],
                ),
                return_dtype=pl.String,
            ),
        )

        return df

    def get_maxlfq_result(self):
        q_df = (
            self.df.filter(
                (pl.col("is_decoy") == False)
                & (pl.col("global_protein_group_q_value") <= self.q_value_cutoff)
                & (pl.col("pg.intensity").is_not_null())
                & (pl.col("pg.intensity").is_not_nan())
                & (pl.col("pg.intensity") > 0)
                # & (pl.col("protein_group_q_value") <= self.q_value_cutoff)
            )
            .group_by("run_name", "protein_group")
            .agg(pl.col("pg.intensity").first().alias("abundance"))
        )

        return q_df


def test():

    fasta_file = r"/data1/benchmark/DIA/2023-LFQ/FASTA/Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta"

    reader = AlphaDIAReader(
        r"/data1/benchmark/DIA/2023-LFQ/alphadia", fasta_file, mbr_enabled=True
    )
    df = reader.read()
    reader.count_protein_groups()
    reader.count_precursors()
    # df.filter(pl.col("global_precursor_q_value") <= 0.01).unique(["modified_sequence", "precursor_charge"]).shape

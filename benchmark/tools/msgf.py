import polars as pl
from pathlib import Path

from benchmark.tools.base import BaseToolReader, get_seq_df
from delpi.utils.fdr import calculate_q_value
from benchmark import PROJECT_DIR


class MSGFReader(BaseToolReader):

    prot_infer_params = PROJECT_DIR / "benchmark/proteininfer/msgf_params.yaml"
    decoy_prefix = "XXX_"

    def get_output_files(self):
        return list(
            [
                f
                for f in Path(self.output_dir).glob("*.tsv")
                if not f.stem.startswith("protein_inference")
            ]
        )

    @staticmethod
    def convert_mzid_to_tsv(output_dir: Path) -> None:
        import subprocess

        output_dir = Path(output_dir)

        # for run_name, input_file in zip(search_config.run_names, search_config.input_files):
        for f in Path(output_dir).glob("*.mzid"):
            run_name = f.stem
            input_file = output_dir / f"{run_name}.mzid"
            output_file = output_dir / f"{run_name}.tsv"
            cmd = [
                "java",
                "-Xmx3500M",
                "-cp",
                "/data/software/msgf/MSGFPlus.jar",
                "edu.ucsd.msjava.ui.MzIDToTsv",
                "-showDecoy",
                "1",
                "-i",
                f"{input_file}",
                "-o",
                f"{output_file}",
            ]
            result = subprocess.run(cmd, capture_output=True, text=True)
            print("STDOUT:", result.stdout)

    def _read(self) -> pl.DataFrame:
        # file_path = r"/data1/benchmark/DDA/CPTAC_COAD/msgf"
        col_map = {
            # "ScanNum": "frame_num",
            "Charge": "precursor_charge",
            "Peptide": "modified_sequence",
            "Protein": "fasta_id",
            # "QValue": "precursor_q_value",
            # "PepQValue": "peptide_q_value",
            "SpecEValue": "spec_e_value",
        }

        dfs = []
        for tsv_file in self.get_output_files():
            df = (
                pl.read_csv(tsv_file, separator="\t", columns=list(col_map.keys()))
                .rename(col_map)
                .with_columns(pl.lit(tsv_file.stem).alias("run_name"))
                .with_columns(
                    # pl.col("fasta_id").str.contains("XXX_sp").alias("is_decoy")
                    (
                        pl.col("fasta_id")
                        .str.split(";")
                        .list.eval(pl.element().str.starts_with(self.decoy_prefix))
                        .list.all()
                    ).alias("is_decoy")
                )
                .with_columns(
                    # Remove cleavage info in fasta_id column (e.g. (pre=K,post=M))
                    # Make sure unique proteins in fasta_id
                    pl.col("fasta_id").str.replace_all(r"\([^)]*\)", "")
                )
                .with_columns(
                    pl.col("fasta_id").str.split(";").list.unique().list.join(";")
                )
            )

            # Calculate run-specific precursor q-values
            pre_df = df.group_by(["modified_sequence", "precursor_charge"]).agg(
                pl.col("spec_e_value", "is_decoy").sort_by("spec_e_value").first()
            )
            pre_df = calculate_q_value(
                pre_df,
                out_column="precursor_q_value",
                score_column="spec_e_value",
                score_sort_descending=False,
            )
            df = df.join(
                pre_df.select(
                    pl.col(
                        "modified_sequence",
                        "precursor_charge",
                        "precursor_q_value",
                    )
                ),
                on=["modified_sequence", "precursor_charge"],
                how="left",
            )
            dfs.append(df)

        df = pl.concat(dfs)

        pre_df = df.group_by(["modified_sequence", "precursor_charge"]).agg(
            pl.col("spec_e_value", "is_decoy").sort_by("spec_e_value").first()
        )
        pre_df = calculate_q_value(
            pre_df,
            out_column="global_precursor_q_value",
            score_column="spec_e_value",
            score_sort_descending=False,
        )

        pep_df = df.group_by(["modified_sequence"]).agg(
            pl.col("spec_e_value", "is_decoy").sort_by("spec_e_value").first()
        )
        pep_df = calculate_q_value(
            pep_df,
            out_column="global_peptide_q_value",
            score_column="spec_e_value",
            score_sort_descending=False,
        )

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

        df = df.with_columns(
            pl.col("modified_sequence")
            .str.replace_all(r"+15.995", "(UniMod:35)", literal=True)
            .str.replace_all(r"+42.011", "(UniMod:1)", literal=True)
            .str.replace_all(r"+79.966", "(UniMod:21)", literal=True)
            .str.replace_all(r"+57.021", "(UniMod:4)", literal=True)
            .str.replace_all(r"+229.163", "(UniMod:737)", literal=True)
        )

        return df


def test():

    fasta_file = r"/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta"

    reader = MSGFReader(
        r"/data1/benchmark/DDA/CPTAC_COAD/msgf",
        fasta_file=fasta_file,
        mbr_enabled=False,
    )

    df = reader.read()
    reader.count_precursors()
    reader.count_protein_groups()

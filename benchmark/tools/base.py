import csv
import polars as pl
from pathlib import Path
from typing import Dict, Any, Union
from abc import ABC, abstractmethod

from delpi.utils.yaml_file import load_yaml
from delpi.database.fasta_parser import FastaParser


def get_seq_df(fasta_file: Union[str, Path]) -> pl.DataFrame:
    fasta_parser = FastaParser(fasta_file)
    seq_df = fasta_parser.parse()
    seq_df = seq_df.with_columns(
        pl.col("fasta_id").str.split("|").list.get(0).alias("db"),
        pl.col("fasta_id").str.split("|").list.get(1).alias("protein_id"),
        pl.col("fasta_id").str.split("|").list.get(2).alias("protein_name"),
    )
    return seq_df


class BaseToolReader(ABC):
    """Base class for tool-specific result readers"""

    prot_infer_params = None
    decoy_prefix = None
    _required_columns = [
        "run_name",
        "modified_sequence",
        "precursor_charge",
        "protein_group",
        "fasta_id",
        "precursor_q_value",  # run-specific q-value
        "global_precursor_q_value",  # global / library(MBR) q-value
        "global_peptide_q_value",  # global / library(MBR) peptide q-value
        "global_protein_group_q_value",  # global / library(MBR) protein group q-value
        "is_decoy",
    ]

    def __init__(
        self,
        output_dir: Union[str, Path],
        fasta_file: Union[str, Path],
        mbr_enabled: bool,
        q_value_cutoff: float = 0.01,
        use_pyproteininference: bool = False,
    ):
        self.output_dir = Path(output_dir)
        self.df = None
        self.mbr = mbr_enabled
        self.q_value_cutoff = q_value_cutoff
        self.fasta_file = fasta_file
        self.seq_df = get_seq_df(fasta_file)
        self.use_pyproteininference = use_pyproteininference

    @property
    def required_columns(self):
        if self.prot_infer_params is None:
            return self._required_columns
        return list(self._required_columns) + [self.prot_infer_score_column]

    @property
    def require_protein_inference(self) -> bool:
        return self.prot_infer_params is not None

    @property
    def prot_infer_score_column(self) -> str:
        params = load_yaml(self.prot_infer_params)
        return params["parameters"]["score"]["psm_score"]

    # @property
    # def decoy_symbol(self) -> str:
    #     if self.prot_infer_params is None:
    #         return "decoy_"
    #     params = load_yaml(self.prot_infer_params)
    #     return params["parameters"]["identifiers"]["decoy_symbol"]

    def check_columns(self, df: pl.DataFrame):
        missing_columns = [
            col for col in self.required_columns if col not in df.columns
        ]
        if missing_columns:
            raise ValueError(f"Missing required columns: {missing_columns}")

    def read(self):
        df = self._read()
        print(
            f"Read results from tool output: {self.output_dir}, number of rows: {df.shape[0]}"
        )

        df = self._remove_conflicting_decoy_fasta_ids(df)
        df = self._run_protein_inference(df)

        self.check_columns(df)

        self.df = df
        return self.df

    @abstractmethod
    def _read(self) -> pl.DataFrame:
        """Read results from the tool's output file"""
        pass

    def _remove_conflicting_decoy_fasta_ids(self, df) -> pl.DataFrame:

        if self.decoy_prefix is None:
            return df

        conflict_expr = (pl.col("fasta_id").str.contains(self.decoy_prefix)) & (
            ~pl.col("fasta_id")
            .str.split(";")
            .list.eval(pl.element().str.starts_with(self.decoy_prefix))
            .list.all()
        )

        num_conflicts = df.filter(conflict_expr).shape[0]

        def _remove_decoys(fasta_ids: str | None) -> str | None:
            if fasta_ids is None or fasta_ids == "":
                return fasta_ids

            ids = fasta_ids.split(";")

            target_ids = [
                fasta_id
                for fasta_id in ids
                if not fasta_id.startswith(self.decoy_prefix)
            ]
            decoy_ids = [
                fasta_id for fasta_id in ids if fasta_id.startswith(self.decoy_prefix)
            ]

            # Conflict: both target and decoy mappings exist.
            if target_ids and decoy_ids:
                return ";".join(target_ids)

            return fasta_ids

        if num_conflicts > 0:
            df = df.with_columns(
                pl.when(conflict_expr)
                .then(
                    pl.col("fasta_id").map_elements(
                        _remove_decoys, return_dtype=pl.String
                    )
                )
                .otherwise(pl.col("fasta_id"))
                .alias("fasta_id")
            )

        print(f"Number of conflicting decoy fasta IDs removed: {num_conflicts}")

        return df

    def _run_protein_inference(self, df: pl.DataFrame) -> pl.DataFrame:
        from pyproteininference.pipeline import ProteinInferencePipeline

        if not self.require_protein_inference or not self.use_pyproteininference:
            return df

        output_dir = self.output_dir
        input_file = output_dir / "protein_inference_input.tsv"
        output_file = output_dir / "protein_inference_output.csv"

        df = df.drop(
            [
                "protein_group",
                "master_protein",
                "protein_group_q_value",
                "global_protein_group_q_value",
            ],
            strict=False,
        )

        if not output_file.exists():
            # make proteinIds with unique proteins
            interim_df = df.select(
                pl.col("modified_sequence").alias("peptide"),
                # .str.replace_all(r"\([^()]*\)", "")
                # .alias("peptide"),
                pl.col(self.prot_infer_score_column),
                pl.col("fasta_id").str.split(";").alias("protein_ids"),
            ).with_row_index("PSMId")

            with open(input_file, "w", newline="") as f:
                writer = csv.writer(f, delimiter="\t", lineterminator="\n")
                _ = writer.writerow(
                    ["PSMId", "peptide", self.prot_infer_score_column, "proteinIds"]
                )
                for psm_id, peptide, score, protein_ids in interim_df.iter_rows():
                    _ = writer.writerow([psm_id, peptide, score, *protein_ids])

            pipeline = ProteinInferencePipeline(
                parameter_file=self.prot_infer_params,
                combined_files=[input_file],
                output_filename=output_file,
            )
            pipeline.execute()

        df = self._merge_protein_infer_results(df, output_file)
        print(f"After protein-grouping, number of rows: {df.shape[0]}")

        return df

    def _merge_protein_infer_results(
        self, df: pl.DataFrame, output_file: Union[str, Path]
    ) -> pl.DataFrame:

        print(f"Reading protein inference results from {output_file}")
        out_df = pl.read_csv(output_file)

        pg_df = out_df.select(
            pl.col("Protein").str.split(";").alias("protein_group"),
            pl.col("Q_Value").alias("global_protein_group_q_value"),
            pl.col("Peptides").str.split(" ").alias("modified_sequence"),
        )

        pg_df = pg_df.with_columns(
            pl.col("protein_group").list.sort().list.join(";"),
        ).explode("modified_sequence")
        df = df.join(pg_df, on="modified_sequence", how="left")

        return df

    def count_precursors(self):
        return (
            self.df.filter(pl.col("is_decoy") == False)
            .filter(pl.col("global_precursor_q_value") <= self.q_value_cutoff)
            .unique(["modified_sequence", "precursor_charge"])
            .shape[0]
        )

    def count_protein_groups(self):
        return (
            self.df.filter(pl.col("is_decoy") == False)
            .filter(pl.col("global_protein_group_q_value") <= self.q_value_cutoff)[
                "protein_group"
            ]
            .n_unique()
        )

    def protein_groups(self) -> pl.DataFrame:
        return (
            self.df.filter(pl.col("is_decoy") == False)
            .filter(pl.col("global_protein_group_q_value") <= self.q_value_cutoff)[
                "protein_group"
            ]
            .unique()
            .to_list()
        )

    def get_maxlfq_result(self) -> pl.DataFrame:
        raise NotImplementedError()

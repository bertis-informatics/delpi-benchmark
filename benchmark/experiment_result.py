from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import polars as pl

from delpi.search.config import SearchConfig
from benchmark.experiment_setting import experiment_settings
from benchmark.tools import tool_to_reader_class


@dataclass(frozen=True)
class EntrapmentRatios:
    protein: float
    precursor: float


class ExperimentResult:

    PRECURSOR_ID_COLS = ["modified_sequence", "precursor_charge"]

    def __init__(
        self,
        dataset_name: str,
        reports_dir: str = "./delpi-benchmark/reports",
        global_q_cutoff: float = 0.01,
    ):
        self.dataset_name = dataset_name
        self.reports_dir = Path(reports_dir)
        self.global_q_cutoff = global_q_cutoff

        self.settings = experiment_settings[dataset_name]
        self.acq_method = self.settings["acq_method"]

        self.entrap_db = self.settings["entrapment"]

        target_db = self.settings["target"]
        self.target_db = [target_db] if isinstance(target_db, str) else list(target_db)

        self.base_data_dir = Path(f"/data1/benchmark/{self.acq_method}")
        self.dataset_dir = Path(
            self.settings.get(
                "output_dir",
                self.base_data_dir / self.dataset_name,
            )
        )

        delpi_output_dir = "delpi"
        for exp in self.settings["experiments"]:
            if exp["tool"] == "delpi":
                delpi_output_dir = exp["output_dir"]
                break

        self.search_config = SearchConfig(
            self.dataset_dir / delpi_output_dir / "params.yaml"
        )

        self._entrapment_ratio_cache: EntrapmentRatios | None = None

        mbr_enabled = self.settings.get("MBR", False)

        self._tool_readers = {}

        for exp in self.settings["experiments"]:

            name = exp["name"]
            tool = exp["tool"]
            output_dir = self.dataset_dir / exp["output_dir"]
            use_pyproteininference = exp.get("use_pyproteininference", False)

            if output_dir.exists() and tool in tool_to_reader_class:
                self._tool_readers[name] = tool_to_reader_class[tool](
                    output_dir,
                    self.search_config.fasta_file,
                    mbr_enabled=mbr_enabled,
                    use_pyproteininference=use_pyproteininference,
                )

    # ------------------------------------------------------------------
    # Reader handling
    # ------------------------------------------------------------------

    def iter_results(self):
        """Yield (tool_name, result_df) without reading files twice."""

        for tool_name, reader in self._tool_readers.items():
            if reader.df is None:
                reader.read()

            if reader.df is None:
                raise RuntimeError(
                    f"Reader for {tool_name} did not produce a dataframe."
                )

            yield tool_name, reader.df

    # ------------------------------------------------------------------
    # Target / entrapment classification
    # ------------------------------------------------------------------

    @staticmethod
    def _element_matches_any(patterns: list[str]) -> pl.Expr:
        """Expression used inside list.eval()."""

        if not patterns:
            return pl.lit(False)

        expr = pl.element().str.contains(
            patterns[0],
            literal=True,
        )

        for pattern in patterns[1:]:
            expr = expr | pl.element().str.contains(
                pattern,
                literal=True,
            )

        return expr

    def _with_membership_columns(
        self,
        df: pl.DataFrame,
        column: str,
    ) -> pl.DataFrame:
        """
        Add protein-database membership information for a semicolon-
        separated protein-ID column.

        Adds:
            has_target
            has_entrapment
            has_other
            all_entrapment
        """

        members = (
            pl.col(column)
            .fill_null("")
            .str.split(";")
            .list.eval(pl.element().str.strip_chars())
        )

        target_match = self._element_matches_any(self.target_db)

        entrapment_match = pl.element().str.contains(
            self.entrap_db,
            literal=True,
        )

        other_match = ~(target_match | entrapment_match)

        return df.with_columns(
            members.list.eval(target_match).list.any().alias("has_target"),
            members.list.eval(entrapment_match).list.any().alias("has_entrapment"),
            members.list.eval(other_match).list.any().alias("has_other"),
            members.list.eval(entrapment_match).list.all().alias("all_entrapment"),
        )

    @staticmethod
    def _classify_membership(df: pl.DataFrame) -> pl.DataFrame:
        """Apply the same target-priority rule to precursors and protein groups.

        A discovery with any original-target member is a target, including
        target/entrapment overlaps. Only exclusively entrapment discoveries
        count as entrapment; unclassified/other-only discoveries are excluded.

        Wen et al. retain original target peptides when removing overlaps
        from the foreign entrapment pool and classify mixed protein groups
        as targets (https://doi.org/10.1038/s41592-025-02719-x, Methods).
        """
        return df.with_columns(
            pl.col("has_target").alias("is_target"),
            (
                pl.col("has_entrapment")
                & ~pl.col("has_target")
                & ~pl.col("has_other")
            ).alias("is_entrapment"),
        ).filter(pl.col("is_target") | pl.col("is_entrapment"))

    # ------------------------------------------------------------------
    # Entrapment database-size ratios
    # ------------------------------------------------------------------

    def _load_sequence_df(self) -> pl.DataFrame:
        """Load non-decoy protein database and annotate DB membership."""

        path = self.search_config.db_dir / "sequence_df.parquet"

        seq_lf = pl.scan_parquet(path)

        # Future-proofing in case sequence_df later contains decoy proteins.
        if "is_decoy" in seq_lf.collect_schema().names():
            seq_lf = seq_lf.filter(~pl.col("is_decoy"))

        seq_df = seq_lf.select("protein_index", "fasta_id").collect()

        if seq_df["protein_index"].n_unique() != seq_df.height:
            raise ValueError("sequence_df contains duplicated protein_index values.")

        seq_df = self._with_membership_columns(
            seq_df,
            "fasta_id",
        )

        # A single protein accession should never belong to both species.
        overlap = seq_df.filter(pl.col("has_target") & pl.col("has_entrapment")).height

        if overlap:
            raise ValueError(
                f"{overlap} proteins match both target and entrapment "
                "database identifiers."
            )

        return seq_df

    def estimate_entrapment_ratio(self) -> EntrapmentRatios:

        if self._entrapment_ratio_cache is not None:
            return self._entrapment_ratio_cache

        seq_df = self._load_sequence_df()

        n_target_proteins = seq_df.filter(pl.col("has_target")).height
        n_entrapment_proteins = seq_df.filter(pl.col("has_entrapment")).height
        protein_r = n_entrapment_proteins / n_target_proteins

        mz_min, mz_max = self.settings["precursor_mz_range"]
        precursor_df = pl.scan_parquet(
            self.search_config.db_dir / "precursor_df.parquet"
        )
        peptide_df = pl.scan_parquet(self.search_config.db_dir / "peptide_df.parquet")
        modification_df = pl.scan_parquet(
            self.search_config.db_dir / "modification_df.parquet"
        )
        pre_df = (
            precursor_df.filter(pl.col("precursor_mz").is_between(mz_min, mz_max))
            .select("precursor_index", "peptidoform_index")
            .join(
                modification_df.select("peptidoform_index", "peptide_index"),
                on="peptidoform_index",
                how="left",
            )
            .join(
                peptide_df.select("peptide_index", "protein_index", "is_decoy"),
                on="peptide_index",
                how="left",
            )
            .filter(~pl.col("is_decoy"))
            .collect()
        )

        mapped_df = pre_df.explode("protein_index").join(
            seq_df.select(
                "protein_index",
                "has_target",
                "has_entrapment",
                "has_other",
            ),
            on="protein_index",
            how="left",
        )

        missing_mapping = mapped_df.filter(pl.col("has_target").is_null()).height

        if missing_mapping:
            raise ValueError(
                f"{missing_mapping} precursor-protein mappings "
                "could not be mapped to sequence_df."
            )

        precursor_space = self._classify_membership(
            mapped_df.group_by("precursor_index").agg(
                pl.col("has_target").any().alias("has_target"),
                pl.col("has_entrapment").any().alias("has_entrapment"),
                pl.col("has_other").any().alias("has_other"),
            )
        )

        n_target_precursors = precursor_space.filter(pl.col("is_target")).height
        n_entrapment_precursors = precursor_space.filter(pl.col("is_entrapment")).height
        precursor_r = n_entrapment_precursors / n_target_precursors

        ratios = EntrapmentRatios(
            protein=protein_r,
            precursor=precursor_r,
        )

        self._entrapment_ratio_cache = ratios

        return ratios

    # ------------------------------------------------------------------
    # Discovery-set preparation
    # ------------------------------------------------------------------

    def _prepare_precursor_discoveries(
        self,
        df: pl.DataFrame,
    ) -> pl.DataFrame:
        """
        Construct unique precursor discoveries at global q <= cutoff.

        Target-entrapment shared precursors count as targets, consistently
        with protein groups and the precursor database-size ratio.
        """

        q_col = "global_precursor_q_value"

        tmp_df = df.filter(~pl.col("is_decoy")).select(
            *self.PRECURSOR_ID_COLS,
            "fasta_id",
            q_col,
        )

        tmp_df = self._with_membership_columns(
            tmp_df,
            "fasta_id",
        )

        # One precursor can occur in many runs / rows.
        # Membership is aggregated first; q-value is not part of identity.

        tmp_df = (
            tmp_df.group_by(self.PRECURSOR_ID_COLS)
            .agg(
                pl.col(q_col).min().alias(q_col),
                pl.col("has_target").any().alias("has_target"),
                pl.col("has_entrapment").any().alias("has_entrapment"),
                pl.col("has_other").any().alias("has_other"),
            )
            .filter(
                pl.col(q_col).is_not_null() & (pl.col(q_col) <= self.global_q_cutoff)
            )
        )

        return self._classify_membership(tmp_df)

    def _prepare_protein_group_discoveries(
        self,
        df: pl.DataFrame,
    ) -> pl.DataFrame:
        """
        Construct unique protein-group discoveries at global q <= cutoff.

        Following the protein-level entrapment convention:
          - any group containing an original-target protein -> target
          - a group is entrapment only when all proteins are entrapment
        """

        q_col = "global_protein_group_q_value"
        tmp_df = (
            df.filter(
                ~pl.col("is_decoy")
                & pl.col("protein_group").is_not_null()
                & pl.col(q_col).is_not_null()
                & (pl.col(q_col) <= self.global_q_cutoff)
            )
            .select("protein_group", q_col)
            .unique("protein_group")
        )

        tmp_df = self._with_membership_columns(
            tmp_df,
            "protein_group",
        )

        return self._classify_membership(tmp_df)

    # ------------------------------------------------------------------
    # FDP calculation
    # ------------------------------------------------------------------

    @staticmethod
    def _estimate_fdp(
        n_target: int,
        n_entrapment: int,
        ratio: float,
    ) -> tuple[float | None, float | None]:

        n_total = n_target + n_entrapment

        if n_total == 0:
            return None, None

        fdp_lower = n_entrapment / n_total
        fdp_combined = n_entrapment * (1 + 1 / ratio) / n_total

        return fdp_lower, fdp_combined

    def generate_summary(self) -> pl.DataFrame:
        """Report non-decoy discoveries and FDPs at the configured q cutoff.

        Each total is target + entrapment, matching the corresponding FDP
        denominator. Other/unclassified discoveries are not in these totals.
        """

        ratios = self.estimate_entrapment_ratio()
        rows = []

        for tool_name, df in self.iter_results():
            row = {"tool": tool_name}

            precursor_df = self._prepare_precursor_discoveries(df)
            n_target = precursor_df.filter(pl.col("is_target")).height
            n_entrapment = precursor_df.filter(pl.col("is_entrapment")).height
            fdp_lb, fdp_comb = self._estimate_fdp(
                n_target,
                n_entrapment,
                ratios.precursor,
            )
            row.update(
                {
                    "total_precursors": n_target + n_entrapment,
                    "target_precursors": n_target,
                    "entrapment_precursors": n_entrapment,
                    "FDP_lb": fdp_lb * 100 if fdp_lb is not None else None,
                    "FDP_comb": fdp_comb * 100 if fdp_comb is not None else None,
                }
            )

            pg_df = self._prepare_protein_group_discoveries(df)
            n_target = pg_df.filter(pl.col("is_target")).height
            n_entrapment = pg_df.filter(pl.col("is_entrapment")).height

            fdp_lb, fdp_comb = self._estimate_fdp(
                n_target,
                n_entrapment,
                ratios.protein,
            )
            row.update(
                {
                    "total_protein_groups": n_target + n_entrapment,
                    "target_protein_groups": n_target,
                    "entrapment_protein_groups": n_entrapment,
                    "FDP_lb_pg": fdp_lb * 100 if fdp_lb is not None else None,
                    "FDP_comb_pg": fdp_comb * 100 if fdp_comb is not None else None,
                }
            )

            rows.append(row)

        return pl.DataFrame(rows)

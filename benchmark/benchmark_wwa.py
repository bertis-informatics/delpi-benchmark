from pathlib import Path
import polars as pl


def extract_exp_info(df, run_column):
    return (
        df.with_columns(
            # _5430_  -> 54
            # _8645_  -> 86
            # _11860_ -> 118
            # _246120_ -> 246
            pl.col(run_column)
            .str.extract(r"_(54|86|118|246)\d+_02ng_", 1)
            .cast(pl.Int32)
            .alias("injection_time"),
            # _2mz_   -> 2.0
            # _12mz_  -> 12.0
            # _1_6mz_ -> 1.6
            pl.col(run_column)
            .str.extract(r"_02ng_(\d+(?:_\d+)?)mz_\d+$", 1)
            .str.replace("_", ".")
            .cast(pl.Float32)
            .alias("isolation_window"),
            # Last number in run name
            # ..._2mz_1 -> 1
            # ..._2mz_2 -> 2
            pl.col(run_column)
            .str.extract(r"_(\d+)$", 1)
            .cast(pl.Int32)
            .alias("replicate"),
        )
        .filter(pl.col("isolation_window") >= 2)
        .sort(["injection_time", "isolation_window", "replicate"])
    )


def get_fragpipe_counts():
    peptide_df = pl.read_csv(
        "/data1/benchmark/DDA/WWA/fragpipe/combined_modified_peptide.tsv",
        separator="\t",
    )

    suffix = " Match Type"
    columns = [c for c in peptide_df.columns if c.endswith(suffix)]

    counts = [
        {
            "run": col.removesuffix(suffix),
            "count": peptide_df.select((pl.col(col) == "MS/MS").sum()).item(),
        }
        for col in columns
    ]
    count_df = pl.DataFrame(counts)

    # count_df = _count_peptides_per_run(peptide_df, mode="msms")
    # count_df = count_df.filter(
    #     pl.col("run").str.starts_with("118") | pl.col("run").str.starts_with("54")
    # )

    count_df = count_df.with_columns(
        pl.col("run").str.extract(r"^(\d+)_", 1).cast(pl.Int32).alias("injection_time"),
        pl.col("run")
        .str.extract(r"^\d+_\d+_(.+)mz_\d+$", 1)
        .str.replace("_", ".")
        .cast(pl.Float32)
        .alias("isolation_window"),
        pl.col("run").str.extract(r"_(\d+)$", 1).cast(pl.Int32).alias("replicate"),
    ).filter(pl.col("isolation_window") >= 2)

    return count_df


def get_chimerys_counts():
    base_dir = Path("/data1/benchmark/DDA/WWA/proteomediscoverer")

    peptide_df = pl.read_csv(
        base_dir / "DDA_1.6-48mz_30m_PeptideGroups.txt",
        separator="\t",
        infer_schema_length=0,
    )
    meta_df = pl.read_csv(
        base_dir / "DDA_1.6-48mz_30m_StudyInformation.txt",
        separator="\t",
    )

    prefix = "Ex_AuLC1_30m_2D19_3_20um30cm_SPE50_15118120_OTOT"

    # Keep only the dataset used for this comparison
    meta_df = meta_df.filter(
        pl.col("Sample Identifier").str.starts_with(prefix)
    ).with_columns(pl.col("Sample Identifier").alias("run"))

    counts = []
    for row in meta_df.select("File ID", "run").iter_rows(named=True):
        file_id = row["File ID"]
        run = row["run"]

        col = f"Found in Sample: {file_id}: Sample"

        if col not in peptide_df.columns:
            continue

        count = peptide_df.select(
            (pl.col(col).cast(pl.String).str.strip_chars() == "High").sum()
        ).item()

        counts.append(
            {
                "run": run,
                "count": count,
            }
        )
    return pl.DataFrame(counts)


def get_delpi_counts():
    df = pl.read_parquet("/data1/benchmark/DDA/WWA/delpi/pmsm_results.parquet")
    return (
        df.filter((pl.col("peptide_q_value") <= 0.01) & (pl.col("is_decoy") == False))
        .group_by("run_name")
        .agg(pl.col("peptidoform_index").n_unique().alias("count"))
    )


def generate_report():
    delpi_df = extract_exp_info(get_delpi_counts(), run_column="run_name")
    chimerys_df = get_chimerys_counts()
    fragpipe_df = get_fragpipe_counts()

    comparison_df = (
        delpi_df.rename({"count": "delpi_count"})
        .join(
            chimerys_df.select(["run", "count"]).rename({"count": "chimerys_count"}),
            left_on="run_name",
            right_on="run",
            how="inner",
        )
        .join(
            fragpipe_df.select(
                ["injection_time", "isolation_window", "replicate", "count"]
            ).rename({"count": "fragpipe_count"}),
            on=["injection_time", "isolation_window", "replicate"],
            how="inner",
        )
    )

    comparison_df.write_csv(
        "./delpi-benchmark/reports/WWA_peptide_counts.tsv", separator="\t"
    )

    comparison_df.group_by(["injection_time", "isolation_window"]).agg(
        pl.col("delpi_count").mean().alias("DelPi"),
        pl.col("chimerys_count").mean().alias("CHIMERYS"),
        pl.col("fragpipe_count").mean().alias("FragPipe"),
    ).sort(["injection_time", "isolation_window"]).write_csv(
        "./delpi-benchmark/reports/WWA_peptide_avg_counts.tsv", separator="\t"
    )

from pathlib import Path

from benchmark.experiment_setting import experiment_settings
from benchmark.experiment_result import ExperimentResult
from benchmark.venn_diagram import (
    generate_venn_diagrams,
    generate_venn_diagrams_by_plain_peptide,
)

figures_dir = Path("./delpi-benchmark/figures")
figures_dir.mkdir(exist_ok=True, parents=True)

dataset_names = list(experiment_settings)


for dataset_name in dataset_names:
    # dataset_name = dataset_names[1]
    exp_result = ExperimentResult(dataset_name)

    df = exp_result.generate_summary()

    df.write_csv(
        exp_result.reports_dir / f"{dataset_name}_sensitivity.tsv", separator="\t"
    )

    if dataset_name.startswith("Ablation"):
        continue

    if exp_result.settings["acq_method"] == "DIA":
        if dataset_name == "2023-LFQ-single-run":
            del exp_result._tool_readers["diabert"]
        elif "alphadia" in exp_result._tool_readers:
            del exp_result._tool_readers["alphadia"]
    else:
        if "diann-2.6.0" in exp_result._tool_readers:
            del exp_result._tool_readers["diann-2.6.0"]
        if "delpi-native-pg" in exp_result._tool_readers:
            del exp_result._tool_readers["delpi-native-pg"]

    generate_venn_diagrams(
        figures_dir,
        exp_result,
        label_fontsize=14,
        subset_fontsize=12,
    )
    generate_venn_diagrams_by_plain_peptide(
        save_dir=figures_dir,
        exp_result=exp_result,
        label_fontsize=14,
        subset_fontsize=12,
    )

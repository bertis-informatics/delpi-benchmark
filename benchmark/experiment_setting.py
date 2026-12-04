tools = {
    "DIA": ["alphadia", "diann-2.6.0", "delpi"],
    "DDA": ["msgf", "sage", "delpi", "fragpipe"],
}


def _default_experiments(acq_method: str):
    experiments = []
    for tool in tools[acq_method]:
        experiment = {
            "name": tool,
            "tool": tool,
            "output_dir": tool,
            "use_pyproteininference": False if acq_method == "DIA" else True,
        }
        experiments.append(experiment)

    if acq_method == "DDA":
        experiment = {
            "name": "delpi-native-pg",
            "tool": "delpi",
            "output_dir": "delpi",
            "use_pyproteininference": False,
        }
        experiments.append(experiment)

    return experiments


# Ablation: scoring model per training path (name -> output_dir)
ablation_models = {
    "Scratch Stage-1": "scratch-stage1",
    "Scratch Stage-2": "scratch-stage2",
    "MAE Stage-1": "mae-stage1",
    "MAE Stage-2": "mae-stage2",
    "MAE Stage-2 + KD": "mae-stage2-kd",
}


def _ablation_experiments():
    return [
        {"name": name, "tool": "delpi", "output_dir": output_dir}
        for name, output_dir in ablation_models.items()
    ]


experiment_settings = {
    "2023-LFQ": {
        "acq_method": "DIA",
        "entrapment": "ARATH",
        "target": ["MOUSE", "YEAST"],
        "output_dir": "/data1/benchmark/DIA/2023-LFQ",
        "precursor_mz_range": (300, 1300),
        "MBR": True,
        "experiments": _default_experiments("DIA"),
        "fasta": "/data1/FASTA/Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta",
    },
    "2023-LFQ-single-run": {
        "acq_method": "DIA",
        "entrapment": "ARATH",
        "target": ["MOUSE", "YEAST"],
        "output_dir": "/data1/benchmark/DIA/2023-LFQ-single-run",
        "precursor_mz_range": (300, 1300),
        "MBR": False,
        "experiments": _default_experiments("DIA")
        + [
            {
                "name": "diabert",
                "tool": "diabert",
                "output_dir": "diabert",
                "use_pyproteininference": False,
            }
        ],
        "fasta": "/data1/FASTA/Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta",
    },
    "Ablation-DDA": {
        "acq_method": "DDA",
        "entrapment": "ARATH",
        "target": "HUMAN",
        "output_dir": "/data1/benchmark/Ablation/DDA",  # one CPTAC_COAD run
        "precursor_mz_range": (300, 1800),
        "MBR": False,
        "experiments": _ablation_experiments(),
        "fasta": "/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta",
    },
    "Ablation-DIA": {
        "acq_method": "DIA",
        "entrapment": "ARATH",
        "target": ["MOUSE", "YEAST"],
        "output_dir": "/data1/benchmark/Ablation/DIA",  # one 2023-LFQ run
        "precursor_mz_range": (300, 1300),
        "MBR": False,
        "experiments": _ablation_experiments(),
        "fasta": "/data1/FASTA/Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta",
    },
    "2024-NeatPlasma": {
        "acq_method": "DIA",
        "entrapment": "ARATH",
        "target": "HUMAN",
        "output_dir": "/data1/benchmark/DIA/2024-NeatPlasma",
        "precursor_mz_range": (380, 980),
        "MBR": True,
        "experiments": _default_experiments("DIA"),
        "fasta": "/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta",
    },
    "2025-SCP": {
        "acq_method": "DIA",
        "entrapment": "ARATH",
        "target": "HUMAN",
        "output_dir": "/data1/benchmark/DIA/2025-SCP",
        "precursor_mz_range": (400, 800),
        "MBR": True,
        "experiments": _default_experiments("DIA"),
        "fasta": "/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta",
    },
    "2024-Mouse-Phospho": {
        "acq_method": "DIA",
        "entrapment": "YEAST",
        "target": "MOUSE",
        "output_dir": "/data1/benchmark/DIA/2024-Mouse-Phospho",
        "precursor_mz_range": (380, 980),
        "MBR": True,
        "experiments": [
            {
                "name": "diann-2.6.0",
                "tool": "diann-2.6.0",
                "output_dir": "diann-2.6.0",
                "use_pyproteininference": False,
            },
            {
                "name": "delpi",
                "tool": "delpi",
                "output_dir": "delpi",
                "use_pyproteininference": False,
            },
        ],
        "fasta": "/data1/FASTA/Fasta-Merged_MusScereIRT-Review_10090-Total_559292-iRT_Fusion-20211103.fasta",
    },
    "CPTAC_COAD": {
        "acq_method": "DDA",
        "entrapment": "ARATH",
        "target": "HUMAN",
        "output_dir": "/data1/benchmark/DDA/CPTAC_COAD",
        "precursor_mz_range": (300, 1800),
        "MBR": False,
        "experiments": _default_experiments("DDA")
        + [
            {
                "name": "diann-2.6.0",
                "tool": "diann-2.6.0",
                "output_dir": "diann-2.6.0",
                "use_pyproteininference": False,
            }
        ],
        "fasta": "/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta",
    },
    "CPTAC_LUAD_Phospho": {
        "acq_method": "DDA",
        "entrapment": "ARATH",
        "target": "HUMAN",
        "output_dir": "/data1/benchmark/DDA/CPTAC_LUAD_Phospho",
        "MBR": False,
        "precursor_mz_range": (350, 1800),
        "experiments": _default_experiments("DDA"),
        "fasta": "/data1/FASTA/2026-09-07-reviewed-UP000005640-UP000006548.fasta",
    },
    # "WWA": {
    #     "acq_method": "DDA",
    #     "entrapment": None,
    #     "target": "HUMAN",
    #     "output_dir": "/data1/benchmark/DDA/WWA",
    #     "MBR": False,
    #     "precursor_mz_range": (375, 1575),
    #     "experiments": [
    #         exp for exp in _default_experiments("DDA") if exp["name"] != "msgf"
    #     ],
    #     "fasta": "/data1/benchmark/DDA/WWA/uniprot_reviewed_UP000005640_2022_08_11.fasta",
    # },
    # "CPTAC_COAD_test": {
    #     "acq_method": "DDA",
    #     "entrapment": "ECOLI",
    #     "target": "HUMAN",
    #     "output_dir": "/data1/benchmark/DDA/CPTAC_COAD",
    #     "precursor_mz_range": (300, 1800),
    #     "MBR": False,
    #     "fasta": "/data1/FASTA/2022-02-18-reviewed-UP000005640-UP000000625.fas",
    #     "experiments": [
    #         {
    #             "name": "delpi",
    #             "tool": "delpi",
    #             "output_dir": "delpi-entrap",
    #         },
    #         {
    #             "name": "msgf",
    #             "tool": "msgf",
    #             "output_dir": "msgf.bak",
    #         },
    #     ],
    # },
    # "2023-LFQ-single-run": {
    #     "acq_method": "DIA",
    #     "entrapment": "ARATH",  # Arabidopsis
    #     "target": ["MOUSE", "YEAST"],
    #     "output_dir": "/data1/benchmark/DIA/2023-LFQ-single-run",
    #     "precursor_mz_range": (300, 1300),
    #     "experiments": _default_experiments("DIA"),
    #     # "fasta": "Fasta-Merged_MusScereArabIRT-Review_10090-Total_559292-Review_3702-iRT_Fusion-20220302.fasta",
    # },
}

dda_datasets = {
    k: v for k, v in experiment_settings.items() if v["acq_method"] == "DDA"
}
dia_datasets = {
    k: v for k, v in experiment_settings.items() if v["acq_method"] == "DIA"
}

from pathlib import Path
import sys

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from plot_spatial import detect_program_score_columns, parse_args, select_top_spatial_genes


def test_dataset_config_has_required_fields():
    config_path = Path(__file__).resolve().parents[1] / "config" / "datasets.yaml"
    data = yaml.safe_load(config_path.read_text())

    assert "datasets" in data
    assert data["datasets"]

    required = {
        "disease_area",
        "platform",
        "species",
        "tissue",
        "source",
        "visium_dir",
        "biological_question",
    }
    for dataset in data["datasets"].values():
        assert required.issubset(dataset)


def test_download_manifest_has_required_files():
    manifest_path = Path(__file__).resolve().parents[1] / "config" / "downloads.yaml"
    data = yaml.safe_load(manifest_path.read_text())

    dataset = data["datasets"]["visium_human_breast_cancer"]
    files = dataset["files"]

    assert files["filtered_feature_bc_matrix"]["required"] is True
    assert files["spatial"]["required"] is True
    assert files["spatial"]["extract"] is True


def test_plot_parser_imports():
    assert callable(parse_args)


def test_select_top_spatial_genes_skips_missing_genes():
    import pandas as pd

    spatial_genes = pd.DataFrame(
        {
            "gene": ["MISSING1", "GENE2", "MISSING2", "GENE1"],
            "I": [0.9, 0.8, 0.7, 0.6],
        }
    )

    selected = select_top_spatial_genes(spatial_genes, {"GENE1", "GENE2"}, top_n=2)

    assert selected == ["GENE2", "GENE1"]


def test_detect_program_score_columns():
    import pandas as pd

    obs = pd.DataFrame(
        {
            "cluster": ["0", "1"],
            "t_cell_score": [0.1, 0.2],
            "fibroblast_stroma_score": [1.2, 1.3],
            "score_not_at_suffix": [2, 3],
        }
    )

    assert detect_program_score_columns(obs) == [
        "t_cell_score",
        "fibroblast_stroma_score",
    ]

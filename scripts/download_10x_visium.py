#!/usr/bin/env python
import argparse
import shutil
import tarfile
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import yaml


CHUNK_SIZE = 1024 * 1024


def parse_args():
    parser = argparse.ArgumentParser(
        description="Download a public 10x Genomics Visium cancer dataset."
    )
    parser.add_argument(
        "--dataset",
        default="visium_human_breast_cancer",
        help="Dataset key from config/downloads.yaml.",
    )
    parser.add_argument(
        "--manifest",
        default="config/downloads.yaml",
        help="Path to download manifest.",
    )
    parser.add_argument(
        "--output-dir",
        default="data/10x",
        help="Directory where the dataset folder will be created.",
    )
    parser.add_argument(
        "--include-optional",
        action="store_true",
        help="Download optional files such as analysis archives.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing downloaded files.",
    )
    return parser.parse_args()


def load_dataset(manifest_path, dataset_key):
    manifest = yaml.safe_load(Path(manifest_path).read_text())
    datasets = manifest.get("datasets", {})
    if dataset_key not in datasets:
        available = ", ".join(sorted(datasets))
        raise SystemExit(f"Unknown dataset '{dataset_key}'. Available datasets: {available}")
    return datasets[dataset_key]


def download_file(url, destination, force=False):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size > 0 and not force:
        print(f"Skipping existing file: {destination}")
        return

    tmp_destination = destination.with_suffix(destination.suffix + ".tmp")
    request = Request(url, headers={"User-Agent": "Mozilla/5.0"})

    try:
        with urlopen(request, timeout=60) as response, tmp_destination.open("wb") as handle:
            total = response.headers.get("Content-Length")
            total_bytes = int(total) if total else None
            downloaded = 0
            while True:
                chunk = response.read(CHUNK_SIZE)
                if not chunk:
                    break
                handle.write(chunk)
                downloaded += len(chunk)
                if total_bytes:
                    pct = downloaded / total_bytes * 100
                    print(f"\rDownloading {destination.name}: {pct:5.1f}%", end="")
            print()
    except (HTTPError, URLError) as exc:
        if tmp_destination.exists():
            tmp_destination.unlink()
        raise SystemExit(f"Failed to download {url}: {exc}") from exc

    tmp_destination.replace(destination)


def safe_extract_tar(archive_path, destination):
    destination.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive_path, "r:gz") as archive:
        for member in archive.getmembers():
            target = destination / member.name
            if not target.resolve().is_relative_to(destination.resolve()):
                raise SystemExit(f"Refusing unsafe tar member: {member.name}")
        archive.extractall(destination)


def normalize_spatial_dir(outs_dir):
    spatial_dir = outs_dir / "spatial"
    if spatial_dir.exists():
        return

    nested_spatial_dirs = [path for path in outs_dir.rglob("spatial") if path.is_dir()]
    if nested_spatial_dirs:
        shutil.move(str(nested_spatial_dirs[0]), spatial_dir)
        return

    spatial_files = [
        "tissue_positions.csv",
        "tissue_positions_list.csv",
        "scalefactors_json.json",
        "tissue_hires_image.png",
        "tissue_lowres_image.png",
        "aligned_fiducials.jpg",
        "detected_tissue_image.jpg",
    ]
    found = [path for path in outs_dir.iterdir() if path.name in spatial_files]
    if found:
        spatial_dir.mkdir(exist_ok=True)
        for path in found:
            shutil.move(str(path), spatial_dir / path.name)


def main():
    args = parse_args()
    dataset = load_dataset(args.manifest, args.dataset)
    sample_id = dataset["sample_id"]
    dataset_dir = Path(args.output_dir) / sample_id
    outs_dir = dataset_dir / "outs"
    raw_dir = dataset_dir / "raw_downloads"
    outs_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    print(f"Dataset: {dataset['title']}")
    print(f"Sample: {sample_id}")
    print(f"Output: {dataset_dir}")

    for file_key, file_info in dataset["files"].items():
        if not file_info.get("required", False) and not args.include_optional:
            continue

        output_name = file_info["output_name"]
        target_dir = outs_dir if file_key == "filtered_feature_bc_matrix" else raw_dir
        destination = target_dir / output_name
        download_file(file_info["url"], destination, force=args.force)

        if file_info.get("extract", False):
            extract_destination = outs_dir if file_key == "spatial" else dataset_dir
            print(f"Extracting {destination.name} to {extract_destination}")
            safe_extract_tar(destination, extract_destination)

    normalize_spatial_dir(outs_dir)

    expected = [
        outs_dir / "filtered_feature_bc_matrix.h5",
        outs_dir / "spatial" / "scalefactors_json.json",
    ]
    missing = [str(path) for path in expected if not path.exists()]
    if missing:
        raise SystemExit("Download completed, but expected files are missing:\n" + "\n".join(missing))

    print("\nReady for pipeline use:")
    print(f"nextflow run main.nf --sample_id {sample_id} --visium_dir {outs_dir}")


if __name__ == "__main__":
    main()

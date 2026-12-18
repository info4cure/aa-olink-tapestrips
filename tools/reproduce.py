"""Reproduce the two aggregate-input figures and check the frozen ternary tables."""
from argparse import ArgumentParser
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
parser = ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
output = parser.parse_args().output.resolve()
output.mkdir(parents=True, exist_ok=True)
if any(output.iterdir()):
    parser.error(f"Output directory must be empty: {output}")

for entry in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
    expected, name = entry.split("  ", 1)
    actual = hashlib.sha256((root / name).read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError(f"Checksum mismatch: {name}")

with tempfile.TemporaryDirectory(prefix="aa-olink-") as directory:
    work = Path(directory)
    tables = work / "results" / "tables"
    figures = work / "results" / "figures"
    shutil.copytree(root / "inputs", tables)
    figures.mkdir()
    for script, args in [
        ("render_detectability.py", [work]),
        ("triangle_model_fdr.py", [work]),
        ("render_ternary.py", [tables / "S17_triangle_FDR_by_model.tsv", figures,
                              tables / "S18_triangle_density_by_assay.tsv"]),
    ]:
        subprocess.run([sys.executable, root / "tools" / script, *args], check=True)

    ternary_files = ["S17_triangle_FDR_by_model.tsv", "S18_triangle_density_by_assay.tsv"]
    for name in ternary_files:
        actual = pd.read_csv(tables / name, sep="\t")
        expected = pd.read_csv(root / "reference" / name, sep="\t")
        pd.testing.assert_frame_equal(actual, expected, check_dtype=False, atol=1e-10, rtol=1e-9)

    with (tables / "S2_MaxLOD.tsv").open(encoding="utf-8", newline="") as file:
        detectability = Counter(
            tuple(r[f"{g}_consistently_detected"] == "True" for g in ("AA", "HC"))
            for r in csv.DictReader(file, delimiter="\t")
        )
    expected_detectability = {(True, True): 12, (True, False): 6,
                              (False, True): 3, (False, False): 71}
    if detectability != expected_detectability:
        raise ValueError(f"Unexpected detectability counts: {detectability}")
    density = pd.read_csv(tables / ternary_files[1], sep="\t")
    bands = density["lowest_FDR_band"].value_counts().to_dict()
    if bands != {"below_005": 15, "between_005_and_010": 13, "above_or_equal_010": 64}:
        raise ValueError(f"Unexpected FDR bands: {bands}")
    cross = pd.read_csv(tables / "S3_tape_RNA_protein.tsv", sep="\t")
    effects = cross[["AA_vs_HC_SALT_reference_effect", "Limma_age_sex_delta_npx"]].dropna()
    agreement = int((np.sign(effects.iloc[:, 0]) == np.sign(effects.iloc[:, 1])).sum())
    if (agreement, len(effects)) != (40, 70):
        raise ValueError(f"Unexpected RNA–protein agreement: {agreement}/{len(effects)}")
    for name in ternary_files:
        shutil.copyfile(tables / name, output / name)
    for figure in figures.iterdir():
        shutil.copyfile(figure, output / figure.name)
    report = {
        "release": "0.1.0",
        "assays": len(density),
        "model_contrast_scenarios": 28,
        "baseline_detectability": dict(zip(
            ("both", "aa_only", "hc_only", "neither"),
            (detectability[key] for key in expected_detectability),
        )),
        "minimum_within_model_fdr_bands": bands,
        "rna_protein_directional_agreement": {"agree": agreement, "evaluable": len(effects)},
        "validated_ternary_tables": ternary_files,
    }
    (output / "reproducibility_report.json").write_text(json.dumps(report, indent=2) + "\n",
                                                        encoding="utf-8")
print("Validated 92 assays, 28 model–contrast scenarios and both reference tables.")

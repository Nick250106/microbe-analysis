#!/usr/bin/env python3
"""Build dashboard JSON from the archived normalized OTU and metadata tables."""

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
NORMALIZED = ROOT / "data" / "processed" / "data_normalized.csv"
METADATA = ROOT / "data" / "raw" / "metadata.txt"
ALPHA = ROOT / "results" / "tables" / "alphadiversity.csv"
PHYLA = ROOT / "results" / "tables" / "piechart_abundances.csv"
PAIRWISE = ROOT / "results" / "tables" / "pairwise_alpha.csv"
OUTPUT = ROOT / "docs" / "data" / "microbiome_data.json"
PHYLA_OUTPUT = ROOT / "docs" / "data" / "phylum_composition.json"
PAIRWISE_OUTPUT = ROOT / "docs" / "data" / "alpha_comparison.json"


def number_or_text(value: str):
    value = value.strip()
    if not value:
        return ""
    try:
        number = float(value)
    except ValueError:
        return value
    return int(number) if number.is_integer() else number


def read_dicts(path: Path, delimiter: str = ","):
    with path.open(newline="", encoding="utf-8-sig") as file:
        return list(csv.DictReader(file, delimiter=delimiter))


def main() -> None:
    metadata_rows = read_dicts(METADATA, delimiter="\t")
    metadata = {row["#NAME"]: row for row in metadata_rows}
    alpha_rows = read_dicts(ALPHA)
    chao1 = {
        row["sample_id"]: number_or_text(row["value"])
        for row in alpha_rows
        if row.get("variable") == "Chao1"
    }

    with NORMALIZED.open(newline="", encoding="utf-8-sig") as file:
        reader = csv.DictReader(file)
        sample_ids = [name for name in reader.fieldnames or [] if name]
        taxa_rows = list(reader)

    if not sample_ids or not taxa_rows:
        raise SystemExit("Normalized OTU table is empty or missing sample columns.")
    if set(sample_ids) != set(metadata):
        raise SystemExit("Normalized OTU sample IDs do not match metadata sample IDs.")

    records = []
    for sample_id in sample_ids:
        metadata_row = metadata[sample_id]
        raw_values = []
        for row in taxa_rows:
            try:
                value = float(row[sample_id])
            except (TypeError, ValueError):
                raise SystemExit(f"Invalid normalized abundance for {sample_id}.")
            if value < 0:
                raise SystemExit(f"Negative normalized abundance for {sample_id}.")
            raw_values.append((row.get("") or "unknown_taxon", value))
        total = sum(value for _, value in raw_values)
        if total <= 0:
            raise SystemExit(f"Sample {sample_id} has no normalized abundance.")

        record = {"SampleID": sample_id}
        record.update({
            key: number_or_text(value)
            for key, value in metadata_row.items()
            if key != "#NAME"
        })
        if sample_id in chao1:
            record["Chao1"] = chao1[sample_id]
        record.update({
            f"otu__{taxon}": abundance / total
            for taxon, abundance in raw_values
        })
        records.append(record)

    phyla = [
        {
            "Taxa": row["Taxa"],
            "Abundance": number_or_text(row["Abundance"]),
            "Percentage": number_or_text(row["Percentage"]),
        }
        for row in read_dicts(PHYLA)
    ]
    comparisons = [
        {
            "Comparison": row[""],
            "Statistic": number_or_text(row["statistic"]),
            "PValue": number_or_text(row["p.value"]),
            "AdjustedPValue": number_or_text(row["p.adj"]),
        }
        for row in read_dicts(PAIRWISE)
    ]

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(records, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    PHYLA_OUTPUT.write_text(json.dumps(phyla, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    PAIRWISE_OUTPUT.write_text(json.dumps(comparisons, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(records)} samples with {len(taxa_rows)} OTU features to {OUTPUT}")
    print(f"Wrote {len(phyla)} phylum summaries to {PHYLA_OUTPUT}")
    print(f"Wrote {len(comparisons)} alpha-diversity comparisons to {PAIRWISE_OUTPUT}")


if __name__ == "__main__":
    main()

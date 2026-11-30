"""Preserve the assembler budget and cite the Papoulia strengths actually fitted."""
import csv
import json
from pathlib import Path

from pipeline.uncertainty_contract import validate

ROOT = Path(__file__).resolve().parent
DOI = "10.1051/0004-6361/201833764"


def main():
    out = ROOT / "publication"
    out.mkdir(exist_ok=True)
    for artifact in sorted((ROOT / "stage").glob("*_products.csv")):
        with artifact.open() as stream:
            row, = csv.DictReader(stream)
        budget = json.loads(row["uncertainty"])
        term, = [c for c in budget["components"] if c["name"] == "transition_data"]
        assert term["state"] == "N/A" and term["evidence"]["asplund_budget"]
        term["source"] = "Papoulia et al. 2019 theoretical strengths carry no adopted per-line error."
        term["evidence"]["line_sources"] = [DOI]
        validate(budget, scope=budget["scope"])
        row["uncertainty"] = json.dumps(budget)
        with (out / artifact.name).open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
            writer.writeheader()
            writer.writerow(row)


if __name__ == "__main__":
    main()

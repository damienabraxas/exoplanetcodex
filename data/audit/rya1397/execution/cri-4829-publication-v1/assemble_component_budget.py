"""Price the shared Sobeck strength response for the resolved Cr I feature."""
import csv
import json
from pathlib import Path

from pipeline.uncertainty_contract import assemble, transition_data, validate

ROOT = Path(__file__).resolve().parent


def fitted(directory):
    source, = directory.glob("*_1D-LTE_lines.csv")
    with source.open() as stream:
        row, = [r for r in csv.DictReader(stream) if r["in_aggregate"] == "True"]
    assert abs(float(row["wavelength_air_A"]) - 4829.372) < .001
    return float(row["abundance"])


def main():
    source, = (ROOT / "stage").glob("*_products.csv")
    with source.open() as stream:
        row, = csv.DictReader(stream)
    nominal = fitted(ROOT / "stage")
    assert nominal == float(row["A"])
    legs = {leg: fitted(ROOT / leg) for leg in ("both_minus", "both_plus")}
    bound = max(abs(nominal - value) for value in legs.values())
    standard = json.loads(row["uncertainty"])
    ids = json.loads(row["uncertainty_indicator_ids"])
    assert len(ids) == 1
    strength = transition_data(
        ids, [bound], [1.0], covariance=[[bound**2]],
        sources=["Sobeck et al. 2007, laboratory Cr I transition strengths"],
        covariance_source="Maximum abundance excursion when perturbing both shared-upper-level transitions in the same direction within their quoted errors.",
    )
    strength["evidence"]["fitted_abundance_dex"] = {"nominal": nominal, **legs}
    terms = [term for term in standard["components"] if term["name"] != "transition_data"]
    terms.append(strength)
    sigmas = [term["sigma_dex"] for term in terms if term["state"] in {"MEASURED", "DEFINED"}]
    covariance = [[sigma**2 if i == j else 0.0 for j in range(len(sigmas))]
                  for i, sigma in enumerate(sigmas)]
    budget = assemble(standard["scope"], terms, covariance=covariance,
                      covariance_source=standard["covariance_source"], assumptions=standard["assumptions"])
    validate(budget, scope=standard["scope"])
    row["uncertainty"] = json.dumps(budget)
    row["sigma_reported"] = budget["sigma_reported"]
    output = ROOT / "publication"
    output.mkdir(exist_ok=True)
    with (output / source.name).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    print(nominal, bound, budget["sigma_reported"])


if __name__ == "__main__":
    main()

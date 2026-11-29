"""Attach measured component-strength and carbon responses to the standard budget."""
import csv
import json
from pathlib import Path

from pipeline.uncertainty_contract import assemble, component, transition_data, validate

ROOT = Path(__file__).resolve().parent
STAGE = ROOT / "stage"


def fit(directory, treatment):
    source, = directory.glob(f"*_{treatment}_lines.csv")
    with source.open() as stream:
        rows = [row for row in csv.DictReader(stream) if row["in_aggregate"] == "True"]
    row, = rows
    assert abs(float(row["wavelength_air_A"]) - 6158.187) < .001
    return float(row["abundance"])


def main():
    out = ROOT / "publication"
    out.mkdir(exist_ok=True)
    for source in sorted(STAGE.glob("*_products.csv")):
        with source.open() as stream:
            row, = csv.DictReader(stream)
        treatment = row["treatment"]
        nominal = fit(STAGE, treatment)
        assert abs(float(row["A"]) - nominal) < .00051
        legs = {name: fit(ROOT / name, treatment)
                for name in ("gf_minus", "gf_plus", "c_minus", "c_plus")}
        strength_bound = max(abs(legs[key] - nominal) for key in ("gf_minus", "gf_plus"))
        carbon_sigma = abs(legs["c_plus"] - legs["c_minus"]) / .20 * .04
        standard = json.loads(row["uncertainty"])
        ids = json.loads(row["uncertainty_indicator_ids"])
        assert len(ids) == 1
        strengths = transition_data(
            ids, [strength_bound], [1.0], covariance=[[strength_bound**2]],
            sources=["NIST ASD B+ Wiese–Fuhr–Deters, three component strengths"],
            covariance_source="Maximum measured excursion with all three NIST B+ strengths scaled together by ±7%.",
        )
        strengths["evidence"]["fitted_abundance_dex"] = {"nominal": nominal, **legs}
        blend = component("blends", carbon_sigma, state="MEASURED",
                          source="Paired full-synthesis carbon perturbation at ±0.10 dex scaled to solar sigma(C)=0.04 dex.",
                          evidence={"pool_sha256": standard["scope"]["pool_sha256"],
                                    "A_C_minus": legs["c_minus"], "A_C_plus": legs["c_plus"]})
        terms = [term for term in standard["components"] if term["name"] not in {"transition_data", "blends"}]
        terms.extend((strengths, blend))
        sigmas = [term["sigma_dex"] for term in terms if term["state"] in {"MEASURED", "DEFINED"}]
        covariance = [[sigma**2 if i == j else 0.0 for j in range(len(sigmas))]
                      for i, sigma in enumerate(sigmas)]
        budget = assemble(standard["scope"], terms, covariance=covariance,
                          covariance_source=standard["covariance_source"],
                          assumptions=standard["assumptions"])
        validate(budget, scope=standard["scope"])
        row["uncertainty"] = json.dumps(budget)
        row["sigma_reported"] = budget["sigma_reported"]
        with (out / source.name).open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
            writer.writeheader()
            writer.writerow(row)
        print(treatment, nominal, strength_bound, carbon_sigma, budget["sigma_reported"])


if __name__ == "__main__":
    main()

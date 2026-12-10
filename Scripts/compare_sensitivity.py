import torch
import pandas as pd
from pathlib import Path
from statistics import NormalDist

folder = Path("../data/sensitivity")

models = {
    "Baseline": "baseline_fit.pt",
    "Prior -3": "prior_minus3.pt",
    "Prior -2": "prior_minus2.pt",
    "Without QB": "without_QB_fit.pt"
}

groups = ["D/G", "D/E", "N/G", "N/E"]

rows = []

for name, filename in models.items():

    result = torch.load(
        folder / filename,
        map_location="cpu",
        weights_only=False
    )

    params = result["params"]

    loc = params["AutoNormal.locs.pl_rate"]
    scale = params["AutoNormal.scales.pl_rate"]

    # Approximation under fitted mean-field guide
    i = groups.index("N/E")
    j = groups.index("D/E")

    difference = loc[i] - loc[j]

    sd = torch.sqrt(
        scale[i]**2 + scale[j]**2
    )

    normal = NormalDist(
        mu=difference.item(),
        sigma=sd.item()
    )

    lower = normal.inv_cdf(0.025)
    upper = normal.inv_cdf(0.975)

    rows.append({
        "Model": name,
        "Growth difference": difference.item(),
        "Weekly OR": torch.exp(difference).item(),
        "OR lower": torch.exp(torch.tensor(lower)).item(),
        "OR upper": torch.exp(torch.tensor(upper)).item(),
        "P(positive growth)": 1 - normal.cdf(0)
    })

results = pd.DataFrame(rows)

print(results.to_string(index=False))

results.to_csv(
    folder / "sensitivity_comparison.csv",
    index=False
)

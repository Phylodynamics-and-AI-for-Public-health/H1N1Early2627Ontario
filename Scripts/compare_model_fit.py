import torch
import pandas as pd
import numpy as np
from pathlib import Path

folder = Path("../data/sensitivity")

models = {
    "Baseline": (
        "baseline_fit.pt",
        "baseline_weekly_counts.csv"
    ),
    "Prior -3": (
        "prior_minus3.pt",
        "baseline_weekly_counts.csv"
    ),
    "Prior -2": (
        "prior_minus2.pt",
        "baseline_weekly_counts.csv"
    ),
    "Without QB": (
        "without_QB_fit.pt",
        "weekly_without_QB.csv"
    )
}

groups = ["D/G", "D/E", "N/G", "N/E"]

rows = []

for name, (fit_file, data_file) in models.items():

    result = torch.load(
        folder / fit_file,
        map_location="cpu",
        weights_only=False
    )

    df = pd.read_csv(folder / data_file)

    df = df[df["season"] == "2026/27"].copy()
    df = df.sort_values("week")

    counts = df[groups].to_numpy(dtype=float)

    totals = counts.sum(axis=1)

    observed = counts / totals[:, None]

    predicted = (
        result["median"]["probs"]
        .squeeze(1)
        .numpy()
    )

    if predicted.shape != observed.shape:
        raise ValueError(
            f"Shape mismatch for {name}: "
            f"{predicted.shape} vs {observed.shape}"
        )

    error = np.abs(observed - predicted)

    weighted_mae = (
        (error * totals[:, None]).sum()
        / totals.sum()
    )

    rows.append({
        "Model": name,
        "Sequences": int(totals.sum()),
        "Weighted MAE": weighted_mae
    })

results = pd.DataFrame(rows)

print(results.to_string(index=False))

results.to_csv(
    folder / "model_fit_comparison.csv",
    index=False
)

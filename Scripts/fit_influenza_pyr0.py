import pandas as pd
import numpy as np
import torch
import pyrocov.growth as growth

# Load weekly Ontario influenza counts
df = pd.read_csv("../data/ontario_weekly_counts.csv")

# Restrict to early 2026/27
df = df[df["season"] == "2026/27"].copy()
df["week"] = pd.to_datetime(df["week"])
df = df.sort_values("week")

groups = ["D/G", "D/E", "N/G", "N/E"]

# Observed counts: [time, place, lineage]
counts = torch.tensor(
    df[groups].to_numpy(dtype=np.float32)
).unsqueeze(1)

# Actual calendar time in weeks
time = torch.tensor(
    (df["week"] - df["week"].min()).dt.days.to_numpy() / 7,
    dtype=torch.float32
)

# One-hot constellation features
features = torch.eye(4, dtype=torch.float32)

# One place (Ontario), four lineages
place_lineage_index = torch.arange(4, dtype=torch.long)

dataset = {
    "features": features,
    "time": time,
    "weekly_counts": counts,
    "place_lineage_index": place_lineage_index,
    "sparse_counts": {},
}

print("Counts:", counts.shape)
print("Features:", features.shape)
print("Time:", time.shape)

result = growth.fit_svi(
    dataset,
    model_type="dense",
    guide_type="normal",
    num_steps=2000,
    num_samples=500,
    learning_rate=0.02,
    log_every=100,
)

torch.save(result, "../data/ontario_pyr0_fit.pt")

print("Model completed")
print("Saved: ../data/ontario_pyr0_fit.pt")

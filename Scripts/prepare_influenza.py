import pandas as pd

df = pd.read_csv("../data/ontario_ha_cons.csv")

df["date"] = pd.to_datetime(df["date"])
df["week"] = df["date"].dt.to_period("W-SUN").dt.start_time

df["group"] = df["HA139"] + "/" + df["HA155"]

groups = ["D/G", "D/E", "N/G", "N/E"]

weekly = (
    df.groupby(["season", "week", "group"])
    .size()
    .unstack(fill_value=0)
    .reindex(columns=groups, fill_value=0)
    .reset_index()
)

weekly.to_csv("../data/ontario_weekly_counts.csv", index=False)

print("Weekly count matrix:")
print(weekly.to_string(index=False))

print("\nSaved: ../data/ontario_weekly_counts.csv")

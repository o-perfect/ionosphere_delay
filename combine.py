from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

pd.set_option("display.max_columns", None)

files = sorted(Path("results").glob("tec_*_*.csv"))
print(len(files), "files")

tables=[]
for f in files:
    data = pd.read_csv(f, parse_dates=["time"])
    tables.append(data)

df = pd.concat(tables, ignore_index=True)

print(df.shape)
print(df.groupby("station")["time"].agg(["min", "max", "count"]))

high = df[df["elev"]>30]

groups = high.groupby(["station", pd.Grouper(key="time", freq="15min")])
binned = groups.agg(
    vtec=("vtec", "median"),
    n_sats = ("vtec", "count"),
    gim_vtec = ("gim_vtec", "median"),
    roti = ("roti", "median")
).reset_index()

print(binned.shape)
print(binned.describe())
print(binned.loc[binned["roti"].idxmax()])

binned["tod"] = binned["time"].dt.strftime("%H:%M")

quiet_days = binned[binned["time"]<"2017-09-05"]

groups = quiet_days.groupby(["station", "tod"])
quiet = (
    groups["vtec"].mean()
)

quiet = quiet.rename("vtec_quiet").reset_index()

binned = binned.merge(quiet, on=["station", "tod"])

print(quiet.shape)
print(binned.shape)
print(binned[binned["station"] == "HKQT"].head(3))

binned["dtec"] = binned["vtec"] - binned["vtec_quiet"]
binned["dtec_pct"] = 100 * binned["dtec"] / binned["vtec_quiet"]

daily = binned.groupby(["station", binned["time"].dt.date])["dtec_pct"].agg(["mean", "min", "max"])
print(daily.round(1))
daily = binned.groupby(["station", binned["time"].dt.date])["dtec"].agg(["mean", "min", "max"])
print(daily.round(1))

print(binned.loc[binned["dtec_pct"].idxmax()])

out = binned[["time", "station", "vtec", "vtec_quiet", "dtec", "dtec_pct", "roti", "gim_vtec", "n_sats"]]
out.to_csv("results/combined.csv", index=False, float_format="%.3f")

fig, axes = plt.subplots(3, 1, figsize=(12, 8), sharex=True)
for station, g in out.groupby("station"):
    axes[0].plot(g["time"], g["vtec"], label=station)
    axes[1].plot(g["time"], g["dtec"], label=station)
    axes[2].plot(g["time"], g["roti"], label=station)

q = out[out["station"] == "HKQT"]
axes[0].plot(q["time"], q["vtec_quiet"], "--", color="grey", label="quiet (HKQT)")

for ax in axes:
    ax.axvline(pd.Timestamp("2017-09-06 12:00"), color="orange", lw=1) # X9.3 flare
    ax.axvspan(pd.Timestamp("2017-09-07"), pd.Timestamp("2017-09-09"),
               color="red", alpha=0.08)

axes[0].set_ylabel("VTEC [TECU]")
axes[1].set_ylabel("ΔTEC [TECU]")
axes[2].set_ylabel("ROTI [TECU/min]")
axes[1].axhline(0, color="k", lw=0.5) # zero line: above = more TEC than quiet
axes[2].xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))
axes[2].set_xlabel("Time (UTC)")
for ax in axes:
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left")

fig.tight_layout()
fig.savefig("results/combined.png", dpi=120)

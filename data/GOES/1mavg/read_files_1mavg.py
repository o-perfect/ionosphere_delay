import xarray as xr
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import glob, os

folder = r"C:\Users\mathi\Documents\NAVIGATION\Project\ionosphere_delay\data\GOES\1mavg"
files = sorted(glob.glob(os.path.join(folder,"*.nc")))
print(len(files),"files")

def read_day(path):
    ds = xr.open_dataset(path, decode_times=False)
    t0 = pd.Timestamp("2000-01-01 12:00:00")
    df = pd.DataFrame({
    "time_utc":  t0 + pd.to_timedelta(ds["time"].values,unit="s"),
    "xrsb_flux": ds["xrsb_flux"].values,
    "xrsb_flag": ds["xrsb_flag"].values,
    })
    ds.close()
    df.loc[df["xrsb_flag"] != 0, "xrsb_flux"] = np.nan
    return df



full = pd.concat([read_day(f) for f in files], ignore_index=True)

hk_hour = (full["time_utc"].dt.hour + full["time_utc"].dt.minute/60 + 8)%24
full["is_day"] = (hk_hour >= 6) & (hk_hour < 18.5)


fig, ax = plt.subplots(figsize=(14,5))
ax.semilogy(full["time_utc"],full["xrsb_flux"].where(~full["is_day"]), color="navy",label="Night in HK")
ax.semilogy(full["time_utc"],full["xrsb_flux"].where(full["is_day"]),color="orange",label = "Day in HK")
for level, name in [(1e-6,"C"), (1e-5,"M"), (1e-4,"X")]:
    ax.axhline(level, color="gray", ls="--")
    ax.text(full["time_utc"].iloc[0], level,name)
ax.set_ylabel("XRS-B flux (W/m²)")
ax.legend()
plt.show()

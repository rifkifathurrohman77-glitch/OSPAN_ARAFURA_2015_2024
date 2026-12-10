from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
src = ROOT / "data/raw/era5_wind_2015_2024.nc"
out = ROOT / "data/processed"
out.mkdir(parents=True, exist_ok=True)

if not src.exists():
    raise SystemExit(f"File belum ditemukan: {src}")

ds = xr.open_dataset(src)
# CDS NetCDF variable aliases
def find_var(candidates):
    for name in candidates:
        if name in ds.variables:
            return ds[name]
    raise KeyError(f"Variabel tidak ditemukan. Kandidat: {candidates}; tersedia: {list(ds.variables)}")

u = find_var(["u10", "10u", "u"])
v = find_var(["v10", "10v", "v"])
lat_name = next((n for n in ["latitude", "lat"] if n in ds.coords), None)
lon_name = next((n for n in ["longitude", "lon"] if n in ds.coords), None)
time_name = next((n for n in ["valid_time", "time"] if n in ds.coords), None)
if not all([lat_name, lon_name, time_name]):
    raise KeyError("Koordinat latitude/longitude/time tidak ditemukan.")

# Clip to assigned domain
lat = ds[lat_name]
lon = ds[lon_name]
mask = (lat >= -10) & (lat <= -5)
u = u.where(mask, drop=True)
v = v.where(mask, drop=True)
u = u.sel({lon_name: slice(133, 141)})
v = v.sel({lon_name: slice(133, 141)})

# Stress calculated at native time step before monthly aggregation
rho_air, rho_water, cd, omega = 1.225, 1025.0, 1.3e-3, 7.292115e-5
speed = np.hypot(u, v)
taux = rho_air * cd * speed * u
tauy = rho_air * cd * speed * v
f = 2 * omega * np.sin(np.deg2rad(u[lat_name]))
# broadcast f over time and longitude
Mx = tauy / (rho_water * f)
My = -taux / (rho_water * f)

# Coordinates are degrees; convert derivatives to metres.
# x spacing depends on latitude; use xarray differentiate then scale.
lat_rad = np.deg2rad(u[lat_name])
dx_per_deg = 111320.0 * np.cos(lat_rad)
dy_per_deg = 110574.0
d_tauf_y_dx = (tauy / f).differentiate(lon_name) / dx_per_deg
d_tauf_x_dy = (taux / f).differentiate(lat_name) / dy_per_deg
wE = (d_tauf_y_dx - d_tauf_x_dy) / rho_water

monthly = xr.Dataset({
    "u10_mean": u.resample({time_name:"MS"}).mean(),
    "v10_mean": v.resample({time_name:"MS"}).mean(),
    "tau_x_mean": taux.resample({time_name:"MS"}).mean(),
    "tau_y_mean": tauy.resample({time_name:"MS"}).mean(),
    "ekman_Mx_mean": Mx.resample({time_name:"MS"}).mean(),
    "ekman_My_mean": My.resample({time_name:"MS"}).mean(),
    "ekman_pumping_mean": wE.resample({time_name:"MS"}).mean(),
})
monthly.to_netcdf(out / "ekman_monthly.nc")
monthly.mean(dim=[lat_name, lon_name], skipna=True).to_dataframe().reset_index().to_csv(out / "ekman_monthly.csv", index=False)
print("Saved:", out / "ekman_monthly.nc")
print("Saved:", out / "ekman_monthly.csv")
print("Check Ekman pumping sign convention and coordinate derivatives before interpretation.")

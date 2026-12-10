"""7.2 Stratifikasi: Potential Energy Anomaly (phi) bulanan dari GLORYS12 (TEOS-10).

phi = (1/H) * integral_{-H}^{0} (rho_bar - rho(z)) g z dz   [J m-3], z negatif ke bawah
rho dari gsw: SA = SA_from_SP(SP, p, lon, lat), CT = CT_from_pt(SA, theta), rho = rho(SA, CT, p)
H = batas bawah lapisan terdalam yang berisi data di GLORYS (maks ~222 m: unduhan hanya 0-222 m).
Di sel lebih dalam dari 222 m, phi mewakili 222 m teratas saja (lihat keterbatasan).
Integrasi: lapisan dengan batas di titik tengah antar-level; lapisan pertama mulai dari permukaan.
Juga dihitung beda suhu permukaan-dasar dT_sb (degC) dan N2 maksimum (s-2) sebagai indikator tambahan.
Keluaran: data/processed/pea_timeseries.csv, rasters/pea_<musim>.tif, pea_monthly.nc
"""
import gsw
import numpy as np
import pandas as pd
import xarray as xr

import common as C

G = 9.81
ds = C.std_coords(xr.open_dataset(C.RAW / "ocean physich Monthly 2015-2025.nc")).sel(time=slice(C.T0, C.T1))
z = ds.depth.values                                    # m, positif ke bawah
bnd = np.r_[0.0, 0.5 * (z[1:] + z[:-1]), z[-1] + 0.5 * (z[-1] - z[-2])]
dz_full = np.diff(bnd)

T = ds.thetao.load().values                            # (t, k, j, i)
S = ds.so.load().values
lon, lat = ds.lon.values, ds.lat.values
LO, LA = np.meshgrid(lon, lat)
p = gsw.p_from_z(-z[:, None, None], LA[None])          # (k, j, i) dbar
SA = gsw.SA_from_SP(S, p[None], LO[None, None], LA[None, None])
CT = gsw.CT_from_pt(SA, T)
rho = gsw.rho(SA, CT, p[None])
valid = np.isfinite(rho)
dz = np.where(valid, dz_full[None, :, None, None], 0.0)
H = dz.sum(1)                                          # (t, j, i)
rho0 = np.where(valid, rho, 0.0)
with np.errstate(invalid="ignore", divide="ignore"):
    rbar = (rho0 * dz).sum(1) / H
    zz = -z[None, :, None, None]
    phi = G / H * (np.where(valid, (rbar[:, None] - rho0) * zz * dz, 0.0)).sum(1)
    phi[H < 5] = np.nan
    # indikator tambahan
    kbot = valid.sum(1) - 1
    Tb = np.take_along_axis(np.where(valid, CT, np.nan), np.clip(kbot, 0, None)[:, None], 1)[:, 0]
    dT = CT[:, 0] - Tb
    N2, _ = gsw.Nsquared(SA, CT, p[None] * np.ones_like(SA), lat=LA[None, None], axis=1)
    N2max = np.nanmax(np.where(np.isfinite(N2), N2, np.nan), axis=1)

coords = dict(time=ds.time.values, lat=lat, lon=lon)
phi = xr.DataArray(phi, coords=coords, dims=("time", "lat", "lon"), name="phi", attrs=dict(units="J m-3"))
dT = xr.DataArray(dT, coords=coords, dims=("time", "lat", "lon"), name="dT_surface_bottom", attrs=dict(units="degC"))
N2m = xr.DataArray(N2max, coords=coords, dims=("time", "lat", "lon"), name="N2_max", attrs=dict(units="s-2"))
Hda = xr.DataArray(H[0], coords=dict(lat=lat, lon=lon), dims=("lat", "lon"), name="H_glorys", attrs=dict(units="m"))
xr.Dataset(dict(phi=phi, dT_surface_bottom=dT, N2_max=N2m, H_glorys=Hda)).to_netcdf(C.PROC / "pea_monthly.nc")

mk = C.region_masks(lon, lat)
ts = [C.to_long(C.region_mean(phi, mk), "phi", "J m-3"),
      C.to_long(C.region_mean(dT, mk), "dT_surface_bottom", "degC"),
      C.to_long(C.region_mean(N2m, mk), "N2_max", "s-2")]
pd.concat(ts).to_csv(C.PROC / "pea_timeseries.csv", index=False)

seas = C.seasonal_clim(phi)
for s in C.SEASONS:
    C.write_tif(seas.sel(season=s), f"pea_{s}", dict(units="J m-3", periode="2015-2024", musim=C.SEASON_LABEL[s],
                                                    sumber="GLORYS12 bulanan, TEOS-10"))
for m in range(1, 13):
    C.write_tif(phi.groupby("time.month").mean("time").sel(month=m), f"pea_bulan{m:02d}", dict(units="J m-3", bulan=m))
print("fraksi sel laut dengan H GLORYS >= 220 m:", float((H[0] >= 220).sum() / np.isfinite(phi[0]).sum()))
d = pd.concat(ts)
d = d[d.variable == "phi"]
d["m"] = pd.to_datetime(d.date).dt.month
print(d.pivot_table(index="m", columns="region", values="value").round(1).to_string())

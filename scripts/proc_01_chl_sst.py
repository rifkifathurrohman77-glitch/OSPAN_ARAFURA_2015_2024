"""7.1 Klorofil-a dan SST: bulanan, klimatologi musiman, anomali, gradien SST, dan perbandingan front SST vs front pasut.

Masukan : data/raw/Klorofil 2015-2025.nc (CMEMS GlobColour L4 gap-free 4 km harian, var CHL, mg m-3)
          data/raw/SST 2015-2025.nc (OSTIA L4 0,05 deg harian, var analysed_sst, K -> degC)
Keluaran: data/processed/chl_timeseries.csv, sst_timeseries.csv (long, bulanan, per region)
          data/processed/rasters/chl_<musim>.tif, chl_log_<musim>.tif, sst_<musim>.tif, sst_grad_<musim>.tif,
          chl_ratio_timur_barat.tif, chl_timur_<tahun>.tif
          data/processed/front_sst_vs_tidal.csv
          data/processed/chl_monthly.nc, sst_monthly.nc (dipakai skrip uji klaim & H8)
Catatan : 2025 dipotong (periode 2015-2024). Rata-rata bulanan dari data harian.
"""
import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree

import common as C

out_ts = []

# ------------------------------------------------------------------ klorofil (per tahun agar hemat memori)
src = xr.open_dataset(C.RAW / "Klorofil 2015-2025.nc")
src = C.std_coords(src)
mons = []
for y in range(2015, 2025):
    d = src["CHL"].sel(time=str(y)).load()
    mons.append(d.resample(time="MS").mean())
chl = xr.concat(mons, "time")
chl.name = "chl"
chl.attrs = dict(units="mg m-3", long_name="Klorofil-a bulanan", source="CMEMS GlobColour L4 gap-free 4 km")
chl.to_netcdf(C.PROC / "chl_monthly.nc")
lon_c, lat_c = chl.lon.values, chl.lat.values
mk_c = C.region_masks(lon_c, lat_c)
# deret waktu: rata-rata aritmetik dan rata-rata log10 (geometrik)
ts = C.region_mean(chl, mk_c)
out_ts.append(C.to_long(ts, "chl", "mg m-3"))
ts_log = C.region_mean(np.log10(chl), mk_c)
out_ts.append(C.to_long(ts_log, "chl_log10", "log10(mg m-3)"))
clim_m = chl.groupby("time.month").mean("time")
anom = chl.groupby("time.month") - clim_m
out_ts.append(C.to_long(C.region_mean(anom, mk_c), "chl_anom", "mg m-3"))
pd.concat(out_ts).to_csv(C.PROC / "chl_timeseries.csv", index=False)

seas = C.seasonal_clim(chl)
for s in C.SEASONS:
    a = dict(units="mg m-3", periode="2015-2024", musim=C.SEASON_LABEL[s], sumber="CMEMS GlobColour L4 4 km")
    C.write_tif(seas.sel(season=s), f"chl_{s}", a)
    C.write_tif(np.log10(seas.sel(season=s)), f"chl_log_{s}", dict(a, units="log10(mg m-3)"))
C.write_tif(seas.sel(season="timur") / seas.sel(season="barat"), "chl_ratio_timur_barat",
            dict(units="rasio", keterangan="klorofil Jun-Agu / Des-Feb, 2015-2024"))
# klimatologi bulanan (12 peta) untuk pemilih waktu
for m in range(1, 13):
    C.write_tif(np.log10(clim_m.sel(month=m)), f"chl_log_bulan{m:02d}", dict(units="log10(mg m-3)", bulan=m))
# klorofil Jun-Agu tiap tahun (dipakai H8 & antartahun)
jja = chl.where(chl.time.dt.month.isin([6, 7, 8]), drop=True).groupby("time.year").mean("time")
jja.to_netcdf(C.PROC / "chl_jja_yearly.nc")
print("Klorofil selesai", chl.shape)

# ------------------------------------------------------------------ SST
src = C.std_coords(xr.open_dataset(C.RAW / "SST 2015-2025.nc"))
mons = []
for y in range(2015, 2025):
    d = src["analysed_sst"].sel(time=str(y)).load() - 273.15      # K -> degC
    mons.append(d.resample(time="MS").mean())
sst = xr.concat(mons, "time")
sst.name = "sst"
sst.attrs = dict(units="degC", long_name="SST bulanan", source="OSTIA L4 0,05 deg")
sst.to_netcdf(C.PROC / "sst_monthly.nc")
lon_s, lat_s = sst.lon.values, sst.lat.values
mk_s = C.region_masks(lon_s, lat_s)

# gradien |grad SST| (degC/km) dari tiap peta bulanan
X, Y = C.km_xy(lon_s, lat_s)
dTdx = sst.differentiate("lon") / (111.32 * np.cos(np.deg2rad(sst.lat)))
dTdy = sst.differentiate("lat") / 110.57
grad = np.hypot(dTdx, dTdy)
grad.attrs["units"] = "degC/km"

out_ts = [C.to_long(C.region_mean(sst, mk_s), "sst", "degC")]
sclim = sst.groupby("time.month").mean("time")
out_ts.append(C.to_long(C.region_mean(sst.groupby("time.month") - sclim, mk_s), "sst_anom", "degC"))
out_ts.append(C.to_long(C.region_mean(grad, mk_s), "sst_grad", "degC/km"))
pd.concat(out_ts).to_csv(C.PROC / "sst_timeseries.csv", index=False)

sseas = C.seasonal_clim(sst)
gseas = C.seasonal_clim(grad)
for s in C.SEASONS:
    a = dict(periode="2015-2024", musim=C.SEASON_LABEL[s], sumber="OSTIA L4 0,05 deg")
    C.write_tif(sseas.sel(season=s), f"sst_{s}", dict(a, units="degC"))
    C.write_tif(gseas.sel(season=s), f"sst_grad_{s}", dict(a, units="degC/km"))
for m in range(1, 13):
    C.write_tif(sclim.sel(month=m), f"sst_bulan{m:02d}", dict(units="degC", bulan=m))
sjja = sst.where(sst.time.dt.month.isin([6, 7, 8]), drop=True).groupby("time.year").mean("time")
sjja.to_netcdf(C.PROC / "sst_jja_yearly.nc")

# ------------------------------------------------------------------ front SST vs front pasut
fp = C.front_points()
fx, fy = C.km_xy(fp[:, 0], fp[:, 1])
tree = cKDTree(np.c_[fx, fy])
LO, LA = np.meshgrid(lon_s, lat_s)
gx, gy = C.km_xy(LO.ravel(), LA.ravel())
dist = tree.query(np.c_[gx, gy])[0].reshape(LO.shape)
shelf = (mk_s["Zona teraduk pasut"] | mk_s["Zona front pasut"] | mk_s["Zona berlapis (paparan)"])
# hanya sel paparan dalam jangkauan 150 km dari front (supaya pembanding setara)
rows = []
for s in C.SEASONS:
    g = gseas.sel(season=s).values
    ok = shelf & np.isfinite(g) & (dist < 150)
    near = ok & (dist <= 10)
    far = ok & (dist > 10)
    thr = np.nanpercentile(g[ok], 90)
    top = ok & (g >= thr)
    # klorofil di sekitar front (grid klorofil -> sampel nearest ke grid SST)
    rows.append(dict(musim=s, grad_dekat_front_10km=np.nanmean(g[near]), grad_jauh_front=np.nanmean(g[far]),
                     rasio_dekat_jauh=np.nanmean(g[near]) / np.nanmean(g[far]),
                     jarak_median_sel_gradien_p90_km=np.nanmedian(dist[top]),
                     jarak_median_semua_sel_km=np.nanmedian(dist[ok]),
                     n_dekat=int(near.sum()), n_jauh=int(far.sum()), unit_grad="degC/km"))
fr = pd.DataFrame(rows)
fr.to_csv(C.PROC / "front_sst_vs_tidal.csv", index=False)
print(fr.round(4).to_string())
xr.DataArray(dist, coords=dict(lat=lat_s, lon=lon_s), dims=("lat", "lon")).to_netcdf(C.PROC / "dist_to_tidal_front_sstgrid.nc")
print("SST selesai")

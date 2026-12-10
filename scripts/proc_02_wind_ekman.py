"""7.5 Angin ERA5 -> tegangan angin, transpor Ekman, Ekman pumping w_E, indeks upwelling tepi paparan.
Menggantikan scripts/process_wind_ekman.py lama (diambil alih dengan izin; lihat README).

Rumus (SI):
  tau = rho_a * C_D * |U10| * U10   (per jam), rho_a = 1,22 kg m-3, C_D = 1,3e-3 (konstan)
  f = 2*Omega*sin(lat)  (negatif di belahan selatan)
  M_x = tau_y/(rho_w f), M_y = -tau_x/(rho_w f)         [m2/s, transpor volume per satuan lebar]
  w_E = (1/rho_w) * [d(tau_y/f)/dx - d(tau_x/f)/dy]     [m/s, positif = naik (upwelling)]
Rata-rata bulanan diambil dari tau per jam (bukan dari angin rata-rata). Karena M dan w_E linear terhadap tau,
menghitungnya dari tau bulanan sama dengan merata-ratakan hasil per jam.
Tepi paparan: pita sel ERA5 0,25 deg yang memuat isobath 200 m GEBCO. Transpor tegak lurus isobath
(ke arah laut dalam = positif = mendukung upwelling tepi paparan).
Pantai selatan Papua: sel <= 60 km dari daratan Papua; transpor ke arah lepas pantai (barat daya) = positif.
"""
import json

import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage

import common as C

RHO_A, RHO_W, CD, OMEGA = 1.22, 1025.0, 1.3e-3, 7.2921e-5
DAY = 86400.0

taux_m, tauy_m, spd_m = [], [], []
for y in range(2015, 2025):
    ds = C.std_coords(xr.open_dataset(C.RAW / f"Kecepatan Angin {y}.nc"))
    u, v = ds["u10"].load(), ds["v10"].load()
    sp = np.hypot(u, v)
    taux_m.append((RHO_A * CD * sp * u).resample(time="MS").mean())
    tauy_m.append((RHO_A * CD * sp * v).resample(time="MS").mean())
    spd_m.append(sp.resample(time="MS").mean())
    print("angin", y, int(u.time.size), "jam")
taux = xr.concat(taux_m, "time")
tauy = xr.concat(tauy_m, "time")
spd = xr.concat(spd_m, "time")
lon, lat = taux.lon.values, taux.lat.values

f = 2 * OMEGA * np.sin(np.deg2rad(taux.lat))
Mx = tauy / (RHO_W * f)
My = -taux / (RHO_W * f)
dx = 111320.0 * np.cos(np.deg2rad(taux.lat))
dy = 110574.0
wE = ((tauy / f).differentiate("lon") / dx - (taux / f).differentiate("lat") / dy) / RHO_W   # m/s
tau = np.hypot(taux, tauy)

mon = xr.Dataset(dict(taux=taux, tauy=tauy, tau=tau, Mx=Mx, My=My, wE=wE, wspd=spd))
mon["taux"].attrs["units"] = mon["tauy"].attrs["units"] = mon["tau"].attrs["units"] = "N m-2"
mon["Mx"].attrs["units"] = mon["My"].attrs["units"] = "m2 s-1"
mon["wE"].attrs["units"] = "m s-1"
mon.to_netcdf(C.PROC / "ekman_monthly.nc")

# ------------------------------------------------------------------ tepi paparan & pantai Papua
hc = C.depth_on(lon, lat, coarse=True)              # rata-rata blok GEBCO per sel 0,25 deg
g = C._gebco()
band = np.zeros_like(hc, dtype=bool)
dl = 0.125
for j, la in enumerate(lat):
    sub = g.sel(lat=slice(la - dl, la + dl))
    for i, lo in enumerate(lon):
        b = sub.sel(lon=slice(lo - dl, lo + dl)).values
        b = b[b > 0]
        band[j, i] = b.size > 0 and b.min() < C.SHELF_EDGE_M < b.max() and np.median(b) > 50
# arah normal isobath (ke arah lebih dalam) dari gradien kedalaman yang dihaluskan
hs = ndimage.gaussian_filter(np.nan_to_num(hc, nan=0.0), 1.0)
# gradien per km (koreksi skala bujur)
gy_ = np.gradient(hs, axis=0) / 110.57
gx_ = np.gradient(hs, axis=1) / (111.32 * np.cos(np.deg2rad(lat)))[:, None]
nrm = np.hypot(gx_, gy_)
nx, ny = gx_ / np.where(nrm > 0, nrm, np.nan), gy_ / np.where(nrm > 0, nrm, np.nan)
M_cross = Mx * xr.DataArray(nx, dims=("lat", "lon")) + My * xr.DataArray(ny, dims=("lat", "lon"))

# pantai selatan Papua: sel laut <= 60 km dari daratan Papua (lon > 136,5; tidak termasuk Kep. Aru)
land = (g < 0)
land_papua = land & (g.lon > 136.5) & (g.lat > -9.3)
dist_land = ndimage.distance_transform_edt(~land_papua.values) * (1 / 240) * 111.0   # km (grid GEBCO 1/240 deg)
dist_land = xr.DataArray(dist_land, coords=g.coords, dims=g.dims)
dpap = C.nearest(dist_land, lon, lat)
coast = (hc > 0) & (dpap <= 60) & (dpap > 0)
off = np.array([-0.756, -0.655])                    # arah lepas pantai (barat daya) tegak lurus garis pantai
M_off = Mx * off[0] + My * off[1]

masks = C.region_masks(lon, lat)
masks_ext = dict(masks)
masks_ext["Pita tepi paparan (isobath 200 m)"] = band
masks_ext["Pantai selatan Papua (<=60 km)"] = coast

ts = []
for var, da, unit, scale in [("tau", tau, "N m-2", 1), ("taux", taux, "N m-2", 1), ("tauy", tauy, "N m-2", 1),
                             ("ekman_Mx", Mx, "m2 s-1", 1), ("ekman_My", My, "m2 s-1", 1),
                             ("w_E", wE * DAY, "m/hari", 1), ("wind_speed", spd, "m s-1", 1)]:
    ts.append(C.to_long(C.region_mean(da * scale, masks_ext), var, unit))
ts.append(C.to_long(C.region_mean(M_cross, {"Pita tepi paparan (isobath 200 m)": band}),
                    "ekman_M_cross_isobath", "m2 s-1 (positif = ke laut dalam)"))
ts.append(C.to_long(C.region_mean(M_off, {"Pantai selatan Papua (<=60 km)": coast}),
                    "ekman_M_offshore_papua", "m2 s-1 (positif = menjauhi pantai)"))
ekts = pd.concat(ts)
ekts.to_csv(C.PROC / "ekman_timeseries.csv", index=False)

# ------------------------------------------------------------------ peta musiman + vektor
sea = xr.DataArray(hc > 0, dims=("lat", "lon"), coords=dict(lat=lat, lon=lon))
for s in C.SEASONS:
    sel = mon.where(mon.time.dt.month.isin(C.SEASONS[s]), drop=True).mean("time")
    a = dict(periode="2015-2024", musim=C.SEASON_LABEL[s], sumber="ERA5 per jam 0,25 deg")
    C.write_tif(sel.tau, f"tau_{s}", dict(a, units="N m-2"))
    C.write_tif((sel.wE * DAY).where(sea), f"wE_{s}", dict(a, units="m/hari (positif naik)"))
    C.write_tif(np.hypot(sel.Mx, sel.My), f"ekmanM_{s}", dict(a, units="m2 s-1"))
    feats = []
    for j in range(0, len(lat), 2):
        for i in range(0, len(lon), 2):
            if not bool(sea[j, i]):
                continue
            feats.append(dict(type="Feature", geometry=dict(type="Point", coordinates=[float(lon[i]), float(lat[j])]),
                              properties=dict(taux=float(sel.taux[j, i]), tauy=float(sel.tauy[j, i]),
                                              Mx=float(sel.Mx[j, i]), My=float(sel.My[j, i]),
                                              wE_m_hari=float(sel.wE[j, i] * DAY))))
    json.dump(dict(type="FeatureCollection", features=feats), open(C.PROC / f"wind_ekman_vectors_{s}.geojson", "w"))
C.write_tif(xr.DataArray(band.astype("float32"), coords=dict(lat=lat, lon=lon), dims=("lat", "lon")).where(band),
            "shelf_edge_band", dict(units="1", keterangan="sel ERA5 yang memuat isobath 200 m GEBCO"))

# ringkasan musiman
ekts["date"] = pd.to_datetime(ekts.date)
ekts["musim"] = ekts.date.dt.month.map(C.MONTH2SEASON)
summ = ekts.groupby(["variable", "region", "musim"]).value.mean().unstack("musim")[list(C.SEASONS)]
summ.to_csv(C.PROC / "ekman_seasonal_summary.csv")
print(summ.round(4).to_string())
print("sel pita tepi paparan:", int(band.sum()), "sel pantai Papua:", int(coast.sum()))

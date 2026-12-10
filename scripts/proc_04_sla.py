"""7.3 Muka laut: SLA bulanan, klimatologi musiman, fit harmonik tahunan + setengah tahunan, PSMSL Saumlaki,
dan setup monsun di paparan.

Masukan : data/raw/Sea Level Anomaly 2015-2025.nc (CMEMS DUACS L4 0,125 deg harian, var sla [m])
          data/raw/2274.rlrdata.txt (PSMSL RLR bulanan Saumlaki, mm)
          data/processed/ekman_monthly.nc (dari proc_02)
Fit per sel: eta(t) = a0 + A1 cos(w t - p1) + A2 cos(2 w t - p2), w = 2 pi / 12 bulan.
Fase dinyatakan sebagai bulan puncak (1 = Januari).
Setup monsun (analisis skala): d_eta ~ tau * L / (rho g h), tau = rata-rata |tau| musim di paparan,
L = panjang paparan searah angin dominan, h = kedalaman rata-rata paparan (GEBCO, < 200 m).
Dibandingkan dengan beda SLA hilir-hulu angin (kotak paparan barat vs timur) Jun-Agu dikurangi Des-Feb.
Keluaran: sla_timeseries.csv, sla_harmonic_*.tif, sla_<musim>.tif, sla_setup.csv, psmsl_saumlaki_seasonal.csv
"""
import numpy as np
import pandas as pd
import xarray as xr

import common as C

RHO_W, G = 1025.0, 9.81
src = C.std_coords(xr.open_dataset(C.RAW / "Sea Level Anomaly 2015-2025.nc")).sel(time=slice(C.T0, C.T1))
sla = src["sla"].load().resample(time="MS").mean()
sla.attrs["units"] = "m"
sla.to_netcdf(C.PROC / "sla_monthly.nc")
lon, lat = sla.lon.values, sla.lat.values
mk = C.region_masks(lon, lat)

# kotak hulu (timur) dan hilir (barat) angin tenggara, hanya sel paparan
h = C.depth_on(lon, lat)
LO = np.broadcast_to(lon, (len(lat), len(lon)))
shelf = (h > 0) & (h < C.SHELF_EDGE_M)
mk_box = {"Kotak paparan timur (hulu angin, >138,5 BT)": shelf & (LO > 138.5),
          "Kotak paparan barat (hilir angin, <135,5 BT)": shelf & (LO < 135.5)}
allm = dict(mk, **mk_box)
ts = [C.to_long(C.region_mean(sla * 100, allm), "sla", "cm")]
clim = sla.groupby("time.month").mean("time")
ts.append(C.to_long(C.region_mean((sla.groupby("time.month") - clim) * 100, allm), "sla_anom_nonseasonal", "cm"))

# ------------------------------------------------------------------ fit harmonik per sel
t = (sla.time.dt.year - 2015) * 12 + sla.time.dt.month - 1
w = 2 * np.pi / 12
Xd = np.c_[np.ones(t.size), np.cos(w * t), np.sin(w * t), np.cos(2 * w * t), np.sin(2 * w * t)]
Y = sla.values.reshape(t.size, -1)
ok = np.isfinite(Y).all(0)
coef = np.full((5, Y.shape[1]), np.nan)
coef[:, ok] = np.linalg.lstsq(Xd, Y[:, ok], rcond=None)[0]
A1 = np.hypot(coef[1], coef[2]).reshape(len(lat), len(lon)) * 100
A2 = np.hypot(coef[3], coef[4]).reshape(len(lat), len(lon)) * 100
ph1 = (np.arctan2(coef[2], coef[1]) / w) % 12          # bulan puncak (0 = Jan)
ph2 = (np.arctan2(coef[4], coef[3]) / (2 * w)) % 6
mk2 = lambda a: xr.DataArray(a.reshape(len(lat), len(lon)) if a.ndim == 1 else a, coords=dict(lat=lat, lon=lon), dims=("lat", "lon"))
C.write_tif(mk2(A1), "sla_annual_amp", dict(units="cm", keterangan="amplitudo harmonik tahunan SLA 2015-2024"))
C.write_tif(mk2(ph1 + 1), "sla_annual_peakmonth", dict(units="bulan (1=Jan)", keterangan="bulan puncak harmonik tahunan"))
C.write_tif(mk2(A2), "sla_semiannual_amp", dict(units="cm"))
seas = C.seasonal_clim(sla * 100)
for s in C.SEASONS:
    C.write_tif(seas.sel(season=s), f"sla_{s}", dict(units="cm", periode="2015-2024", musim=C.SEASON_LABEL[s],
                                                   sumber="CMEMS DUACS L4 0,125 deg"))
harm = []
for r, m in allm.items():
    w8 = np.cos(np.deg2rad(lat))[:, None] * np.ones_like(m)
    sel = m & np.isfinite(A1)
    harm.append(dict(region=r, amp_tahunan_cm=np.nansum(A1[sel] * w8[sel]) / w8[sel].sum(),
                     bulan_puncak_tahunan=float(np.angle(np.nansum(np.exp(1j * w * ph1.reshape(A1.shape)[sel]))) / w % 12 + 1),
                     amp_setengah_tahunan_cm=np.nansum(A2[sel] * w8[sel]) / w8[sel].sum()))
harm = pd.DataFrame(harm)
harm.to_csv(C.PROC / "sla_harmonic_regions.csv", index=False)

# ------------------------------------------------------------------ PSMSL Saumlaki
p = pd.read_csv(C.RAW / "2274.rlrdata.txt", sep=";", header=None, names=["dec", "mm", "miss", "flag"])
p = p[p.mm > -99999].copy()
p["year"] = np.floor(p.dec).astype(int)
p["month"] = np.round((p.dec - p.year) * 12 + 0.5).astype(int)
p["date"] = pd.to_datetime(dict(year=p.year, month=p.month, day=1))
pc = p.groupby("month").mm.mean() - p.mm.mean()
# SLA di sel laut terdekat Saumlaki (131,29 BT berada di luar grid SLA -> pakai sel 133 BT terdekat; dicatat)
src_c = sla.sel(lon=133.06, lat=-7.98, method="nearest")
sc = (src_c.groupby("time.month").mean() - src_c.mean()) * 1000
ps = pd.DataFrame(dict(month=range(1, 13), psmsl_saumlaki_mm=pc.values, sla_sel_terdekat_mm=sc.values))
ps["keterangan"] = (f"PSMSL 2274 Saumlaki {p.date.min():%Y-%m}..{p.date.max():%Y-%m} (n={len(p)}); "
                    f"SLA sel {float(src_c.lon):.2f} BT {float(src_c.lat):.2f} LS (2015-2024)")
ps.to_csv(C.PROC / "psmsl_saumlaki_seasonal.csv", index=False)
r_ps = np.corrcoef(ps.psmsl_saumlaki_mm, ps.sla_sel_terdekat_mm)[0, 1]
pts = p[["date", "mm"]].assign(region="Saumlaki (PSMSL 2274)", variable="psmsl_rlr", unit="mm")
pts = pts.rename(columns={"mm": "value"})
pts["date"] = pts.date.dt.strftime("%Y-%m-%d")
ts.append(pts[["date", "region", "variable", "value", "unit"]])
pd.concat(ts).to_csv(C.PROC / "sla_timeseries.csv", index=False)

# ------------------------------------------------------------------ setup monsun
ek = xr.open_dataset(C.PROC / "ekman_monthly.nc")
hk = C.depth_on(ek.lon.values, ek.lat.values)
shelf_e = (hk > 0) & (hk < C.SHELF_EDGE_M)
rows = []
hg = C.depth_on(lon, lat)
h_mean = float(np.nanmean(np.where(shelf, hg, np.nan)))
d_sla = C.region_mean(sla * 100, mk_box)
d_sla["musim"] = d_sla.index.month.map(C.MONTH2SEASON)
gs = d_sla.groupby("musim").mean()
east, west = list(mk_box)
obs = {s: gs.loc[s, west] - gs.loc[s, east] for s in C.SEASONS}
for s in ("barat", "timur"):
    sel = ek.where(ek.time.dt.month.isin(C.SEASONS[s]), drop=True).mean("time")
    tx = float(sel.taux.where(shelf_e).mean())
    ty = float(sel.tauy.where(shelf_e).mean())
    tau = np.hypot(tx, ty)
    ang = np.arctan2(ty, tx)
    # panjang paparan searah angin: rentang proyeksi sel paparan pada sumbu angin (persentil 5-95)
    LOg, LAg = np.meshgrid(lon, lat)
    x, y = C.km_xy(LOg[shelf], LAg[shelf])
    proj = x * np.cos(ang) + y * np.sin(ang)
    L = (np.percentile(proj, 95) - np.percentile(proj, 5)) * 1000
    deta = tau * L / (RHO_W * G * h_mean) * 100
    rows.append(dict(musim=s, tau_x=tx, tau_y=ty, tau=tau, arah_angin_ke_deg_dari_timur=np.degrees(ang),
                     L_km=L / 1000, h_rata2_paparan_m=h_mean, setup_teori_cm=deta,
                     beda_sla_barat_minus_timur_cm=obs[s]))
st = pd.DataFrame(rows)
st["beda_sla_JJA_minus_DJF_cm"] = obs["timur"] - obs["barat"]
st["setup_teori_JJA_minus_DJF_cm"] = st.loc[st.musim == "timur", "setup_teori_cm"].values[0] + st.loc[st.musim == "barat", "setup_teori_cm"].values[0]
st.to_csv(C.PROC / "sla_setup.csv", index=False)
print(harm.round(2).to_string())
print("korelasi siklus musiman PSMSL vs SLA:", round(r_ps, 2))
print(ps.round(1).to_string())
print(st.round(3).T.to_string())

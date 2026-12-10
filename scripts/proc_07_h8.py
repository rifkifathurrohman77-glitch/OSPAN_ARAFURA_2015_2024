"""7.7 Skenario H8: musim timur pada tahun El Nino/IOD+ (hangat) vs La Nina/IOD- (dingin).

Aturan kelompok tahun (disepakati): indeks gabungan I = ONI_JJA + DMI_JJA (rata-rata Jun-Agu);
3 tahun I tertinggi = hangat, 3 tahun I terendah = dingin, sisanya netral (tidak dipakai).
ONI: NOAA CPC oni.ascii.txt (musim 'JJA', kolom ANOM). DMI: NOAA PSL HadISST1.1 dmi.had.long.data.txt (rata-rata Jun, Jul, Agu).
Komposit Jun-Agu dan Sep-Nov per kelompok: tau, |M_Ekman|, w_E, SST, klorofil, phi, SLA.
Peta selisih hangat - dingin (GeoTIFF) dan tabel rata-rata per zona + nilai tiap tahun (untuk melihat sebaran).
Keterbatasan: 3 tahun per kelompok -> indikatif, bukan uji statistik kuat; 2019 hangat terutama karena IOD+;
komposit menunjukkan keterkaitan, bukan sebab-akibat.
"""
import numpy as np
import pandas as pd
import xarray as xr

import common as C

DAY = 86400.0
# ------------------------------------------------------------------ indeks
oni = pd.read_csv(C.RAW / "oni.ascii.txt", sep=r"\s+")
oni_jja = oni[oni.SEAS == "JJA"].set_index("YR").ANOM
rows = []
for line in open(C.RAW / "dmi.had.long.data.txt"):
    p = line.split()
    if len(p) == 13:
        try:
            rows.append([int(p[0])] + [float(x) for x in p[1:]])
        except ValueError:
            pass
dmi = pd.DataFrame(rows).set_index(0).replace(-9999.0, np.nan)
dmi_jja = dmi[[6, 7, 8]].mean(axis=1)
idx = pd.DataFrame(dict(ONI_JJA=oni_jja.loc[2015:2024], DMI_JJA=dmi_jja.loc[2015:2024]))
idx["I_gabungan"] = idx.ONI_JJA + idx.DMI_JJA
rank = idx.I_gabungan.rank()
idx["kelompok"] = np.where(rank >= 8, "hangat", np.where(rank <= 3, "dingin", "netral"))
idx.index.name = "tahun"
idx.round(3).to_csv(C.PROC / "h8_years.csv")
WARM = sorted(idx[idx.kelompok == "hangat"].index)
COLD = sorted(idx[idx.kelompok == "dingin"].index)
assert WARM == C.H8_WARM and COLD == C.H8_COLD, (WARM, COLD)

# ------------------------------------------------------------------ medan bulanan
ek = xr.open_dataset(C.PROC / "ekman_monthly.nc")
F = dict(
    tau=(ek.tau, "N m-2"), M_ekman=(np.hypot(ek.Mx, ek.My), "m2 s-1"), wE=(ek.wE * DAY, "m/hari"),
    sst=(xr.open_dataarray(C.PROC / "sst_monthly.nc"), "degC"),
    chl_log=(np.log10(xr.open_dataarray(C.PROC / "chl_monthly.nc")), "log10(mg m-3)"),
    phi=(xr.open_dataset(C.PROC / "pea_monthly.nc").phi, "J m-3"),
    sla=(xr.open_dataarray(C.PROC / "sla_monthly.nc") * 100, "cm"),
)
rows, yrows = [], []
for var, (da, unit) in F.items():
    mk = C.region_masks(da.lon.values, da.lat.values)
    for sname in ("timur", "peralihan2"):
        sub = da.where(da.time.dt.month.isin(C.SEASONS[sname]), drop=True)
        yr = sub.groupby("time.year").mean("time")
        w = yr.sel(year=WARM).mean("year")
        c = yr.sel(year=COLD).mean("year")
        d = w - c
        if sname == "timur" or var in ("chl_log", "sst", "wE", "tau"):
            C.write_tif(w, f"h8_{var}_{sname}_hangat", dict(units=unit, tahun=WARM))
            C.write_tif(c, f"h8_{var}_{sname}_dingin", dict(units=unit, tahun=COLD))
            C.write_tif(d, f"h8_{var}_{sname}_selisih", dict(units=unit, keterangan="hangat minus dingin"))
        reg = C.region_mean(yr.rename(year="time").assign_coords(time=pd.to_datetime([f"{y}-07-01" for y in yr.year.values])), mk)
        reg.index = reg.index.year
        for r in mk:
            vw, vc = reg.loc[WARM, r], reg.loc[COLD, r]
            rows.append(dict(variabel=var, satuan=unit, musim=sname, region=r, hangat=vw.mean(), dingin=vc.mean(),
                             selisih=vw.mean() - vc.mean(),
                             selisih_persen=(100 * (vw.mean() - vc.mean()) / abs(vc.mean())) if var not in ("chl_log", "sst", "sla", "wE") else np.nan,
                             rasio_chl=(10 ** (vw.mean() - vc.mean())) if var == "chl_log" else np.nan,
                             sebaran_hangat=f"{vw.min():.3g}..{vw.max():.3g}", sebaran_dingin=f"{vc.min():.3g}..{vc.max():.3g}",
                             tumpang_tindih=bool(vw.min() <= vc.max() and vc.min() <= vw.max())))
            for y in reg.index:
                yrows.append(dict(variabel=var, satuan=unit, musim=sname, region=r, tahun=int(y),
                                  kelompok=idx.loc[y, "kelompok"], nilai=reg.loc[y, r]))
S = pd.DataFrame(rows)
S.to_csv(C.PROC / "h8_summary.csv", index=False)
pd.DataFrame(yrows).to_csv(C.PROC / "h8_yearly_values.csv", index=False)

# ------------------------------------------------------------------ uji B1: tau ~ U10^2
spd = ek.wspd.where(ek.time.dt.month.isin([6, 7, 8]), drop=True).groupby("time.year").mean("time")
mk = C.region_masks(ek.lon.values, ek.lat.values)["Domain Arafura"]
u_w = float(spd.sel(year=WARM).where(mk).mean()); u_c = float(spd.sel(year=COLD).where(mk).mean())
t = S[(S.variabel == "tau") & (S.musim == "timur") & (S.region == "Domain Arafura")].iloc[0]
b1 = pd.DataFrame([dict(U10_hangat=u_w, U10_dingin=u_c, rasio_U=u_w / u_c, prediksi_rasio_tau_dari_U2=(u_w / u_c) ** 2,
                        rasio_tau_data=t.hangat / t.dingin)])
b1.to_csv(C.PROC / "h8_b1_check.csv", index=False)

# baris Panel 4
g = S.set_index(["variabel", "musim", "region"])
ch = g.loc[("chl_log", "timur", "Tepi paparan/laut dalam (>200 m)")]
cm = g.loc[("chl_log", "timur", "Zona teraduk pasut")]
new = pd.DataFrame([
    dict(indikator="H8: tau musim timur hangat vs dingin", prediksi_B1=f"tau ~ U10^2: rasio U {b1.rasio_U[0]:.3f} -> rasio tau {b1.prediksi_rasio_tau_dari_U2[0]:.3f}",
         hasil_data=f"rasio tau data {b1.rasio_tau_data[0]:.3f} (domain, Jun-Agu)", selisih=f"{b1.rasio_tau_data[0] - b1.prediksi_rasio_tau_dari_U2[0]:+.3f}",
         satuan="rasio", sumber_prediksi="B1 tambahan (dilengkapi setelah proposal H3); kerangka H8", catatan="h8_b1_check.csv"),
    dict(indikator="H8: klorofil musim timur hangat vs dingin", prediksi_B1="Jika upwelling dominan: selisih terpusat di tepi paparan; zona teraduk pasut tinggi di kedua kelompok",
         hasil_data=f"tepi paparan x{ch.rasio_chl:.2f}; zona teraduk pasut x{cm.rasio_chl:.2f}", selisih="lihat h8_summary.csv",
         satuan="rasio klorofil", sumber_prediksi="Kerangka skenario H8", catatan="3 tahun per kelompok: indikatif"),
])
pvr = C.PROC / "prediction_vs_result.csv"
old = pd.read_csv(pvr)
old = old[~old.indikator.astype(str).str.startswith("H8:")]
pd.concat([old, new], ignore_index=True).to_csv(pvr, index=False)

pd.set_option("display.width", 250)
print(idx.round(2).to_string())
print(S[S.musim == "timur"].drop(columns=["satuan"]).round(3).to_string())
print(b1.round(3).to_string())

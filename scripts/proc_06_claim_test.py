"""7.6 Uji klaim B4: "Klorofil tinggi di Laut Arafura pada musim timur disebabkan upwelling, bukan pasut."

Bukti yang dihitung (semua dari file hasil proc_01..05 dan bagian pasut):
 A. Tabel per region: klorofil Jun-Agu vs Des-Feb (rasio), SST, w_E, |M_Ekman|, phi, U_eq.
 B. Sumbangan tiap zona terhadap kenaikan klorofil Jun-Agu minus Des-Feb (berbobot luas).
 C. Korelasi spasial Spearman (grid klorofil 4 km): log10 klorofil Jun-Agu dan log10 rasio timur/barat
    terhadap log10(h/U^3), w_E Jun-Agu, SST Jun-Agu, phi Jun-Agu. (Sel bertetangga tidak independen:
    rho dipakai sebagai ukuran kesesuaian pola, bukan uji signifikansi.)
 D. Antartahun 2015-2024: anomali klorofil Jun-Agu per region vs anomali tau, w_E, SST Jun-Agu (10 titik).
    Pasut astronomis praktis sama tiap tahun -> tidak dapat menjelaskan beda antartahun.
 E. Lag-korelasi bulanan (Panel 3): tau domain vs klorofil per region, lag 0-4 bulan (mentah dan anomali).
Putusan disusun dari aturan tertulis di bawah (bagian F) dan disimpan di claim_verdict.csv.
Baris prediction_vs_result.csv berawalan "Klorofil:", "Ekman:", "PEA:", "SLA:", "Stasiun:", "B1 tambahan:" ditimpa.
"""
import numpy as np
import pandas as pd
import rioxarray
import xarray as xr
from scipy.stats import spearmanr

import common as C

DAY = 86400.0
chl = xr.open_dataarray(C.PROC / "chl_monthly.nc")
sst = xr.open_dataarray(C.PROC / "sst_monthly.nc")
ek = xr.open_dataset(C.PROC / "ekman_monthly.nc")
pea = xr.open_dataset(C.PROC / "pea_monthly.nc").phi
lonc, latc = chl.lon.values, chl.lat.values
mk = C.region_masks(lonc, latc)
ZONES = C.REGIONS[1:]


def season_mean(da, s):
    return da.where(da.time.dt.month.isin(C.SEASONS[s]), drop=True).mean("time")


def on_chl(da2d):
    return C.nearest(da2d, lonc, latc)


def rmean(arr, m):
    w = np.cos(np.deg2rad(latc))[:, None] * np.ones_like(arr)
    ok = m & np.isfinite(arr)
    return float((arr[ok] * w[ok]).sum() / w[ok].sum())


ueq = rioxarray.open_rasterio(C.PROC / "tidal_rasters/U_eq.tif").squeeze(drop=True).rename(x="lon", y="lat").sortby("lat")
hu3 = C._hu3()
F = {}
for s in ("barat", "timur"):
    F[f"chl_{s}"] = season_mean(chl, s).values
    F[f"sst_{s}"] = on_chl(season_mean(sst, s))
    F[f"wE_{s}"] = on_chl(season_mean(ek.wE, s) * DAY)
    F[f"M_{s}"] = on_chl(np.hypot(season_mean(ek.Mx, s), season_mean(ek.My, s)))
    F[f"tau_{s}"] = on_chl(season_mean(ek.tau, s))
    F[f"phi_{s}"] = on_chl(season_mean(pea, s))
F["ueq"] = on_chl(ueq)
F["hu3"] = on_chl(hu3)

# ------------------------------------------------------------------ A. tabel per region
rows = []
for r, m in mk.items():
    rows.append(dict(region=r, chl_DJF=rmean(F["chl_barat"], m), chl_JJA=rmean(F["chl_timur"], m),
                     rasio_JJA_DJF=rmean(F["chl_timur"], m) / rmean(F["chl_barat"], m),
                     sst_DJF=rmean(F["sst_barat"], m), sst_JJA=rmean(F["sst_timur"], m),
                     wE_JJA_m_hari=rmean(F["wE_timur"], m), M_ekman_JJA_m2s=rmean(F["M_timur"], m),
                     tau_JJA=rmean(F["tau_timur"], m), phi_DJF=rmean(F["phi_barat"], m), phi_JJA=rmean(F["phi_timur"], m),
                     U_eq_ms=rmean(F["ueq"], m), luas_frac=float(m.sum() / mk["Domain Arafura"].sum())))
A = pd.DataFrame(rows)
A.to_csv(C.PROC / "claim_region_table.csv", index=False)

# ------------------------------------------------------------------ B. sumbangan kenaikan klorofil
w = np.cos(np.deg2rad(latc))[:, None] * np.ones_like(F["chl_timur"])
inc = F["chl_timur"] - F["chl_barat"]
tot = np.nansum(np.where(mk["Domain Arafura"], inc * w, 0))
B = pd.DataFrame([dict(region=z, sumbangan_kenaikan_frac=np.nansum(np.where(mk[z], inc * w, 0)) / tot,
                       luas_frac=float(mk[z].sum() / mk["Domain Arafura"].sum())) for z in ZONES])
B.to_csv(C.PROC / "claim_increase_share.csv", index=False)
C.write_tif(xr.DataArray(inc, coords=dict(lat=latc, lon=lonc), dims=("lat", "lon")), "chl_increase_timur_minus_barat",
            dict(units="mg m-3", keterangan="klorofil Jun-Agu minus Des-Feb, 2015-2024"))

# ------------------------------------------------------------------ C. korelasi spasial
lchl = np.log10(F["chl_timur"])
lrat = np.log10(F["chl_timur"] / F["chl_barat"])
rows = []
for nm, x in [("log10(h/U^3) U_eq", F["hu3"]), ("w_E Jun-Agu", F["wE_timur"]), ("SST Jun-Agu", F["sst_timur"]),
              ("phi Jun-Agu", F["phi_timur"]), ("|M_Ekman| Jun-Agu", F["M_timur"])]:
    for tn, y in [("log10 klorofil Jun-Agu", lchl), ("log10 rasio klorofil Jun-Agu/Des-Feb", lrat)]:
        ok = mk["Domain Arafura"] & np.isfinite(x) & np.isfinite(y)
        rho = spearmanr(x[ok], y[ok]).statistic
        rows.append(dict(prediktor=nm, target=tn, spearman_rho=rho, n_sel=int(ok.sum())))
Cc = pd.DataFrame(rows)
Cc.to_csv(C.PROC / "claim_spatial_corr.csv", index=False)

# ------------------------------------------------------------------ D. antartahun
jja = lambda da: da.where(da.time.dt.month.isin([6, 7, 8]), drop=True).groupby("time.year").mean("time")
regs = C.region_masks(ek.lon.values, ek.lat.values)
regs_s = C.region_masks(sst.lon.values, sst.lat.values)
cy = C.region_mean(np.log10(chl).rename(None), mk)
cy = cy[cy.index.month.isin([6, 7, 8])].groupby(cy.index[cy.index.month.isin([6, 7, 8])].year).mean()
ty = C.region_mean(ek.tau, regs); ty = ty[ty.index.month.isin([6, 7, 8])].groupby(ty.index[ty.index.month.isin([6, 7, 8])].year).mean()
wy = C.region_mean(ek.wE * DAY, regs); wy = wy[wy.index.month.isin([6, 7, 8])].groupby(wy.index[wy.index.month.isin([6, 7, 8])].year).mean()
sy = C.region_mean(sst, regs_s); sy = sy[sy.index.month.isin([6, 7, 8])].groupby(sy.index[sy.index.month.isin([6, 7, 8])].year).mean()
rows, yrs = [], []
for r in mk:
    for nm, x in [("tau", ty[r]), ("w_E", wy[r]), ("SST", sy[r])]:
        rows.append(dict(region=r, prediktor=f"anomali {nm} Jun-Agu", target="anomali log10 klorofil Jun-Agu",
                         spearman_rho=spearmanr(x.values, cy[r].values).statistic, n_tahun=len(x)))
    yrs.append(pd.DataFrame(dict(year=cy.index, region=r, log10chl_JJA=cy[r].values, tau_JJA=ty[r].values,
                                 wE_JJA_m_hari=wy[r].values, sst_JJA=sy[r].values)))
D = pd.DataFrame(rows)
D.to_csv(C.PROC / "claim_interannual_corr.csv", index=False)
pd.concat(yrs).to_csv(C.PROC / "claim_interannual_values.csv", index=False)

# ------------------------------------------------------------------ E. lag-korelasi (Panel 3)
tau_dom = C.region_mean(ek.tau, {"d": regs["Domain Arafura"]})["d"]
chl_r = C.region_mean(np.log10(chl).rename(None), mk)
rows = []
for r in mk:
    for kind in ("mentah", "anomali"):
        a, b = tau_dom.copy(), chl_r[r].copy()
        if kind == "anomali":
            a = a - a.groupby(a.index.month).transform("mean")
            b = b - b.groupby(b.index.month).transform("mean")
        for lag in range(0, 5):
            rows.append(dict(region=r, jenis=kind, lag_bulan=lag, korelasi_pearson=a.corr(b.shift(-lag)),
                             keterangan="tau domain mendahului klorofil sebanyak lag bulan"))
E = pd.DataFrame(rows)
E.to_csv(C.PROC / "lag_correlation_tau_chl.csv", index=False)

# ------------------------------------------------------------------ F. putusan (aturan tertulis)
Ai = A.set_index("region")
Bi = B.set_index("region")
r_mix = Ai.loc["Zona teraduk pasut"]
r_edge = Ai.loc["Tepi paparan/laut dalam (>200 m)"]
r_strat = Ai.loc["Zona berlapis (paparan)"]
share_nontidal = Bi.loc[["Zona berlapis (paparan)", "Tepi paparan/laut dalam (>200 m)"], "sumbangan_kenaikan_frac"].sum()
share_tidal = Bi.loc[["Zona teraduk pasut", "Zona front pasut"], "sumbangan_kenaikan_frac"].sum()
rho_hu3 = Cc[(Cc.prediktor.str.startswith("log10(h/U")) & (Cc.target == "log10 klorofil Jun-Agu")].spearman_rho.iloc[0]
rho_hu3_rat = Cc[(Cc.prediktor.str.startswith("log10(h/U")) & (Cc.target.str.contains("rasio"))].spearman_rho.iloc[0]
rho_we_rat = Cc[(Cc.prediktor == "w_E Jun-Agu") & (Cc.target.str.contains("rasio"))].spearman_rho.iloc[0]
upw_seasonal = (r_edge.rasio_JJA_DJF > 1.5) and (r_strat.rasio_JJA_DJF > 1.5)       # kenaikan musiman kuat di zona tanpa pengadukan pasut
tidal_level = (r_mix.chl_JJA > r_strat.chl_JJA) and (rho_hu3 < -0.3)                   # tingkat klorofil tertinggi di zona teraduk pasut
if upw_seasonal and tidal_level:
    verdict = "Sebagian benar"
elif upw_seasonal:
    verdict = "Benar"
elif tidal_level:
    verdict = "Salah"
else:
    verdict = "Tidak dapat diputuskan"
V = pd.DataFrame([
    dict(butir="putusan", nilai=verdict, keterangan="aturan: kenaikan musiman >1,5x di zona tanpa pengadukan pasut (bagian upwelling) "
         "DAN klorofil tertinggi di zona teraduk pasut dengan rho(log h/U3, log chl) < -0,3 (bagian pasut) -> sebagian benar"),
    dict(butir="bukti1_kenaikan_musiman", nilai=f"rasio Jun-Agu/Des-Feb: tepi paparan {r_edge.rasio_JJA_DJF:.1f}x, zona berlapis {r_strat.rasio_JJA_DJF:.1f}x, "
         f"zona teraduk pasut {r_mix.rasio_JJA_DJF:.1f}x", keterangan="claim_region_table.csv; layer chl_ratio_timur_barat"),
    dict(butir="bukti2_tingkat_klorofil_vs_pasut", nilai=f"klorofil Jun-Agu zona teraduk pasut {r_mix.chl_JJA:.2f} vs zona berlapis {r_strat.chl_JJA:.2f} "
         f"vs tepi paparan {r_edge.chl_JJA:.2f} mg m-3; rho(log h/U3, log chl Jun-Agu) = {rho_hu3:.2f}",
         keterangan="claim_spatial_corr.csv; layer log_hu3_eq + chl_log_timur"),
    dict(butir="bukti3_ekman_dan_suhu", nilai=f"tau Jun-Agu {r_edge.tau_JJA:.3f}-{r_strat.tau_JJA:.3f} N m-2 (hampir 2x Des-Feb); "
         f"SST turun ~{(r_edge.sst_DJF - r_edge.sst_JJA):.1f} degC merata di semua zona; phi tepi paparan {r_edge.phi_DJF:.0f}->{r_edge.phi_JJA:.0f} J m-3",
         keterangan="ekman_seasonal_summary.csv, sst_timeseries.csv, pea_timeseries.csv"),
    dict(butir="sumbangan_kenaikan", nilai="; ".join(f"{z} {100 * Bi.loc[z, 'sumbangan_kenaikan_frac']:.0f}% (luas {100 * Bi.loc[z, 'luas_frac']:.0f}%)" for z in ZONES)
         + " dari kenaikan absolut klorofil Jun-Agu minus Des-Feb (berbobot luas; sel pantai tanpa kelas zona membuat total tidak tepat 100%)",
         keterangan="claim_increase_share.csv"),
    dict(butir="antartahun_tepi_paparan", nilai="rho anomali klorofil vs SST = " + f"{D[(D.region == 'Tepi paparan/laut dalam (>200 m)') & (D.prediktor.str.contains('SST'))].spearman_rho.iloc[0]:.2f}, vs tau = "
         + f"{D[(D.region == 'Tepi paparan/laut dalam (>200 m)') & (D.prediktor.str.contains('tau'))].spearman_rho.iloc[0]:.2f}; zona teraduk pasut vs tau = "
         + f"{D[(D.region == 'Zona teraduk pasut') & (D.prediktor.str.contains('tau'))].spearman_rho.iloc[0]:.2f} (10 tahun)", keterangan="claim_interannual_corr.csv"),
    dict(butir="korelasi_rasio", nilai=f"rho(log h/U3, log rasio) = {rho_hu3_rat:.2f}; rho(w_E, log rasio) = {rho_we_rat:.2f}",
         keterangan="claim_spatial_corr.csv"),
])
V.to_csv(C.PROC / "claim_verdict.csv", index=False)

# ------------------------------------------------------------------ baris prediction_vs_result.csv
H3 = "Proposal H3 bag. 7.6 (prediksi kualitatif, tanpa angka)"
dom = Ai.loc["Domain Arafura"]
ekm = pd.read_csv(C.PROC / "ekman_seasonal_summary.csv").set_index(["variable", "region"])
setup = pd.read_csv(C.PROC / "sla_setup.csv").set_index("musim")
stn = pd.read_csv(C.PROC / "station_harmonics_vs_tpxo.csv").set_index("konstituen")
mcross = ekm.loc[("ekman_M_cross_isobath", "Pita tepi paparan (isobath 200 m)")]
moff = ekm.loc[("ekman_M_offshore_papua", "Pantai selatan Papua (<=60 km)")]
wspd = ekm.loc[("wind_speed", "Domain Arafura"), "timur"]
RHO_A, CD, RHO_W, OM = 1.22, 1.3e-3, 1025.0, 7.2921e-5
f75 = 2 * OM * np.sin(np.deg2rad(-7.5))
tau_b1 = RHO_A * CD * wspd ** 2
M_b1 = tau_b1 / (RHO_W * abs(f75))
M_dat = np.hypot(ekm.loc[("ekman_Mx", "Domain Arafura"), "timur"], ekm.loc[("ekman_My", "Domain Arafura"), "timur"])
B1 = "B1 tambahan (dilengkapi setelah proposal H3): analisis skala"
new = pd.DataFrame([
    dict(indikator="Klorofil: kenaikan musim timur", prediksi_B1="Klorofil musim timur lebih tinggi, terutama di wilayah berindikasi upwelling [prediksi no.1]",
         hasil_data=f"rasio Jun-Agu/Des-Feb domain {dom.rasio_JJA_DJF:.2f}; tepi paparan {r_edge.rasio_JJA_DJF:.1f}x, zona berlapis {r_strat.rasio_JJA_DJF:.1f}x, zona teraduk pasut {r_mix.rasio_JJA_DJF:.1f}x",
         selisih=f"Sebagian sesuai: kenaikan relatif terbesar di tepi paparan, tetapi kenaikan absolut terbesar di zona front pasut ({100 * Bi.loc['Zona front pasut', 'sumbangan_kenaikan_frac']:.0f}%); w_E lokal tidak cocok dengan pola kenaikan (rho {rho_we_rat:.2f})", satuan="rasio", sumber_prediksi=H3,
         catatan="claim_region_table.csv; layer chl_ratio_timur_barat"),
    dict(indikator="Ekman: indikator upwelling tepi paparan", prediksi_B1="Tepi paparan menunjukkan perubahan SST dan dinamika massa air yang konsisten dengan upwelling [prediksi no.2]",
         hasil_data=f"transpor Ekman Jun-Agu ke barat daya; tegak lurus isobath 200 m {mcross['timur']:.2f} m2/s ke laut dalam (Des-Feb {mcross['barat']:.2f}); "
                    f"menjauhi pantai selatan Papua {moff['timur']:.2f} m2/s (Des-Feb {moff['barat']:.2f}); SST tepi paparan turun {(r_edge.sst_DJF - r_edge.sst_JJA):.1f} degC; "
                    f"phi tepi paparan {r_edge.phi_DJF:.0f}->{r_edge.phi_JJA:.0f} J/m3",
         selisih="Sebagian sesuai: SST dan phi konsisten, tetapi Ekman lokal di tepi paparan lemah; pendinginan SST merata di semua zona",
         satuan="m2/s, degC, J/m3", sumber_prediksi=H3, catatan="ekman_seasonal_summary.csv; layer wE_timur, sst_timur, pea_timur"),
    dict(indikator="PEA: beda stratifikasi antar zona", prediksi_B1="PEA berbeda antara zona pencampuran pasut dan zona lebih berstratifikasi [prediksi no.4]",
         hasil_data=f"phi Jun-Agu: zona teraduk {r_mix.phi_JJA:.0f}, front {Ai.loc['Zona front pasut'].phi_JJA:.0f}, berlapis {r_strat.phi_JJA:.0f}, tepi paparan (222 m teratas) {r_edge.phi_JJA:.0f} J/m3",
         selisih="Sesuai", satuan="J/m3", sumber_prediksi=H3, catatan="pea_timeseries.csv; layer pea_timur"),
    dict(indikator="Klorofil: lebih dari satu mekanisme", prediksi_B1="Distribusi klorofil tidak dijelaskan satu mekanisme [prediksi no.5]",
         hasil_data=f"tingkat klorofil mengikuti h/U3 (rho {rho_hu3:.2f}); kenaikan relatif terbesar di tepi paparan ({r_edge.rasio_JJA_DJF:.1f}x) dan berhubungan antartahun dengan tau/SST; kenaikan absolut terbesar di zona front pasut",
         selisih="Sesuai", satuan="-", sumber_prediksi=H3, catatan="claim_spatial_corr.csv, claim_increase_share.csv"),
    dict(indikator="B1 tambahan: transpor Ekman musim timur", prediksi_B1=f"|M| = tau/(rho_w|f|) = {M_b1:.1f} m2/s (U10 {wspd:.1f} m/s rata-rata ERA5 Jun-Agu, f di 7,5 LS)",
         hasil_data=f"{M_dat:.1f} m2/s (rata-rata domain dari tau per jam)", selisih=f"{M_dat - M_b1:+.1f} m2/s (tau per jam memuat fluktuasi angin)",
         satuan="m2/s", sumber_prediksi=B1, catatan="ekman_seasonal_summary.csv"),
    dict(indikator="B1 tambahan: setup monsun Jun-Agu minus Des-Feb", prediksi_B1=f"{setup.loc['timur', 'setup_teori_JJA_minus_DJF_cm']:.1f} cm (tau L/(rho g h), L ~{setup.loc['timur', 'L_km']:.0f} km, h {setup.loc['timur', 'h_rata2_paparan_m']:.0f} m)",
         hasil_data=f"{setup.loc['timur', 'beda_sla_JJA_minus_DJF_cm']:.1f} cm (SLA kotak barat minus timur)",
         selisih=f"{setup.loc['timur', 'beda_sla_JJA_minus_DJF_cm'] - setup.loc['timur', 'setup_teori_JJA_minus_DJF_cm']:+.1f} cm; arah sesuai",
         satuan="cm", sumber_prediksi=B1, catatan="sla_setup.csv; abaikan Coriolis dan sirkulasi regional"),
    dict(indikator="B1 tambahan: angin tenggara +10%", prediksi_B1="tau dan M_Ekman naik ~21% (tau ~ U10^2)", hasil_data="lihat baris H8",
         selisih="-", satuan="%", sumber_prediksi=B1, catatan="h8_summary.csv"),
    dict(indikator="Stasiun: validasi TPXO di Saumlaki", prediksi_B1="Tidak ada prediksi di proposal H3",
         hasil_data=f"M2 {stn.loc['M2', 'amp_stasiun_m']:.3f} vs {stn.loc['M2', 'amp_tpxo_m']:.3f} m (beda fase {stn.loc['M2', 'selisih_fase_deg']:.1f} deg); "
                    f"K1 {stn.loc['K1', 'amp_stasiun_m']:.3f} vs {stn.loc['K1', 'amp_tpxo_m']:.3f} m (beda fase {stn.loc['K1', 'selisih_fase_deg']:.1f} deg)",
         selisih=f"amplitudo M2 {stn.loc['M2', 'selisih_amp_persen']:+.1f}%", satuan="m, deg", sumber_prediksi="-", catatan="station_harmonics_vs_tpxo.csv"),
])
pvr = C.PROC / "prediction_vs_result.csv"
old = pd.read_csv(pvr)
pref = ("Klorofil:", "Ekman:", "PEA:", "SLA:", "Stasiun:", "B1 tambahan:")
old = old[~old.indikator.astype(str).str.startswith(pref)]
pd.concat([old, new], ignore_index=True).to_csv(pvr, index=False)

pd.set_option("display.width", 250)
print(A.round(3).to_string()); print(B.round(3).to_string()); print(Cc.round(2).to_string())
print(D.round(2).to_string()); print(E[E.region == "Tepi paparan/laut dalam (>200 m)"].round(2).to_string())
print(V.to_string())

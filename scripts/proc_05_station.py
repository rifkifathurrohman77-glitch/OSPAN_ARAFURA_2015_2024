"""7.4 Stasiun pasut Saumlaki (UHSLC fast delivery, per jam): QC, harmonik (UTide, OLS; ketidakpastian = sd fit tahunan), validasi TPXO10,
residu, filter lolos-rendah Godin, spektrum Welch.

Saumlaki (7,98 LS; 131,29 BT) berada di luar domain 133-141 BT. Dipakai karena stasiun terdekat dengan data
per jam yang tersedia (Dobo/Merauke tidak tersedia); kartu kasus membolehkan stasiun terdekat dengan alasan.
Data: mm terhadap 'station zero'; 2022-2024 kosong; analisis harmonik memakai 2015-2020 (lengkap).
QC: nilai fisik di luar 0-4000 mm dibuang; spike = |residu fit pasut awal - median 25 jam| > 5 * MAD residu.
Keluaran: data/raw/tide_station.csv (datetime, sea_level [m]; turunan untuk app.py),
          data/processed/station_harmonics_vs_tpxo.csv, station_qc.csv, station_series_hourly_2019.csv,
          station_daily.csv (mentah, prediksi, residu, residu Godin; harian), station_spectrum.csv
"""
import sys

import numpy as np
import pandas as pd
import utide
from scipy import signal

import common as C

sys.path.insert(0, str(C.ROOT / "scripts"))
import tide_io  # noqa: E402

LAT0, LON0 = -7.981491, 131.29059
df = pd.read_csv(C.RAW / "tide_station_uhslc_saumlaki.csv.csv", skiprows=[1])
df["time"] = pd.to_datetime(df["time"]).dt.tz_localize(None)
s = df.set_index("time")["sea_level"].astype(float)
s = s.loc[C.T0:"2024-12-31 23:00"]
n_all = int(s.notna().sum())
s = s.where((s > 0) & (s < 4000))
n_phys = n_all - int(s.notna().sum())
# spike: fit pasut awal -> residu; spike bila |residu - median 25 jam| > 5 x MAD (robust) residu
_pre = s.loc["2015":"2020"].dropna() / 1000
_c0 = utide.solve(_pre.index.to_numpy(), _pre.values, lat=LAT0, method="ols", conf_int="none", verbose=False,
                  constit=["M2", "S2", "N2", "K2", "K1", "O1", "P1", "Q1", "SA", "SSA"])
_r0 = s / 1000 - pd.Series(utide.reconstruct(s.index.to_numpy(), _c0, verbose=False).h, index=s.index)
dev = (_r0 - _r0.rolling(25, center=True, min_periods=6).median()).abs()
spike = dev > 5 * 1.4826 * float(np.nanmedian(dev))
s = s.where(~spike)
qc = pd.DataFrame([dict(jam_total=len(s), jam_berisi_awal=n_all, dibuang_fisik=n_phys, dibuang_spike=int(spike.sum()),
                        jam_berisi_akhir=int(s.notna().sum()))])
yr = (s.groupby(s.index.year).count() / s.groupby(s.index.year).size()).rename("kelengkapan")
qc = pd.concat([qc, yr.to_frame().T.add_prefix("kelengkapan_")], axis=1)
qc.to_csv(C.PROC / "station_qc.csv", index=False)

# file untuk app.py (meter, datum station zero)
pd.DataFrame(dict(datetime=s.index.strftime("%Y-%m-%d %H:%M"), sea_level=(s / 1000).round(4).values)) \
  .dropna().to_csv(C.RAW / "tide_station.csv", index=False)

# ------------------------------------------------------------------ harmonik 2015-2020
fit = s.loc["2015":"2020"].dropna() / 1000
coef = utide.solve(fit.index.to_numpy(), fit.values, lat=LAT0, method="ols", conf_int="none", verbose=False)
# ketidakpastian: simpangan baku amplitudo dari fit tiap tahun 2015-2020 (6 fit)
yfit = {}
for y in range(2015, 2021):
    fy = fit.loc[str(y)]
    cy = utide.solve(fy.index.to_numpy(), fy.values, lat=LAT0, method="ols", conf_int="none", verbose=False)
    yfit[y] = dict(zip(cy.name, cy.A))
amp_sd = {k: np.std([yfit[y].get(k, np.nan) for y in yfit]) for k in coef.name}
pred = utide.reconstruct(s.index.to_numpy(), coef, verbose=False).h
pred = pd.Series(pred, index=s.index)
res = s / 1000 - pred

# TPXO10 di sel laut terdekat stasiun
lon, lat, hz, Z, Uc, Vc = tide_io.load(domain=False)
LO, LA = np.meshgrid(lon, lat)
amp_m2 = np.abs(Z[0])
ok = np.isfinite(amp_m2) & (amp_m2 > 0)
dd = np.where(ok, np.hypot((LO - LON0) * np.cos(np.deg2rad(LAT0)), LA - LAT0), np.inf)
j, i = np.unravel_index(np.argmin(dd), dd.shape)
rows = []
for k, c in enumerate(tide_io.CONS):
    if c.upper() not in coef.name:
        continue
    q = list(coef.name).index(c.upper())
    z = Z[k, j, i]
    a_t, g_t = abs(z), np.degrees(np.arctan2(-z.imag, z.real)) % 360
    dg = (coef.g[q] - g_t + 180) % 360 - 180
    rows.append(dict(konstituen=c.upper(), amp_stasiun_m=coef.A[q], amp_sd_antartahun_m=amp_sd[c.upper()], fase_stasiun_deg=coef.g[q],
                     amp_tpxo_m=a_t, fase_tpxo_deg=g_t, selisih_amp_m=coef.A[q] - a_t,
                     selisih_amp_persen=100 * (coef.A[q] - a_t) / a_t, selisih_fase_deg=dg,
                     tpxo_lon=float(lon[i]), tpxo_lat=float(lat[j]),
                     jarak_km=float(dd[j, i] * 111.0)))
hv = pd.DataFrame(rows)
hv.to_csv(C.PROC / "station_harmonics_vs_tpxo.csv", index=False)
top = pd.DataFrame(dict(konstituen=coef.name, amp_m=coef.A, fase_deg=coef.g, amp_sd_antartahun_m=[amp_sd[k] for k in coef.name]))
top.sort_values("amp_m", ascending=False).head(15).to_csv(C.PROC / "station_harmonics_top15.csv", index=False)

# ------------------------------------------------------------------ residu, Godin, harian
r = res.copy()
godin = r.rolling(24, center=True).mean().rolling(24, center=True).mean().rolling(25, center=True).mean()
daily = pd.DataFrame(dict(mentah_m=(s / 1000).resample("D").mean(), prediksi_m=pred.resample("D").mean(),
                          residu_m=r.resample("D").mean(), residu_godin_m=godin.resample("D").mean()))
daily.index.name = "date"
daily.round(4).to_csv(C.PROC / "station_daily.csv")
hr = pd.DataFrame(dict(mentah_m=s / 1000, prediksi_m=pred, residu_m=r, residu_godin_m=godin)).loc["2019-06-01":"2019-08-31"]
hr.index.name = "datetime"
hr.round(4).to_csv(C.PROC / "station_series_hourly_2019JJA.csv")

# ------------------------------------------------------------------ spektrum Welch (2015-2020, celah diisi interpolasi linear <= 6 jam)
x = (s.loc["2015":"2020"] / 1000).interpolate(limit=6)
x = x - x.mean()
seg = x.dropna()
fr, pxx = signal.welch(seg.values, fs=24.0, nperseg=24 * 60, detrend="linear")     # frekuensi siklus/hari
rr = r.loc["2015":"2020"].interpolate(limit=6).dropna()
fr2, pr = signal.welch(rr.values - rr.mean(), fs=24.0, nperseg=24 * 60, detrend="linear")
pd.DataFrame(dict(freq_cpd=fr, psd_mentah_m2_per_cpd=pxx, psd_residu_m2_per_cpd=pr)).to_csv(C.PROC / "station_spectrum.csv", index=False)

var_expl = 1 - np.nanvar(res.loc["2015":"2020"]) / np.nanvar(s.loc["2015":"2020"] / 1000)
print(qc.T.to_string())
print(hv.round(3).to_string())
print("varians dijelaskan pasut:", round(var_expl, 4), "; std residu (m):", round(float(np.nanstd(res)), 3))

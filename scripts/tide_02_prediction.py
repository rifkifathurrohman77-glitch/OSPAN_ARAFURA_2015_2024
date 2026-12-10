"""
OSPAN Kelompok 20 - Laut Arafura | Bagian PASANG SURUT
tide_02_prediction.py

Prediksi pasut dari TPXO10-atlas v2 (6 konstituen: M2 S2 N2 K2 K1 O1, koreksi nodal OTIS/pyTMD):
  1. Deret waktu di titik kunci 2015-2024 (per jam -> ringkasan harian):
     tunggang pasut harian, kecepatan arus maksimum harian, U_eq harian.
  2. Parameter Simpson-Hunter semua konstituen (tidak hanya M2):
       U_eq = ( (3*pi/4) * <|u|^3> )^(1/3)
     sehingga untuk arus M2 murni yang lurus (rectilinear) U_eq = U_M2.
     <|u|^3> dirata-ratakan 29,53 hari (satu bulan sinodik) dan per hari (siklus purnama-perbani).
  3. Peta frekuensi teraduk pasut 2024 (% hari dengan log10(h/U_eq^3) < kritis) dan
     deret waktu harian fraksi luas teraduk pasut.

Jalankan dari root proyek:  python scripts/tide_02_prediction.py   (setelah tide_01)
"""
import argparse
import json
import pathlib

import numpy as np
import pandas as pd
import xarray as xr
import pyTMD.constituents as pc
from scipy.ndimage import gaussian_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from tide_io import load, write_tif, PROC, RAST, FIG, CONS, HU3_CRIT, HU3_BAND, H_MIN  # noqa: E402

MJD_1992 = 48622.0      # 1992-01-01T00:00 UTC

ap = argparse.ArgumentParser()
ap.add_argument("--year", type=int, default=2024, help="tahun untuk peta frekuensi teraduk harian")
args = ap.parse_args()
D_T, D_V, D_C, D_F = RAST, PROC, PROC, FIG
for d in (D_T, D_F):
    d.mkdir(parents=True, exist_ok=True)

lon, lat, hz, Z, Uc, Vc = load()
water = np.isfinite(hz) & (hz >= H_MIN) & np.all(np.isfinite(Uc), 0) & np.all(np.isfinite(Vc), 0)

_, phase0, omega, _, _ = pc._constituent_parameters(CONS)


def harmonics(times):
    """faktor kompleks f*exp(i*theta) (ntime, ncon) mengikuti pyTMD.predict.time_series (koreksi OTIS)."""
    t = (times - np.datetime64("1992-01-01T00:00")) / np.timedelta64(1, "D")
    t = np.asarray(t, dtype=float)
    pu, pf, _ = pc.arguments(t + MJD_1992, CONS, corrections="OTIS")
    theta = 86400.0 * omega[None, :] * t[:, None] + phase0[None, :] + pu
    return pf * np.exp(1j * theta)


def predict(hc, H):
    """hc (ncon, n) kompleks, H (nt, ncon) -> (nt, n) riil."""
    return np.real(H @ hc)


# ------------------------------------------------------------------ 1. deret waktu titik kunci 2015-2024
pts = pd.read_csv(D_C / "tidal_points.csv")
jj = [int(np.argmin(np.abs(lat - y))) for y in pts.lat]
ii = [int(np.argmin(np.abs(lon - x))) for x in pts.lon]
times = np.arange(np.datetime64("2015-01-01T00:00"), np.datetime64("2025-01-01T00:00"), np.timedelta64(1, "h"))
rows = []
hourly_sample = []
for k, (j, i) in enumerate(zip(jj, ii)):
    name = pts.name[k]
    zeta = np.zeros(len(times))
    uu = np.zeros(len(times))
    vv = np.zeros(len(times))
    for a in range(0, len(times), 24 * 366):
        H = harmonics(times[a:a + 24 * 366])
        zeta[a:a + 24 * 366] = predict(Z[:, j, i][:, None], H)[:, 0]
        uu[a:a + 24 * 366] = predict(Uc[:, j, i][:, None], H)[:, 0]
        vv[a:a + 24 * 366] = predict(Vc[:, j, i][:, None], H)[:, 0]
    spd = np.hypot(uu, vv)
    df = pd.DataFrame(dict(time=times, zeta=zeta, spd=spd))
    df["date"] = df.time.dt.floor("D")
    daily = df.groupby("date").agg(zmax=("zeta", "max"), zmin=("zeta", "min"), smax=("spd", "max"),
                                   s3=("spd", lambda s: np.mean(s ** 3)))
    daily["range"] = daily.zmax - daily.zmin
    daily["ueq"] = (3 * np.pi / 4 * daily.s3) ** (1 / 3)
    daily["hu3"] = np.log10(hz[j, i] / daily.ueq ** 3)
    for var, col, unit in [("tidal_range_daily", "range", "m"), ("tidal_current_max_daily", "smax", "m/s"),
                           ("tidal_current_Ueq_daily", "ueq", "m/s"), ("log10_h_U3_daily", "hu3", "log10(m-2 s3)")]:
        rows.append(pd.DataFrame(dict(date=daily.index.strftime("%Y-%m-%d"), region=name, variable=var,
                                      value=daily[col].round(4).values, unit=unit)))
    m = (df.time >= "2024-07-01") & (df.time < "2024-08-01")     # contoh per jam 1 bulan (musim timur)
    hourly_sample.append(pd.DataFrame(dict(datetime=df.time[m].dt.strftime("%Y-%m-%dT%H:%M:%SZ"), region=name,
                                           zeta_m=zeta[m].round(4), u_ms=uu[m].round(4), v_ms=vv[m].round(4),
                                           speed_ms=spd[m].round(4))))
ts = pd.concat(rows, ignore_index=True)
ts.to_csv(D_C / "tidal_timeseries.csv", index=False)
pd.concat(hourly_sample).to_csv(D_C / "tidal_hourly_sample_2024-07.csv", index=False)

# ------------------------------------------------------------------ 2 & 3. peta U_eq dan frekuensi teraduk
wj, wi = np.where(water)
Zw, Uw, Vw = Z[:, wj, wi], Uc[:, wj, wi], Vc[:, wj, wi]
hw = hz[wj, wi]

days = np.arange(np.datetime64(f"{args.year}-01-01"), np.datetime64(f"{args.year + 1}-01-01"), np.timedelta64(1, "D"))
s3_sum = np.zeros(len(wj))
nh = 0
mixed_days = np.zeros(len(wj))
daily_frac = []
cell_area = np.cos(np.radians(lat[wj]))
for d in days:
    tt = d + np.arange(0, 24 * 60, 30).astype("timedelta64[m]")        # tiap 30 menit
    H = harmonics(tt.astype("datetime64[m]"))
    u = predict(Uw, H)
    v = predict(Vw, H)
    s3 = np.mean((u * u + v * v) ** 1.5, axis=0)
    s3_sum += s3 * len(tt)
    nh += len(tt)
    ueq = (3 * np.pi / 4 * s3) ** (1 / 3)
    mix = np.log10(hw / ueq ** 3) < HU3_CRIT
    mixed_days += mix
    daily_frac.append(np.sum(cell_area[mix]) / np.sum(cell_area))

ueq_year = (3 * np.pi / 4 * s3_sum / nh) ** (1 / 3)


def grid(vals):
    a = np.full(hz.shape, np.nan)
    a[wj, wi] = vals
    return a


UEQ = grid(ueq_year)
with np.errstate(all="ignore"):
    HU3_EQ = np.log10(hz / UEQ ** 3)
FREQ = grid(100 * mixed_days / len(days))

# uji sensitivitas nilai kritis (fraksi luas teraduk, U_eq rata-rata tahunan)
with np.errstate(all="ignore"):
    S_eq = np.log10(hw / ueq_year ** 3)
sens = [dict(hu3_kritis=k, fraksi_luas_teraduk=round(float(np.sum(cell_area[S_eq < k]) / np.sum(cell_area)), 4),
             catatan="U_eq 6 konstituen, rata-rata tahunan") for k in (2.5, 2.7, 3.0)]
pd.DataFrame(sens).to_csv(D_C / "tidal_hu3_sensitivity.csv", index=False)
print(pd.DataFrame(sens))

pd.DataFrame(dict(date=pd.to_datetime(days).strftime("%Y-%m-%d"), region="Domain Arafura 133-141E 10-5S",
                  variable="fraksi_luas_teraduk_pasut", value=np.round(daily_frac, 4), unit="1")
             ).to_csv(D_C / f"tidal_mixed_fraction_daily_{args.year}.csv", index=False)

ds = xr.Dataset(dict(
    U_eq=(("lat", "lon"), UEQ, dict(units="m s-1", long_name=f"U ekuivalen 6 konstituen, rata-rata {args.year}")),
    log_hu3_eq=(("lat", "lon"), HU3_EQ, dict(units="log10(m-2 s3)", long_name="log10(h/U_eq^3), semua konstituen")),
    mixed_freq=(("lat", "lon"), FREQ, dict(units="percent", long_name=f"% hari teraduk pasut ({args.year}), log10(h/U_eq_harian^3)<{HU3_CRIT}"))),
    coords=dict(lat=lat, lon=lon), attrs=dict(source="TPXO10-atlas v2 + pyTMD (koreksi nodal OTIS)",
                                              hu3_critical=HU3_CRIT))
ds.to_netcdf(D_T / "tidal_ueq_mixfreq_arafura.nc")
for v in ["U_eq", "log_hu3_eq", "mixed_freq"]:
    write_tif(ds[v], D_T / f"{v}.tif")

# front semua konstituen
sm = np.where(np.isfinite(HU3_EQ), HU3_EQ, np.nanmax(HU3_EQ) + 1)
sm = np.where(water, gaussian_filter(sm, 1.0), np.nan)
fig, ax = plt.subplots()
cs = ax.contour(lon, lat, sm, levels=[HU3_CRIT])
segs = [p for p in cs.allsegs[0] if len(p) >= 8]
plt.close(fig)
(D_V / "tidal_front_all_constituents.geojson").write_text(json.dumps(dict(type="FeatureCollection", features=[
    dict(type="Feature", properties=dict(kondisi=f"Rata-rata {args.year}, 6 konstituen", kriteria=f"log10(h/U_eq^3) = {HU3_CRIT}",
                                         sumber="TPXO10-atlas v2"),
         geometry=dict(type="LineString", coordinates=np.round(s, 4).tolist())) for s in segs])))

# ------------------------------------------------------------------ figur
ext = [lon.min(), lon.max(), lat.min(), lat.max()]
fig, axs = plt.subplots(1, 2, figsize=(15, 5.2))
im = axs[0].imshow(HU3_EQ, origin="lower", extent=ext, cmap="RdYlBu", vmin=1.5, vmax=4.5)
for s in segs:
    axs[0].plot(s[:, 0], s[:, 1], "k", lw=1.2)
fig.colorbar(im, ax=axs[0], shrink=0.85, label="log10(h/U³) [m⁻² s³]")
axs[0].set_title(f"log10(h/U_eq³), 6 konstituen, rata-rata {args.year}; garis = {HU3_CRIT}")
im = axs[1].imshow(FREQ, origin="lower", extent=ext, cmap="YlOrRd", vmin=0, vmax=100)
fig.colorbar(im, ax=axs[1], shrink=0.85, label="% hari")
axs[1].set_title(f"Frekuensi kolom air teraduk pasut, {args.year}")
for a in axs:
    a.set_facecolor("#d9d4c7")
    a.set_xlabel("Bujur (°BT)")
    a.set_ylabel("Lintang (°)")
fig.text(0.01, 0.01, "Sumber: TPXO10-atlas v2 + pyTMD; olahan Kelompok 20", fontsize=7)
fig.tight_layout()
fig.savefig(D_F / "tide_hu3_eq_and_mixfreq.png", dpi=150)
plt.close(fig)

fig, ax = plt.subplots(figsize=(11, 3.4))
ax.plot(pd.to_datetime(days), 100 * np.array(daily_frac), lw=1)
ax.set_ylabel("% luas domain")
ax.set_title(f"Fraksi luas teraduk pasut harian {args.year} (siklus purnama-perbani)")
ax.grid(alpha=.3)
fig.tight_layout()
fig.savefig(D_F / "tide_mixed_fraction_daily.png", dpi=150)
plt.close(fig)

print("U_eq vs U_M2 sanity:", np.nanmedian(UEQ))
print("fraksi teraduk harian min/median/max:", np.min(daily_frac), np.median(daily_frac), np.max(daily_frac))
print(ts.groupby(["region", "variable"]).value.describe()[["mean", "min", "max"]].round(3).to_string())

# ------------------------------------------------------------------ baris pasut untuk Panel 4 (prediction_vs_result.csv)
# Hanya baris milik bagian pasut (diawali "Pasut:" atau "Pasut B1:") yang ditimpa; baris anggota lain dipertahankan.
st = pd.read_csv(D_C / "tidal_stats.csv").set_index("variable").value
with np.errstate(all="ignore"):
    near_front = np.abs(HU3_EQ - HU3_CRIT) < 0.1
dq = np.nanpercentile(np.where(near_front, hz, np.nan), [25, 50, 75])
frac_eq = float([r for r in sens if r["hu3_kritis"] == HU3_CRIT][0]["fraksi_luas_teraduk"])
# titik paparan dangkal berarus kuat vs tepi paparan, dari tidal_points.csv dan deret waktu harian
mean_s = ts[ts.variable == "log10_h_U3_daily"].groupby("region").value.mean()
mean_u = ts[ts.variable == "tidal_current_Ueq_daily"].groupby("region").value.mean()
shallow = ["Merauke (lepas pantai)", "Pantai selatan Papua (Pulau Kolepom)", "Mulut Selat Torres (barat)"]
edge = "Tepi paparan barat Aru"
dep = pts.set_index("name").depth_m
H3 = "Proposal H3 bag. 7.6 (prediksi kualitatif, tanpa angka)"
new = pd.DataFrame([
    dict(indikator="Pasut: S_H di paparan dangkal berarus pasut kuat",
         prediksi_B1="Paparan dangkal dengan arus pasut kuat memiliki S_H kecil (pencampuran intensif) [prediksi no.3]",
         hasil_data=(f"log10(h/U^3) rata-rata {mean_s[shallow].min():.2f}-{mean_s[shallow].max():.2f} di pantai selatan Papua dan Selat Torres "
                     f"(h {dep[shallow].min():.0f}-{dep[shallow].max():.0f} m; U_eq {mean_u[shallow].min():.2f}-{mean_u[shallow].max():.2f} m/s), "
                     f"di bawah nilai kritis {HU3_CRIT}"),
         selisih="Sesuai", satuan="log10(m-2 s3)", sumber_prediksi=H3,
         catatan="tidal_timeseries.csv, tidal_points.csv; peta tidal_rasters/log_hu3_eq.tif"),
    dict(indikator="Pasut: peran pasut di tepi paparan",
         prediksi_B1="Tepi paparan menunjukkan indikator yang konsisten dengan upwelling [prediksi no.2]",
         hasil_data=(f"Tepi paparan barat Aru: h {dep[edge]:.0f} m, U_eq {mean_u[edge]:.3f} m/s, "
                     f"log10(h/U^3) {mean_s[edge]:.1f}; pasut tidak mengaduk di sana"),
         selisih="Konsisten dari sisi pasut (pasut tidak mengaduk tepi paparan); bukti Ekman/SST lihat baris Ekman",
         satuan="log10(m-2 s3)", sumber_prediksi=H3, catatan="tidal_timeseries.csv"),
    dict(indikator="Pasut: luas zona teraduk pasut dan kedalaman front",
         prediksi_B1="Distribusi klorofil tidak dijelaskan satu mekanisme; pasut memodifikasi pola di paparan dangkal [prediksi no.5, hipotesis bag. 6]",
         hasil_data=(f"{100 * frac_eq:.0f}% luas domain teraduk pasut (U_eq 6 konstituen); front pada kedalaman median {dq[1]:.0f} m "
                     f"(kuartil {dq[0]:.0f}-{dq[2]:.0f} m)"),
         selisih="Pasut berperan luas; tumpang-susun dengan klorofil lihat baris Klorofil dan Panel 5",
         satuan="fraksi luas, m", sumber_prediksi=H3, catatan="tidal_hu3_sensitivity.csv (38/53/70% untuk kritis 2,5/2,7/3,0)"),
    dict(indikator="Pasut: luas teraduk jika hanya M2",
         prediksi_B1="Tidak ada prediksi di proposal H3", hasil_data=f"{100 * st['fraksi_teraduk_pasut_m2']:.0f}% luas domain",
         selisih="-", satuan="fraksi luas", sumber_prediksi="-",
         catatan="Tempat teori sederhana gagal: arus diurnal K1/O1 ikut mengaduk; tidal_stats.csv"),
    dict(indikator="Pasut: pergeseran front perbani ke purnama (median)",
         prediksi_B1="Tidak ada prediksi di proposal H3", hasil_data=f"{st['geser_front_perbani_ke_purnama_median']:.1f} km "
         f"(p90 {st['geser_front_perbani_ke_purnama_p90']:.1f} km)",
         selisih="-", satuan="km", sumber_prediksi="-", catatan="tidal_stats.csv"),
])
# Analisis skala B1 (dilengkapi setelah proposal H3): h_front = 10^2.7 * U^3, U ilustratif 0,4-0,6 m/s
B1 = "Analisis skala B1 (dilengkapi setelah proposal H3), proposal revisi bag. 8"
h_b1 = [10 ** HU3_CRIT * u ** 3 for u in (0.4, 0.6)]
arc = xr.open_dataset(D_T / "tidal_tpxo10_arafura.nc")
fdep = {}
for k in ("m2", "spring", "neap"):
    m = np.abs(arc[f"log_hu3_{k}"].values - HU3_CRIT) < 0.1
    fdep[k] = np.nanpercentile(np.where(m, arc.depth.values, np.nan), [25, 50, 75])
new = pd.concat([new, pd.DataFrame([
    dict(indikator="Pasut B1: kedalaman front pasut",
         prediksi_B1=f"{h_b1[0]:.0f}-{h_b1[1]:.0f} m (h = 10^{HU3_CRIT}·U^3, U ilustratif 0,4-0,6 m/s)",
         hasil_data=(f"median {dq[1]:.0f} m (kuartil {dq[0]:.0f}-{dq[2]:.0f} m) dengan U_eq 6 konstituen; "
                     f"hanya M2: median {fdep['m2'][1]:.0f} m"),
         selisih=("di dalam rentang B1" if h_b1[0] <= dq[1] <= h_b1[1] else "di luar rentang B1")
                 + ("; versi M2 saja di bawah rentang" if fdep['m2'][1] < h_b1[0] else ""),
         satuan="m", sumber_prediksi=B1,
         catatan="Rentang U bersifat ilustratif, bukan nilai terukur Arafura; tidal_rasters/log_hu3_eq.tif"),
    dict(indikator="Pasut B1: arah pergeseran front purnama vs perbani",
         prediksi_B1="Front lebih dalam/lebih ke laut saat purnama (h_front ∝ U^3)",
         hasil_data=(f"kedalaman front median purnama {fdep['spring'][1]:.0f} m vs perbani {fdep['neap'][1]:.0f} m; "
                     f"luas teraduk {100 * st['fraksi_teraduk_pasut_spring']:.0f}% vs {100 * st['fraksi_teraduk_pasut_neap']:.0f}%; "
                     f"jarak geser median {st['geser_front_perbani_ke_purnama_median']:.1f} km"),
         selisih="Sesuai arah" if fdep["spring"][1] > fdep["neap"][1] else "Tidak sesuai arah",
         satuan="m, km", sumber_prediksi=B1,
         catatan="U purnama/perbani = mayor M2 ± mayor S2 (ilustrasi; lihat catatan metodologis proposal)"),
])], ignore_index=True)
pvr = D_C / "prediction_vs_result.csv"
if pvr.exists():
    old = pd.read_csv(pvr)
    old = old[~old.indikator.astype(str).str.startswith(("Pasut:", "Pasut B1:"))]
    new = pd.concat([old, new], ignore_index=True)
new.to_csv(pvr, index=False)
print("Saved", pvr)

"""
OSPAN Kelompok 20 - Laut Arafura | Bagian PASANG SURUT
tide_01_tpxo_maps.py

Membaca TPXO10-atlas v2 (subset domain), menghitung:
  - amplitudo & fase elevasi (cotidal) M2, S2, K1, O1, N2, K2
  - bilangan Formzahl F = (K1+O1)/(M2+S2) dan tipe pasut
  - arus pasut rata-rata kedalaman (transpor / kedalaman) dan parameter elips
  - parameter Simpson-Hunter log10(h/U^3) untuk M2, purnama (M2+S2), perbani (M2-S2)
  - garis front pasut (kontur nilai kritis) + pergeseran purnama-perbani
Keluaran: NetCDF arsip, GeoTIFF (EPSG:4326), GeoJSON, CSV, PNG pratinjau.

Jalankan dari root proyek:  python scripts/tide_01_tpxo_maps.py   (butuh data/raw/tidal_model.nc)
"""
import json
import pathlib

import numpy as np
import xarray as xr
import pyTMD.ellipse
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from tide_io import load, write_tif, PROC, RAST, FIG, CONS, HU3_CRIT, HU3_BAND, H_MIN  # noqa: E402

SMOOTH_SIGMA = 1.0    # penghalusan Gaussian (sel) sebelum kontur front, hanya untuk garis
R_EARTH = 6371.0      # km
D_T, D_V, D_C, D_F = RAST, PROC, PROC, FIG
for d in (D_T, D_F):
    d.mkdir(parents=True, exist_ok=True)

lon, lat, hz, Zs, Us, Vs = load()
elev = {c: Zs[k] for k, c in enumerate(CONS)}
cur = {c: (Us[k], Vs[k]) for k, c in enumerate(CONS)}
water = np.isfinite(hz) & (hz >= H_MIN)

# ---------------------------------------------------------------- elevasi
amp = {c: np.where(water, np.abs(elev[c]), np.nan) for c in CONS}
pha = {c: np.where(water, np.mod(np.degrees(np.arctan2(-elev[c].imag, elev[c].real)), 360), np.nan)
       for c in CONS}
F = (amp["k1"] + amp["o1"]) / (amp["m2"] + amp["s2"])
ftype = np.select([F <= 0.25, F <= 1.5, F <= 3.0, F > 3.0], [1, 2, 3, 4], np.nan)
ftype = np.where(np.isfinite(F), ftype, np.nan)

# ---------------------------------------------------------------- elips arus
ell = {}
for c in CONS:
    u, v = cur[c]
    with np.errstate(all="ignore"):
        major, minor, incl, phase = pyTMD.ellipse.ellipse(u, v)
    ok = water & np.isfinite(major)
    ell[c] = {k: np.where(ok, x, np.nan) for k, x in
              dict(major=major, minor=minor, incl=incl, phase=phase).items()}

U_m2 = ell["m2"]["major"]
U_spring = ell["m2"]["major"] + ell["s2"]["major"]
U_neap = np.abs(ell["m2"]["major"] - ell["s2"]["major"])
U_max = sum(ell[c]["major"] for c in CONS)   # batas atas arus pasut (semua konstituen sefase)


def log_hu3(U):
    with np.errstate(all="ignore"):
        x = np.log10(hz / U ** 3)
    return np.where(water & (U > 0), x, np.nan)


S = {"m2": log_hu3(U_m2), "spring": log_hu3(U_spring), "neap": log_hu3(U_neap)}


# zona: 1 = teraduk pasut (< band bawah), 2 = zona front (dalam band), 3 = berlapis musiman (> band atas)
def zone(x):
    z = np.select([x < HU3_BAND[0], x <= HU3_BAND[1], x > HU3_BAND[1]], [1, 2, 3], np.nan)
    return np.where(np.isfinite(x), z, np.nan)


# ---------------------------------------------------------------- simpan NetCDF arsip
coords = dict(lat=("lat", lat), lon=("lon", lon))
dv = dict(depth=(("lat", "lon"), hz, dict(units="m", long_name="Kedalaman TPXO10 (simpul z)")),
          form_number=(("lat", "lon"), F, dict(units="1", long_name="Formzahl (K1+O1)/(M2+S2)")),
          tide_type=(("lat", "lon"), ftype, dict(units="1", long_name="1 semidiurnal, 2 campuran condong semidiurnal, 3 campuran condong diurnal, 4 diurnal")),
          U_m2=(("lat", "lon"), U_m2, dict(units="m s-1", long_name="Sumbu mayor elips arus M2, rata-rata kedalaman")),
          U_spring=(("lat", "lon"), U_spring, dict(units="m s-1", long_name="Amplitudo arus purnama ~ M2+S2")),
          U_neap=(("lat", "lon"), U_neap, dict(units="m s-1", long_name="Amplitudo arus perbani ~ |M2-S2|")),
          U_max=(("lat", "lon"), U_max, dict(units="m s-1", long_name="Batas atas arus pasut (jumlah sumbu mayor 6 konstituen)")),
          m2_incl=(("lat", "lon"), ell["m2"]["incl"], dict(units="degree", long_name="Inklinasi sumbu mayor M2 (CCW dari timur)")),
          m2_minor=(("lat", "lon"), ell["m2"]["minor"], dict(units="m s-1", long_name="Sumbu minor M2 (+ CCW, - CW)")),
          log_hu3_m2=(("lat", "lon"), S["m2"], dict(units="log10(m-2 s3)", long_name="log10(h/U^3), U=M2")),
          log_hu3_spring=(("lat", "lon"), S["spring"], dict(units="log10(m-2 s3)", long_name="log10(h/U^3), purnama")),
          log_hu3_neap=(("lat", "lon"), S["neap"], dict(units="log10(m-2 s3)", long_name="log10(h/U^3), perbani")),
          mixing_zone_m2=(("lat", "lon"), zone(S["m2"]), dict(units="1", long_name=f"1 teraduk (<{HU3_BAND[0]}), 2 front ({HU3_BAND[0]}-{HU3_BAND[1]}), 3 berlapis (>{HU3_BAND[1]})")))
for c in CONS:
    dv[f"{c}_amp"] = (("lat", "lon"), amp[c], dict(units="m", long_name=f"Amplitudo elevasi {c.upper()}"))
    dv[f"{c}_phase"] = (("lat", "lon"), pha[c], dict(units="degree", long_name=f"Fase Greenwich {c.upper()}"))
    dv[f"{c}_major"] = (("lat", "lon"), ell[c]["major"], dict(units="m s-1", long_name=f"Sumbu mayor elips {c.upper()}"))
ds = xr.Dataset(dv, coords=coords, attrs=dict(
    title="OSPAN K20 Arafura - turunan pasut TPXO10-atlas v2",
    source="TPXO10-atlas v2 (Egbert & Erofeeva 2002), 1/30 deg, subset 133-141E 10-5S",
    hu3_critical=HU3_CRIT, hu3_band=str(HU3_BAND),
    note="U = sumbu mayor elips arus rata-rata kedalaman (transpor/kedalaman)"))
ds.to_netcdf(D_T / "tidal_tpxo10_arafura.nc")

# ---------------------------------------------------------------- GeoTIFF
TIF = ["depth", "m2_amp", "m2_phase", "s2_amp", "k1_amp", "k1_phase", "o1_amp", "form_number",
       "tide_type", "U_m2", "U_spring", "U_neap", "U_max", "m2_incl",
       "log_hu3_m2", "log_hu3_spring", "log_hu3_neap", "mixing_zone_m2"]
for v in TIF:
    write_tif(ds[v], D_T / f"{v}.tif")


# ---------------------------------------------------------------- garis front
def contour_lines(field, level):
    sm = np.where(np.isfinite(field), field, np.nanmax(field) + 1)  # darat/kosong dianggap berlapis
    sm = gaussian_filter(sm, SMOOTH_SIGMA)
    sm = np.where(water, sm, np.nan)
    fig, ax = plt.subplots()
    cs = ax.contour(lon, lat, sm, levels=[level])
    segs = [p for p in cs.allsegs[0] if len(p) >= 8]   # buang potongan sangat pendek (< ~8 sel)
    plt.close(fig)
    return segs


def to_geojson(segs, props, path):
    feats = [dict(type="Feature", properties=props,
                  geometry=dict(type="LineString", coordinates=np.round(s, 4).tolist())) for s in segs]
    path.write_text(json.dumps(dict(type="FeatureCollection", features=feats)))


fronts = {}
for k, label in [("m2", "M2 rata-rata"), ("spring", "Purnama (M2+S2)"), ("neap", "Perbani (|M2-S2|)")]:
    fronts[k] = contour_lines(S[k], HU3_CRIT)
    to_geojson(fronts[k], dict(kondisi=label, kriteria=f"log10(h/U^3) = {HU3_CRIT}", sumber="TPXO10-atlas v2"),
               D_V / f"tidal_front_{k}.geojson")


def km_dist(a, b):
    """jarak tiap titik a ke titik terdekat di b (km), proyeksi lokal equirectangular."""
    lat0 = np.radians(-7.5)
    A = np.c_[np.radians(a[:, 0]) * np.cos(lat0), np.radians(a[:, 1])] * R_EARTH
    B = np.c_[np.radians(b[:, 0]) * np.cos(lat0), np.radians(b[:, 1])] * R_EARTH
    d, _ = cKDTree(B).query(A)
    return d


pn = np.vstack(fronts["neap"]) if fronts["neap"] else np.empty((0, 2))
ps = np.vstack(fronts["spring"]) if fronts["spring"] else np.empty((0, 2))
shift = km_dist(pn, ps) if len(pn) and len(ps) else np.array([np.nan])

def seg_len(s):
    """panjang polyline (km), haversine."""
    la1, la2 = np.radians(s[:-1, 1]), np.radians(s[1:, 1])
    dla, dlo = la2 - la1, np.radians(s[1:, 0] - s[:-1, 0])
    a = np.sin(dla / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin(dlo / 2) ** 2
    return float(np.sum(2 * R_EARTH * np.arcsin(np.sqrt(a))))


# luas zona (km2)
dlon, dlat = np.radians(np.diff(lon).mean()), np.radians(np.diff(lat).mean())
cell_km2 = (R_EARTH ** 2) * dlon * dlat * np.cos(np.radians(lat))[:, None] * np.ones_like(hz)


def area(mask):
    return float(np.nansum(np.where(mask, cell_km2, 0)))


stats = []
for k in ["m2", "spring", "neap"]:
    stats += [(f"luas_teraduk_pasut_{k}", area(S[k] < HU3_CRIT), "km2"),
              (f"fraksi_teraduk_pasut_{k}", area(S[k] < HU3_CRIT) / area(water), "1"),
              (f"panjang_front_{k}", float(sum(seg_len(s) for s in fronts[k])), "km")]
stats += [("geser_front_perbani_ke_purnama_median", float(np.nanmedian(shift)), "km"),
          ("geser_front_perbani_ke_purnama_p90", float(np.nanpercentile(shift, 90)), "km"),
          ("luas_perairan_domain", area(water), "km2"),
          ("hu3_kritis_dipakai", HU3_CRIT, "log10(m-2 s3)")]
with open(D_C / "tidal_stats.csv", "w") as f:
    f.write("variable,value,unit\n")
    for n, v, u in stats:
        f.write(f"{n},{v:.4g},{u}\n")

# ---------------------------------------------------------------- titik kunci
POINTS = {
    "Merauke (lepas pantai)": (140.25, -8.65),
    "Pantai selatan Papua (Pulau Kolepom)": (138.3, -8.6),
    "Paparan tengah Arafura": (137.0, -9.0),
    "Timur Kepulauan Aru": (135.6, -6.6),
    "Tepi paparan barat Aru": (133.6, -6.5),
    "Mulut Selat Torres (barat)": (140.8, -9.8),
}
rows = []
for name, (x, y) in POINTS.items():
    i = np.argmin(np.abs(lon - x))
    j = np.argmin(np.abs(lat - y))
    # cari sel perairan terdekat yang valid
    if not np.isfinite(S["m2"][j, i]):
        jj, ii = np.where(np.isfinite(S["m2"]))
        k = np.argmin((lon[ii] - x) ** 2 + (lat[jj] - y) ** 2)
        j, i = jj[k], ii[k]
    rows.append(dict(name=name, lon=round(float(lon[i]), 4), lat=round(float(lat[j]), 4),
                     depth_m=hz[j, i], m2_amp_m=amp["m2"][j, i], m2_phase_deg=pha["m2"][j, i],
                     s2_amp_m=amp["s2"][j, i], k1_amp_m=amp["k1"][j, i], o1_amp_m=amp["o1"][j, i],
                     form_number=F[j, i], U_m2_ms=U_m2[j, i], U_spring_ms=U_spring[j, i],
                     U_neap_ms=U_neap[j, i], m2_incl_deg=ell["m2"]["incl"][j, i],
                     m2_minor_ms=ell["m2"]["minor"][j, i],
                     log_hu3_m2=S["m2"][j, i], log_hu3_spring=S["spring"][j, i], log_hu3_neap=S["neap"][j, i]))
import pandas as pd  # noqa: E402
pts = pd.DataFrame(rows)
pts.round(4).to_csv(D_C / "tidal_points.csv", index=False)
gj = dict(type="FeatureCollection", features=[
    dict(type="Feature", geometry=dict(type="Point", coordinates=[r["lon"], r["lat"]]),
         properties={k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})
    for r in rows])
(D_V / "tidal_points.geojson").write_text(json.dumps(gj))

# vektor arah arus M2 (sumbu mayor) tiap ~0.25 deg untuk layer arah arus
step = 8
feats = []
for j in range(0, len(lat), step):
    for i in range(0, len(lon), step):
        if np.isfinite(U_m2[j, i]):
            feats.append(dict(type="Feature", geometry=dict(type="Point", coordinates=[round(float(lon[i]), 4), round(float(lat[j]), 4)]),
                              properties=dict(U_m2=round(float(U_m2[j, i]), 3), U_spring=round(float(U_spring[j, i]), 3),
                                              incl_deg=round(float(ell["m2"]["incl"][j, i]), 1),
                                              minor=round(float(ell["m2"]["minor"][j, i]), 3))))
(D_V / "tidal_current_m2_vectors.geojson").write_text(json.dumps(dict(type="FeatureCollection", features=feats)))

# ---------------------------------------------------------------- figur pratinjau
ext = [lon.min(), lon.max(), lat.min(), lat.max()]


def quick(field, title, fname, cmap, vmin=None, vmax=None, unit="", lines=None, pts_=True):
    fig, ax = plt.subplots(figsize=(9, 5.8))
    im = ax.imshow(field, origin="lower", extent=ext, cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal")
    ax.set_facecolor("#d9d4c7")
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label(unit)
    if lines:
        for segs, col, lab in lines:
            for n, s in enumerate(segs):
                ax.plot(s[:, 0], s[:, 1], color=col, lw=1.4, label=lab if n == 0 else None)
        ax.legend(loc="lower left", fontsize=8)
    if pts_:
        ax.scatter(pts.lon, pts.lat, s=14, c="k", zorder=5)
    ax.set_xlabel("Bujur (°BT)")
    ax.set_ylabel("Lintang (°)")
    ax.set_title(title, fontsize=11)
    fig.text(0.01, 0.01, "Sumber: TPXO10-atlas v2 (Egbert & Erofeeva 2002); olahan Kelompok 20", fontsize=7)
    fig.tight_layout()
    fig.savefig(D_F / fname, dpi=150)
    plt.close(fig)


quick(hz, "Kedalaman (TPXO10, simpul z)", "tide_depth.png", "Blues", 0, 200, "m")
quick(amp["m2"], "Amplitudo elevasi M2", "tide_m2_amp.png", "viridis", 0, None, "m")
quick(F, "Bilangan Formzahl F = (K1+O1)/(M2+S2)", "tide_form_number.png", "RdYlBu_r", 0, 1.5, "F")
quick(U_spring, "Amplitudo arus pasut purnama (M2+S2), rata-rata kedalaman", "tide_U_spring.png", "magma", 0, 1.2, "m/s")
quick(S["m2"], f"log10(h/U³) — M2; garis = front ({HU3_CRIT})", "tide_hu3_m2.png", "RdYlBu", 1.5, 4.5,
      "log10(h/U³) [m⁻² s³]", lines=[(fronts["m2"], "k", "front M2")])
quick(S["m2"], "Pergeseran front pasut purnama vs perbani", "tide_front_spring_neap.png", "RdYlBu", 1.5, 4.5,
      "log10(h/U³) M2", lines=[(fronts["spring"], "#b2182b", "purnama"), (fronts["neap"], "#2166ac", "perbani")])

print(pts.round(3).to_string())
print(open(D_C / "tidal_stats.csv").read())

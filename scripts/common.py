"""Fungsi bersama untuk skrip pengolahan Kelompok 20 (Laut Arafura).

- Konstanta domain, periode, musim.
- Masker region (zona pasut dari log_hu3_eq.tif + kedalaman GEBCO), di-regrid nearest neighbour ke grid dataset.
- Penulis GeoTIFF (EPSG:4326, utara->selatan, nodata NaN) dan deret waktu long format.
Jalankan semua skrip dari root proyek: python scripts/<nama>.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
PROC = ROOT / "data/processed"
RAST = PROC / "rasters"
FIGS = ROOT / "outputs"
for d in (PROC, RAST):
    d.mkdir(parents=True, exist_ok=True)

LON = (133.0, 141.0)
LAT = (-10.0, -5.0)
T0, T1 = "2015-01-01", "2024-12-31"          # periode analisis; data mentah sampai 2025 dipotong di sini
HU3_LO, HU3_CRIT, HU3_HI = 2.5, 2.7, 3.0
SHELF_EDGE_M = 200.0

# Musim (kesepakatan kelompok)
SEASONS = {"barat": [12, 1, 2], "peralihan1": [3, 4, 5], "timur": [6, 7, 8], "peralihan2": [9, 10, 11]}
SEASON_LABEL = {"barat": "Musim barat (Des–Feb)", "peralihan1": "Peralihan I (Mar–Mei)",
                "timur": "Musim timur (Jun–Agu)", "peralihan2": "Peralihan II (Sep–Nov)"}
MONTH2SEASON = {m: s for s, ms in SEASONS.items() for m in ms}

REGIONS = ["Domain Arafura", "Zona teraduk pasut", "Zona front pasut",
           "Zona berlapis (paparan)", "Tepi paparan/laut dalam (>200 m)"]

# Tahun skenario H8 (aturan: 3 tertinggi / 3 terendah dari ONI+DMI Jun-Agu; dihitung ulang di h8_scenario.py)
H8_WARM = [2015, 2019, 2023]
H8_COLD = [2016, 2021, 2022]


# ------------------------------------------------------------------ grid referensi
def _gebco():
    ds = xr.open_dataset(RAW / "batimetri.nc")
    depth = (-ds["elevation"]).astype("float32")           # positif ke bawah; darat negatif
    return depth


def _hu3():
    import rioxarray  # noqa: F401
    da = rioxarray.open_rasterio(PROC / "tidal_rasters/log_hu3_eq.tif").squeeze(drop=True)
    return da.rename({"x": "lon", "y": "lat"}).sortby("lat")


def nearest(src: xr.DataArray, lon, lat):
    """Sampel nearest neighbour src(lat, lon) ke vektor lon, lat (1D)."""
    return src.sel(lon=xr.DataArray(np.asarray(lon), dims="lon"),
                   lat=xr.DataArray(np.asarray(lat), dims="lat"), method="nearest").values


def depth_on(lon, lat, coarse=False):
    """Kedalaman GEBCO (m, positif) di grid (lat, lon). coarse=True: rata-rata blok GEBCO di sekitar tiap sel."""
    g = _gebco()
    if not coarse:
        return nearest(g, lon, lat)
    dl = abs(float(np.diff(lon[:2])[0])) / 2
    out = np.full((len(lat), len(lon)), np.nan, dtype="float32")
    for j, la in enumerate(lat):
        sub = g.sel(lat=slice(la - dl, la + dl))
        for i, lo in enumerate(lon):
            b = sub.sel(lon=slice(lo - dl, lo + dl)).values
            sea = b[b > 0]
            out[j, i] = sea.mean() if sea.size > 0.5 * b.size else np.nan
    return out


def region_masks(lon, lat):
    """dict nama region -> bool array (lat, lon) di grid dataset."""
    lon, lat = np.asarray(lon), np.asarray(lat)
    h = depth_on(lon, lat)
    s = nearest(_hu3(), lon, lat)
    sea = h > 0
    shelf = sea & (h < SHELF_EDGE_M)
    m = {
        "Domain Arafura": sea,
        "Zona teraduk pasut": shelf & (s < HU3_LO),
        "Zona front pasut": shelf & (s >= HU3_LO) & (s <= HU3_HI),
        "Zona berlapis (paparan)": shelf & (s > HU3_HI),
        "Tepi paparan/laut dalam (>200 m)": sea & (h >= SHELF_EDGE_M),
    }
    return m


def region_mean(da: xr.DataArray, masks, latname="lat"):
    """Rata-rata berbobot cos(lat) per region. da (time, lat, lon) -> DataFrame (time x region)."""
    w = np.cos(np.deg2rad(da[latname])).broadcast_like(da.isel(time=0))
    out = {}
    for r, m in masks.items():
        mm = xr.DataArray(m, dims=da.isel(time=0).dims, coords=da.isel(time=0).coords)
        ww = w.where(mm)
        out[r] = (da * ww).sum(da.isel(time=0).dims) / ww.where(da.notnull()).sum(da.isel(time=0).dims)
    return pd.DataFrame({r: v.to_series() for r, v in out.items()})


def to_long(df: pd.DataFrame, variable: str, unit: str):
    """DataFrame (index waktu, kolom region) -> long date,region,variable,value,unit."""
    d = df.copy()
    d.index = pd.to_datetime(d.index).strftime("%Y-%m-%d")
    d = d.rename_axis("date").reset_index().melt(id_vars="date", var_name="region", value_name="value")
    d["variable"] = variable
    d["unit"] = unit
    return d[["date", "region", "variable", "value", "unit"]]


def write_tif(da: xr.DataArray, name: str, attrs=None):
    """Simpan 2D (lat, lon) ke data/processed/rasters/<name>.tif."""
    import rioxarray  # noqa: F401
    da = da.astype("float32").sortby("lat", ascending=False)
    da = da.rio.set_spatial_dims(x_dim="lon", y_dim="lat").rio.write_crs("EPSG:4326").rio.write_nodata(np.nan)
    if attrs:
        da.attrs.update({k: str(v) for k, v in attrs.items()})
    da.rio.to_raster(RAST / f"{name}.tif", compress="deflate")


def std_coords(ds):
    ren = {k: v for k, v in {"latitude": "lat", "longitude": "lon", "valid_time": "time"}.items() if k in ds.dims or k in ds.coords}
    ds = ds.rename(ren)
    return ds.sortby("lat")


def seasonal_clim(monthly: xr.DataArray):
    """Klimatologi musiman dari data bulanan (rata-rata semua bulan musim itu, 2015-2024)."""
    s = monthly["time"].dt.month.to_index().map(MONTH2SEASON)
    return monthly.assign_coords(season=("time", np.asarray(s))).groupby("season").mean("time")


def km_xy(lon, lat, lat0=-7.5):
    """Proyeksi equirectangular sederhana ke km (untuk jarak)."""
    return np.asarray(lon) * 111.32 * np.cos(np.deg2rad(lat0)), np.asarray(lat) * 110.57


def front_points(name="tidal_front_all_constituents.geojson"):
    import json
    gj = json.load(open(PROC / name))
    pts = []
    for f in gj["features"]:
        g = f["geometry"]
        lines = g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]
        for ln in lines:
            pts.extend(ln)
    return np.array(pts)

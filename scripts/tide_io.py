"""Pembaca bersama data/raw/tidal_model.nc untuk skrip pasut (tide_01, tide_02)."""
from pathlib import Path

import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/tidal_model.nc"
PROC = ROOT / "data/processed"
RAST = PROC / "tidal_rasters"
FIG = ROOT / "outputs/figures_pasut"
DOMAIN = dict(lon=(133.0, 141.0), lat=(-10.0, -5.0))
CONS = ["m2", "s2", "n2", "k2", "k1", "o1"]
H_MIN = 2.0          # sel lebih dangkal dibuang
HU3_CRIT = 2.7       # log10(h/U^3) kritis, SI; uji sensitivitas 2,5-3,0
HU3_BAND = (2.5, 3.0)


def load(domain=True):
    """Kembalikan lon, lat (1D simpul z), hz (ny,nx) [m], Z (ncon,ny,nx) elevasi kompleks [m],
    Uc, Vc (ncon,ny,nx) arus rata-rata kedalaman kompleks [m/s] di simpul z."""
    if not RAW.exists():
        raise SystemExit(f"{RAW} belum ada. Jalankan scripts/tide_00_prepare_tidal_model.py dulu.")
    ds = xr.open_dataset(RAW, decode_times=False)
    lon, lat = ds.lon_z.values, ds.lat_z.values
    hz = ds.hz.values.T.astype(float)
    hz[hz <= 0] = np.nan
    Z, Uc, Vc = [], [], []
    for c in CONS:
        Z.append((ds[f"hRe_{c}"].values + 1j * ds[f"hIm_{c}"].values).T / 1000.0)   # mm -> m
        U = (ds[f"uRe_{c}"].values + 1j * ds[f"uIm_{c}"].values).T / 1e4            # cm2/s -> m2/s
        V = (ds[f"vRe_{c}"].values + 1j * ds[f"vIm_{c}"].values).T / 1e4
        U[U == 0] = np.nan
        V[V == 0] = np.nan
        Uz = np.full_like(U, np.nan)
        Vz = np.full_like(V, np.nan)
        Uz[:, :-1] = 0.5 * (U[:, :-1] + U[:, 1:])     # u_i berada di sisi barat sel z_i
        Vz[:-1, :] = 0.5 * (V[:-1, :] + V[1:, :])     # v_j berada di sisi selatan sel z_j
        Uc.append(Uz / hz)
        Vc.append(Vz / hz)
    Z, Uc, Vc = np.stack(Z), np.stack(Uc), np.stack(Vc)
    if domain:
        ix = np.where((lon >= DOMAIN["lon"][0] - 1e-6) & (lon <= DOMAIN["lon"][1] + 1e-6))[0]
        iy = np.where((lat >= DOMAIN["lat"][0] - 1e-6) & (lat <= DOMAIN["lat"][1] + 1e-6))[0]
        sl = (slice(None), slice(iy[0], iy[-1] + 1), slice(ix[0], ix[-1] + 1))
        lon, lat, hz = lon[ix], lat[iy], hz[sl[1:]]
        Z, Uc, Vc = Z[sl], Uc[sl], Vc[sl]
    return lon, lat, hz, Z, Uc, Vc


def write_tif(da, path):
    import rioxarray  # noqa: F401
    da = da.astype("float32").sortby("lat", ascending=False)
    da = da.rio.set_spatial_dims(x_dim="lon", y_dim="lat").rio.write_crs("EPSG:4326").rio.write_nodata(np.nan)
    da.rio.to_raster(path, compress="deflate")

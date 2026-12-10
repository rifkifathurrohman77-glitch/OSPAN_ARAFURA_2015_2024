"""
Menyusun data/raw/tidal_model.nc (D2) dari subset TPXO10-atlas v2.

Masukan : folder hasil subset_tpxo.py berisi grid_tpxo10atlas_v2.nc, h_<con>_tpxo10_atlas_30_v2.nc,
          u_<con>_tpxo10_atlas_30_v2.nc (domain 129,5-142,5 BT; 12,5-2,5 LS)
Keluaran: data/raw/tidal_model.nc  -- satu file, variabel asli TPXO tidak diubah (hanya digabung)

Pemetaan nama variabel (dicatat sesuai aturan proyek):
  grid: lon_z lat_z lon_u lat_u lon_v lat_v hz hu hv  -> nama sama
  h_<con>: hRe hIm [mm]                                -> hRe_<con>, hIm_<con>
  u_<con>: uRe uIm vRe vIm [cm2/s, transpor]           -> uRe_<con>, uIm_<con>, vRe_<con>, vIm_<con>

Jalankan:  python scripts/tide_00_prepare_tidal_model.py --tpxo ../../data_raw/tpxo10
"""
import argparse
import datetime as dt
from pathlib import Path

import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
CONS = ["m2", "s2", "n2", "k2", "k1", "o1"]

ap = argparse.ArgumentParser()
ap.add_argument("--tpxo", required=True, help="folder subset TPXO10-atlas v2")
args = ap.parse_args()
src = Path(args.tpxo)

g = xr.open_dataset(src / "grid_tpxo10atlas_v2.nc", decode_times=False)
out = g[["lon_z", "lat_z", "lon_u", "lat_u", "lon_v", "lat_v", "hz", "hu", "hv"]].load()
for c in CONS:
    h = xr.open_dataset(src / f"h_{c}_tpxo10_atlas_30_v2.nc", decode_times=False)
    u = xr.open_dataset(src / f"u_{c}_tpxo10_atlas_30_v2.nc", decode_times=False)
    for v in ["hRe", "hIm"]:
        out[f"{v}_{c}"] = h[v].load()
    for v in ["uRe", "uIm", "vRe", "vIm"]:
        out[f"{v}_{c}"] = u[v].load()
out.attrs = dict(
    title="TPXO10-atlas v2, subset domain Arafura (D2)",
    source="TPXO10-atlas v2 netCDF 1/30 deg (Egbert & Erofeeva 2002, https://www.tpxo.net)",
    constituents=" ".join(CONS),
    domain="129.5-142.5E, 12.5-2.5S (diolah 133-141E, 10-5S)",
    grid="OTIS Arakawa-C: elevasi di simpul z, transpor u/v di simpul u/v; dimensi (nx, ny)",
    units="hRe/hIm: mm; uRe..vIm: cm2/s (transpor); hz/hu/hv: m",
    phase_convention="amp=abs(Re+i*Im); fase Greenwich = atan2(-Im, Re)",
    created=dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    created_by="scripts/tide_00_prepare_tidal_model.py",
)
(ROOT / "data/raw").mkdir(parents=True, exist_ok=True)
out.to_netcdf(ROOT / "data/raw/tidal_model.nc")
print("Saved", ROOT / "data/raw/tidal_model.nc", dict(out.sizes))

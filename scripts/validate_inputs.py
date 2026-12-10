"""Inventaris dan cek cepat berkas mentah di data/raw/ (nama berkas sesuai DATA_CATALOG.csv)."""
from pathlib import Path

import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
expected = ["batimetri.nc", "tidal_model.nc", "Klorofil 2015-2025.nc", "SST 2015-2025.nc",
            "Sea Level Anomaly 2015-2025.nc", "ocean physich Monthly 2015-2025.nc",
            *[f"Kecepatan Angin {y}.nc" for y in range(2015, 2025)],
            "tide_station_uhslc_saumlaki.csv.csv", "2274.rlrdata.txt", "oni.ascii.txt", "dmi.had.long.data.txt"]
print("=== CEK INPUT OSPAN ARAFURA ===")
for name in expected:
    p = RAW / name
    if not p.exists():
        print(f"TIDAK ADA  {name}")
        continue
    print(f"ADA        {name} ({p.stat().st_size / 1e6:.1f} MB)")
    if p.suffix == ".nc":
        try:
            with xr.open_dataset(p) as ds:
                print("           dims:", dict(ds.sizes), "| vars:", list(ds.data_vars)[:8])
        except Exception as e:  # noqa: BLE001
            print("           GAGAL dibaca:", e)

"""
OSPAN Kelompok 20 - Laut Arafura
Unduh semua dataset sekaligus (CMEMS + ERA5).

Syarat sebelum menjalankan:
  1. pip install copernicusmarine cdsapi
  2. copernicusmarine login          (sekali saja)
  3. file C:\\Users\\<nama>\\.cdsapirc berisi url + key CDS, dan lisensi
     dataset ERA5 monthly single levels sudah diterima di web CDS
Jalankan dari folder OSPAN_ARAFURA_2015_2024:  python scripts/download_all.py
Hasil masuk ke data\\raw\\ ; log di data\\raw\\download_log.txt
File dipecah per periode supaya tiap file < 400 MB.
"""
import datetime as dt
import pathlib
import threading
import traceback

OUT = pathlib.Path("data/raw")
OUT.mkdir(parents=True, exist_ok=True)
LOG = OUT / "download_log.txt"

# Domain kajian (sedikit lebih lebar dari kartu agar tepi paparan Banda ikut)
LON = (130, 142)
LAT = (-12, -3)
T0, T1 = "2015-01-01", "2024-12-31"


def log(msg):
    line = f"[{dt.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


CMEMS_JOBS = [
    # nama file, dataset id, variabel, periode, kedalaman
    ("glorys_2015_2018.nc", "cmems_mod_glo_phy_my_0.083deg_P1M-m",
     ["thetao", "so", "mlotst", "zos"], ("2015-01-01", "2018-12-31"), (0, 500)),
    ("glorys_2019_2021jun.nc", "cmems_mod_glo_phy_my_0.083deg_P1M-m",
     ["thetao", "so", "mlotst", "zos"], ("2019-01-01", "2021-06-30"), (0, 500)),
    ("glorys_2021jul_2024.nc", "cmems_mod_glo_phy_myint_0.083deg_P1M-m",
     ["thetao", "so", "mlotst", "zos"], ("2021-07-01", T1), (0, 500)),
    ("sla_monthly_2015_2024.nc", "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1M-m",
     ["sla", "adt"], (T0, T1), None),
    ("sst_ostia_daily_2015_2017.nc", "METOFFICE-GLO-SST-L4-REP-OBS-SST",
     ["analysed_sst"], ("2015-01-01", "2017-12-31"), None),
    ("sst_ostia_daily_2018_2020.nc", "METOFFICE-GLO-SST-L4-REP-OBS-SST",
     ["analysed_sst"], ("2018-01-01", "2020-12-31"), None),
    ("sst_ostia_daily_2021_2024.nc", "METOFFICE-GLO-SST-L4-REP-OBS-SST",
     ["analysed_sst"], ("2021-01-01", T1), None),
    ("chl_monthly_2015_2024.nc", "cmems_obs-oc_glo_bgc-plankton_my_l4-multi-4km_P1M",
     ["CHL"], (T0, T1), None),
]


def run_cmems():
    import copernicusmarine as cm
    for fname, dsid, vars_, period, depth in CMEMS_JOBS:
        if (OUT / fname).exists():
            log(f"SKIP {fname} (sudah ada)")
            continue
        log(f"START {fname} <- {dsid}")
        kw = dict(dataset_id=dsid, variables=vars_,
                  minimum_longitude=LON[0], maximum_longitude=LON[1],
                  minimum_latitude=LAT[0], maximum_latitude=LAT[1],
                  output_directory=str(OUT), output_filename=fname)
        if period:
            kw.update(start_datetime=period[0], end_datetime=period[1])
        if depth:
            kw.update(minimum_depth=depth[0], maximum_depth=depth[1])
        try:
            cm.subset(**kw)
            log(f"OK   {fname}")
        except Exception as e:
            log(f"FAIL {fname}: {e}")
            log(traceback.format_exc())


def run_era5():
    fname = OUT / "era5_monthly_2015_2024.nc"
    if fname.exists():
        log("SKIP era5_monthly_2015_2024.nc (sudah ada)")
        return
    try:
        import cdsapi
        log("START era5_monthly_2015_2024.nc (antrean CDS bisa lama)")
        cdsapi.Client().retrieve(
            "reanalysis-era5-single-levels-monthly-means",
            {
                "product_type": ["monthly_averaged_reanalysis"],
                "variable": [
                    "10m_u_component_of_wind", "10m_v_component_of_wind",
                    "mean_sea_level_pressure", "surface_net_solar_radiation",
                    "surface_net_thermal_radiation", "surface_latent_heat_flux",
                    "surface_sensible_heat_flux",
                    "mean_eastward_turbulent_surface_stress",
                    "mean_northward_turbulent_surface_stress",
                ],
                "year": [str(y) for y in range(2015, 2025)],
                "month": [f"{m:02d}" for m in range(1, 13)],
                "time": ["00:00"],
                "area": [LAT[1], LON[0], LAT[0], LON[1]],  # N, W, S, E
                "data_format": "netcdf",
                "download_format": "unarchived",
            },
            str(fname),
        )
        log("OK   era5_monthly_2015_2024.nc")
    except Exception as e:
        log(f"FAIL era5_monthly_2015_2024.nc: {e}")
        log(traceback.format_exc())


if __name__ == "__main__":
    log("=== mulai unduh ===")
    t = threading.Thread(target=run_era5)   # ERA5 jalan paralel karena antre
    t.start()
    run_cmems()
    t.join()
    log("=== selesai. Cek baris FAIL di log, kirim ke Claude kalau ada ===")

"""Jalankan ulang seluruh pengolahan dari data/raw/ ke data/processed/ (urutan wajib).
Pakai: python run_all.py            (semua)
       python run_all.py --skip-tide (lewati tide_01/tide_02 bila hasil pasut sudah ada)
Butuh: pip install -r requirements-processing.txt
"""
import subprocess
import sys

STEPS = [
    "scripts/tide_01_tpxo_maps.py",      # pasut: cotidal, elips, h/U3 M2/purnama/perbani, front
    "scripts/tide_02_prediction.py",     # pasut: prediksi 2015-2024, U_eq, frekuensi teraduk
    "scripts/proc_01_chl_sst.py",        # klorofil & SST, front SST vs front pasut
    "scripts/proc_02_wind_ekman.py",     # tau, Ekman, w_E, tepi paparan
    "scripts/proc_03_pea.py",            # phi (TEOS-10)
    "scripts/proc_04_sla.py",            # SLA, harmonik, PSMSL, setup monsun (butuh proc_02)
    "scripts/proc_05_station.py",        # stasiun Saumlaki, validasi TPXO
    "scripts/proc_06_claim_test.py",     # uji klaim (butuh semua di atas)
    "scripts/proc_07_h8.py",             # skenario H8
    "scripts/proc_08_figures.py",        # PNG pratinjau
]
if "--skip-tide" in sys.argv:
    STEPS = STEPS[2:]
for s in STEPS:
    print(f"\n=== {s}", flush=True)
    r = subprocess.run([sys.executable, s])
    if r.returncode != 0:
        sys.exit(f"Gagal di {s}")
print("\nSelesai. Jalankan dashboard: streamlit run app.py")

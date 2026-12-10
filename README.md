# OSPAN Kelompok 20 — Laut Arafura (2015–2024)

Dashboard WebGIS dan pipeline analisis untuk kartu kasus Kelompok 20 (Oseanografi Pantai, ITB):
**“Klorofil tinggi di Laut Arafura pada musim timur disebabkan upwelling, bukan pasut.”**
Pemangku kepentingan: KKP, pengelolaan perikanan WPP 718 (udang dan demersal).

- **Wilayah:** 133–141° BT, 5–10° LS · **Periode:** Januari 2015 – Desember 2024 (data mentah sampai 2025 dipotong saat diolah)
- **Musim:** barat Des–Feb · peralihan I Mar–Mei · timur Jun–Agu · peralihan II Sep–Nov
- **Platform:** Python (xarray, pyTMD, gsw, UTide) untuk pengolahan; Streamlit + Folium + Plotly untuk dashboard.
  Brief awal menyebut MATLAB; seluruh pengolahan akhirnya memakai Python.
- **Putusan uji klaim:** lihat `data/processed/claim_verdict.csv` dan Panel 5 dashboard.

## Menjalankan dashboard
```bash
pip install -r requirements.txt
streamlit run app.py
```
Dashboard hanya membaca `data/processed/` (CSV, GeoTIFF, GeoJSON). Tidak ada angka hasil yang diketik tangan.

## Menjalankan ulang seluruh pengolahan
1. Letakkan data mentah di `data/raw/` dengan nama seperti di `DATA_CATALOG.csv` (berkas besar tidak ada di GitHub, lihat `.gitignore`).
2. `pip install -r requirements-processing.txt`
3. `python scripts/validate_inputs.py` (cek berkas)
4. `python run_all.py` (urutan: tide_01 → tide_02 → proc_01 … proc_08). `tidal_model.nc` dibuat sekali dengan
   `python scripts/tide_00_prepare_tidal_model.py --tpxo <folder subset TPXO10>`.

| Skrip | Isi | Keluaran utama (`data/processed/`) |
|---|---|---|
| `tide_01_tpxo_maps.py`, `tide_02_prediction.py` | Pasut TPXO10: cotidal, elips, Formzahl, h/U³ (M2, purnama, perbani, U_eq), front, prediksi 2015–2024 | `tidal_rasters/*.tif`, `tidal_*.csv/geojson` |
| `proc_01_chl_sst.py` | Klorofil & SST bulanan, klimatologi, anomali, gradien SST, front SST vs front pasut (hitungan wajib 1) | `chl_timeseries.csv`, `sst_timeseries.csv`, `front_sst_vs_tidal.csv`, `rasters/chl_*`, `sst_*` |
| `proc_02_wind_ekman.py` | τ per jam, transpor Ekman, w_E, transpor tegak lurus isobath 200 m, pantai selatan Papua (hitungan wajib 2) | `ekman_timeseries.csv`, `ekman_seasonal_summary.csv`, `rasters/tau_*`, `wE_*`, `wind_ekman_vectors_*.geojson` |
| `proc_03_pea.py` | φ bulanan TEOS-10 (hitungan wajib 3) | `pea_timeseries.csv`, `rasters/pea_*` |
| `proc_04_sla.py` | SLA musiman, harmonik, PSMSL, setup monsun (hitungan wajib 4) | `sla_timeseries.csv`, `sla_setup.csv`, `rasters/sla_*` |
| `proc_05_station.py` | Saumlaki: QC, UTide, validasi TPXO, residu, Godin, Welch | `station_*.csv`, `data/raw/tide_station.csv` |
| `proc_06_claim_test.py` | Uji klaim B4 + lag-korelasi + baris Panel 4 | `claim_*.csv`, `lag_correlation_tau_chl.csv` |
| `proc_07_h8.py` | Skenario H8 (El Niño/IOD+ vs La Niña/IOD−) | `h8_*.csv`, `rasters/h8_*` |
| `proc_08_figures.py` | PNG pratinjau | `outputs/figures_analisis/` |
| `common.py`, `tide_io.py`, `hu3_calculator.py` | Fungsi bersama, konstanta, kalkulator Panel 6 | — |

`process_wind_ekman.py`, `build_dashboard_data.py`, dan `download_all.py` adalah skrip awal yang **tidak dipakai lagi**;
pengolahan angin/Ekman diambil alih (dengan izin) oleh `proc_02_wind_ekman.py`.

## Konvensi
- CSV deret waktu: long format `date,region,variable,value,unit`.
- Region: Domain Arafura; Zona teraduk pasut (log₁₀(h/U_eq³) < 2,5); Zona front pasut (2,5–3,0); Zona berlapis (> 3,0, h < 200 m);
  Tepi paparan/laut dalam (h ≥ 200 m GEBCO). Masker di-regrid nearest neighbour ke grid tiap dataset.
- GeoTIFF EPSG:4326, baris utara → selatan, nodata NaN.
- Konstanta: ρa 1,22 kg m⁻³; C_D 1,3×10⁻³; ρw 1025 kg m⁻³; g 9,81 m s⁻²; nilai kritis h/U³ 2,7 (uji 2,5/3,0; Materi 7).
- Baris `prediction_vs_result.csv` ditulis otomatis per bagian (awalan `Pasut:`, `Pasut B1:`, `Klorofil:`, `Ekman:`, `PEA:`, `Stasiun:`, `B1 tambahan:`, `H8:`).

## Struktur folder
```
app.py                    dashboard 8 panel
run_all.py                jalankan semua pengolahan
scripts/                  skrip pengolahan
data/raw/                 data mentah (berkas besar di-.gitignore)
data/processed/           hasil olahan yang dibaca dashboard
outputs/                  PNG pratinjau
docs/                     metode, teks panel, bahan tanya jawab, panduan deploy, ringkasan teknis
```

## Sumber data
Lihat `DATA_CATALOG.csv` (produk, versi/ID, domain, periode, resolusi, tanggal unduh 7 Desember 2026).

## Catatan penggunaan AI
Penulisan kode pengolahan dan dashboard dibantu AI (Claude); seluruh hasil diperiksa dan diinterpretasikan oleh anggota kelompok.

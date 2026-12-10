# Bagian Pasang Surut — OSPAN Kelompok 20 (Laut Arafura)

Bagian ini berisi seluruh hasil olahan **pasang surut dan arus pasut** untuk dashboard.
Semua angka dihasilkan oleh skrip di `scripts/` dari data TPXO10-atlas v2, tidak ada yang diketik tangan.

## Isi folder

File pasut mengikuti struktur proyek `OSPAN_ARAFURA_2015_2024` (README.md dan DATA_CATALOG.csv):

```
OSPAN_ARAFURA_2015_2024/
├── data/raw/tidal_model.nc              ← D2: TPXO10-atlas v2 subset (nama sesuai DATA_CATALOG)
├── data/processed/
│   ├── tidal_*.csv                      ← deret waktu, titik kunci, statistik, sensitivitas
│   ├── tidal_*.geojson                  ← garis front, titik kunci, vektor arah arus
│   ├── prediction_vs_result.csv         ← baris pasut (awalan "Pasut:" dan "Pasut B1:")
│   └── tidal_rasters/*.tif, *.nc        ← GeoTIFF EPSG:4326 + arsip NetCDF turunan
├── scripts/
│   ├── tide_00_prepare_tidal_model.py   ← menyusun data/raw/tidal_model.nc dari subset TPXO
│   ├── tide_io.py                       ← pembaca bersama + konstanta (domain, nilai kritis)
│   ├── tide_01_tpxo_maps.py             ← cotidal, elips arus, h/U³ M2/purnama/perbani, front, titik kunci
│   ├── tide_02_prediction.py            ← prediksi per jam 2015–2024, U_eq semua konstituen, frekuensi teraduk
│   └── hu3_calculator.py                ← fungsi kalkulator "bagaimana jika" (Panel 6)
├── outputs/figures_pasut/*.png          ← pratinjau statis (laporan/cek cepat, bukan layer peta)
└── docs/
    ├── PASUT_README.md                  ← file ini
    ├── pasut_metode.md                  ← bahan ringkasan teknis dan Panel 8
    ├── pasut_teks_panel.md              ← teks penjelasan per panel
    └── pasut_tanya_jawab.md             ← persiapan tanya jawab lisan
```

## Cara menjalankan ulang

Dari root proyek:
```
pip install -r requirements.txt
python scripts/tide_00_prepare_tidal_model.py --tpxo <folder subset TPXO10>   # hanya bila tidal_model.nc belum ada
python scripts/tide_01_tpxo_maps.py
python scripts/tide_02_prediction.py
```
Skrip 01 harus jalan lebih dulu karena skrip 02 membaca `tidal_points.csv`. Waktu jalan total < 1 menit.
Nilai kritis h/U³ dan domain diatur di `scripts/tide_io.py`.

> Catatan untuk pembuat dashboard: brief menyebut pengolahan utama di MATLAB. Bagian pasut diolah dengan Python
> (xarray + pyTMD) karena pyTMD menyediakan koreksi nodal untuk TPXO secara langsung. Hasil akhirnya tetap
> berformat sesuai brief (GeoTIFF, GeoJSON, CSV long format).

## Konvensi data

| Hal | Ketentuan |
|---|---|
| Domain | 133–141° BT, 10–5° LS (sesuai brief), resolusi 1/30° (≈3,7 km), 240 × 150 sel |
| CRS | EPSG:4326 (lon/lat WGS84), GeoTIFF baris utara → selatan |
| Nilai kosong | NaN (nodata GeoTIFF = NaN; di CSV kosong) — darat dan sel < 2 m |
| Waktu | UTC, ISO 8601 |
| Satuan | m, m/s, derajat, log10(m⁻² s³) — tercantum di kolom `unit` / atribut file |

## Peta file → panel dashboard

### Panel 2 — layer peta (GeoTIFF di `data/processed/tidal_rasters/`)

| File | Isi | Satuan | Saran warna / rentang |
|---|---|---|---|
| `log_hu3_eq.tif` | **Layer utama Simpson–Hunter**: log10(h/U_eq³), semua konstituen, rata-rata 2024 | log10(m⁻²s³) | divergen merah–biru, 1,5–4,5, titik tengah 2,7 |
| `mixed_freq.tif` | % hari dalam 2024 kolom air teraduk pasut | % | sekuensial kuning–merah, 0–100 |
| `log_hu3_m2.tif`, `log_hu3_spring.tif`, `log_hu3_neap.tif` | h/U³ klasik hanya M2 / purnama / perbani | log10(m⁻²s³) | sama dengan layer utama |
| `mixing_zone_m2.tif` | kelas 1 teraduk, 2 front, 3 berlapis (M2) | kelas | kategorikal 3 warna |
| `U_eq.tif`, `U_m2.tif`, `U_spring.tif`, `U_neap.tif`, `U_max.tif` | amplitudo/kecepatan arus pasut rata-rata kedalaman | m/s | sekuensial, 0–1,2 |
| `m2_amp.tif`, `m2_phase.tif`, `s2_amp.tif`, `k1_amp.tif`, `k1_phase.tif`, `o1_amp.tif` | peta cotidal elevasi | m, ° | amplitudo sekuensial; fase siklik (mis. `twilight`) |
| `form_number.tif`, `tide_type.tif` | Formzahl F dan tipe pasut (1–4) | –, kelas | F: 0–3; tipe: kategorikal |
| `depth.tif` | kedalaman model TPXO10 (untuk konsistensi h/U³) | m | — |

Layer vektor (`data/processed/`):

| File | Isi |
|---|---|
| `tidal_front_all_constituents.geojson` | **garis front utama** (log10(h/U_eq³) = 2,7) |
| `tidal_front_m2.geojson`, `tidal_front_spring.geojson`, `tidal_front_neap.geojson` | front M2, purnama, perbani (untuk layer "pergeseran front") |
| `tidal_current_m2_vectors.geojson` | titik tiap ~0,27° dengan `U_m2`, `U_spring`, `incl_deg` (arah sumbu mayor, derajat berlawanan jarum jam dari timur) → gambar sebagai garis/panah arah arus |
| `tidal_points.geojson` | 6 titik kunci + semua konstanta pasutnya (untuk popup klik) |

### Panel 3 — deret waktu (`data/processed/`)

| File | Format | Isi |
|---|---|---|
| `tidal_timeseries.csv` | `date,region,variable,value,unit` (long, harian 2015–2024, 6 titik) | `tidal_range_daily` (m), `tidal_current_max_daily` (m/s), `tidal_current_Ueq_daily` (m/s), `log10_h_U3_daily` |
| `tidal_mixed_fraction_daily_2024.csv` | long, harian 2024 | fraksi luas domain yang teraduk pasut — memperlihatkan siklus purnama–perbani |
| `tidal_hourly_sample_2024-07.csv` | `datetime,region,zeta_m,u_ms,v_ms,speed_ms` | contoh per jam Juli 2024 (musim timur) untuk grafik pasut harian |

### Panel 4, 5, 6, 8
- `prediction_vs_result.csv` → baris pasut untuk Panel 4 (isi kolom `prediksi_B1` dari proposal H3).
- `tidal_hu3_sensitivity.csv` → uji sensitivitas nilai kritis 2,5 / 2,7 / 3,0 (diminta README proyek).
- `tidal_stats.csv` → angka ringkas (luas zona teraduk, panjang front, pergeseran front purnama–perbani).
- `tidal_points.csv` → nilai bawaan kalkulator Panel 6 (`depth_m`, `U_m2_ms`, `U_spring_ms`, dst).
- `scripts/hu3_calculator.py` → fungsi `hu3()`, `zona()`, `U_kritis()`, `h_kritis()` siap dipanggil Streamlit.
- `docs/pasut_teks_panel.md` → teks penjelasan siap tempel; `docs/pasut_metode.md` → Panel 8 & ringkasan teknis.

## Yang belum termasuk
- **Stasiun pasut pengamatan (D1)**: sudah dikerjakan di `scripts/proc_05_station.py` (Saumlaki, UHSLC).
- **Perbandingan front h/U³ dengan front SST dan klorofil**: sudah dikerjakan di `scripts/proc_01_chl_sst.py` (`front_sst_vs_tidal.csv`).

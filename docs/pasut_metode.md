# Metode dan Hasil Bagian Pasang Surut
*Bahan untuk ringkasan teknis (≤ 5 halaman) dan Panel 8. Semua angka berasal dari `data/processed/` dan `tidal_*.nc`.*

## 1. Data

| Kode | Dataset | Versi / resolusi | Domain dan periode | Tanggal unduh |
|---|---|---|---|---|
| D2 | TPXO10-atlas v2 (Egbert & Erofeeva, 2002), konstanta harmonik elevasi dan transpor | netCDF, 1/30° | subset 129,5–142,5° BT, 12,5–2,5° LS; dianalisis 133–141° BT, 10–5° LS | 7 Desember 2026 |
| D8* | Batimetri simpul-z TPXO10 (`hz`, dipetakan dari batimetri NOAA GESTOFS) | 1/30° | idem | idem |

\*Kedalaman h untuk h/U³ sengaja diambil dari grid TPXO sendiri agar konsisten dengan transpor yang dibagi kedalaman.
Pilihan ini sesuai proposal revisi bag. 9 (kedalaman h/U³ dari grid TPXO; GEBCO untuk peta dasar dan pembanding).
Peta batimetri GEBCO tetap dipakai sebagai layer acuan di dashboard.

Konstituen: M2, S2, N2, K2, K1, O1. Prediksi waktu memakai koreksi nodal dan argumen astronomis
pyTMD (opsi `OTIS`), waktu UTC.

## 2. Rumus dan langkah

**(a) Amplitudo dan fase elevasi.** Dari bilangan kompleks TPXO ζ = hRe + i·hIm (mm):
A = |ζ|, g = atan2(−hIm, hRe) (fase Greenwich).

**(b) Tipe pasut (Formzahl).** F = (A_K1 + A_O1)/(A_M2 + A_S2);
F ≤ 0,25 semidiurnal, 0,25–1,5 campuran condong semidiurnal, 1,5–3 campuran condong diurnal, > 3 diurnal (Pugh, 1987).

**(c) Arus pasut rata-rata kedalaman.** TPXO memberi transpor U, V (cm²/s) di simpul u dan v grid Arakawa-C.
Transpor dirata-ratakan ke simpul z lalu dibagi kedalaman: u = U/h, v = V/h (m/s).
Parameter elips (sumbu mayor, minor, inklinasi, fase) dihitung dengan rumus vektor berputar
(Foreman) melalui `pyTMD.ellipse`.

**(d) Parameter Simpson–Hunter.** S = log₁₀(h/U³) dengan h (m) dan U (m/s), mengikuti Simpson & Hunter (1974).
Kolom air dianggap teraduk pasut bila S < S_kritis. Dipakai **S_kritis = 2,7** dengan pita sensitivitas
2,5–3,0. Nilai ini sama dengan Materi 7 (slide 18 dan 20: log₁₀(h/Û³) ≈ 2,7, bervariasi antarkawasan 2,5–3). Bila perlu diubah, ganti `HU3_CRIT` di `scripts/tide_io.py` lalu jalankan ulang tide_01 dan tide_02.

Tiga versi U dihitung:
1. *Klasik M2*: U = sumbu mayor M2.
2. *Purnama/perbani*: U = mayor M2 ± mayor S2.
3. *Semua konstituen (dipakai sebagai hasil utama)*: disipasi energi pasut di dasar sebanding dengan ⟨|u|³⟩,
   sehingga didefinisikan U_eq = [(3π/4)·⟨|u|³⟩]^(1/3), dengan u(t) prediksi 6 konstituen tiap 30 menit.
   Untuk arus M2 murni yang lurus, ⟨|u|³⟩ = (4/3π)·U³ sehingga U_eq = U_M2, jadi definisi ini
   konsisten dengan bentuk klasik. Dihitung (i) rata-rata setahun 2024 untuk peta dan front, dan (ii) per hari
   untuk melihat siklus purnama–perbani.

**(e) Garis front.** Kontur S = 2,7 pada medan S yang dihaluskan Gaussian σ = 1 sel (≈3,7 km) hanya untuk
menggambar garis; potongan kontur < 8 titik dibuang. Peta S sendiri tidak dihaluskan.

**(f) Pergeseran front.** Untuk tiap titik front perbani dihitung jarak ke titik front purnama terdekat (km).

**(g) Frekuensi teraduk.** Untuk tiap sel, persentase hari dalam 2024 dengan log₁₀(h/U_eq,harian³) < 2,7.

## 3. Hasil (angka dari data)

| Besaran | Nilai | Sumber file |
|---|---|---|
| Amplitudo M2 (persentil 5–50–95 %) | 0,16 – 0,49 – 0,88 m | `tidal_tpxo10_arafura.nc` |
| Titik amfidromik M2 | ≈136,7° BT, 6,3° LS (antara Kep. Aru dan pantai Papua), amplitudo M2 ≈ 0 | idem |
| Tipe pasut (fraksi luas perairan) | campuran condong semidiurnal 57 %, campuran condong diurnal 27 %, diurnal 16 %, semidiurnal murni 0 % | `tide_type.tif` |
| Tunggang pasut harian Merauke (rata-rata; maks) | 3,48 m; 5,11 m | `tidal_timeseries.csv` |
| Arus pasut maksimum harian, pantai selatan Papua | rata-rata 0,68 m/s; maks 1,03 m/s | idem |
| Luas teraduk pasut (S < 2,7) — hanya M2 | 13 % domain | `tidal_stats.csv` |
| — purnama (M2+S2) / perbani (M2−S2) | 23 % / 4 % | idem |
| — semua konstituen (U_eq, rata-rata 2024) | 53 % domain | `tidal_ueq_mixfreq_arafura.nc` |
| Sensitivitas nilai kritis (luas teraduk, U_eq): 2,5 / 2,7 / 3,0 | 38 % / 53 % / 70 % | `tidal_hu3_sensitivity.csv` |
| Kedalaman di garis front utama (kuartil) | 46 – 50 – 56 m | idem |
| Pergeseran front perbani → purnama (median; persentil 90) | 12,6 km; 48,7 km | `tidal_stats.csv` |
| Fraksi luas teraduk harian 2024 (min – median – maks) | 3 % – 52 % – 72 % | `tidal_mixed_fraction_daily_2024.csv` |
| Sel teraduk ≥ 90 % hari / ≤ 10 % hari / di antaranya | 16 % / 33 % / 51 % luas | `mixed_freq.tif` |

**Pola utama.**
- Paparan timur dan selatan, yaitu pantai selatan Papua dari Pulau Kolepom ke Merauke dan mulut Selat Torres
  serta perairan dangkal di timur Kepulauan Aru, hampir selalu teraduk pasut (S ≈ 1,7–2,3).
- Bagian tengah–barat Arafura yang lebih dalam dari ±50 m berlapis kecuali saat purnama kuat.
- Tepi paparan di barat Aru (h > 200 m) memiliki arus pasut < 0,1 m/s dan S > 6. Jadi pengadukan pasut **tidak
  mungkin** menjadi penyebab klorofil tinggi di tepi paparan; bila klorofil tinggi muncul di sana, mekanisme lain
  (upwelling/Ekman) yang harus diuji.

**Tempat teori sederhana gagal (B4-d).** Kriteria h/U³ yang hanya memakai M2 memberi luas teraduk 13 %,
sedangkan bila semua konstituen dihitung luasnya 53 %. Penyebabnya, pasut Arafura bertipe campuran: arus diurnal K1
(contoh: 0,24 m/s di paparan tengah, hampir sama dengan M2 0,28 m/s) ikut mengaduk. Selain itu, dekat amfidromik
M2 arus M2 kecil tetapi arus diurnal tetap kuat. Aplikasi "buku teks" yang hanya memakai M2 akan meremehkan zona
teraduk pasut di Arafura.

## 4. Keterbatasan

1. TPXO adalah model barotropik yang diasimilasi altimetri. Arus pasutnya rata-rata kedalaman, sehingga
   variasi vertikal arus, pasut internal, dan pasut di perairan < 2 m tidak terwakili.
2. Sel tepat di garis pantai dan muara (mis. sekitar Dobo) kosong karena model menganggapnya darat.
3. Kriteria h/U³ mengasumsikan efisiensi pengadukan dan pemanasan permukaan seragam. Nilai kritis bergantung
   pada fluks panas lokal dan pengadukan angin, sehingga garis front adalah perkiraan orde pertama. Uji
   kepekaan (`tidal_hu3_sensitivity.csv`): luas teraduk 38 % (2,5), 53 % (2,7), 70 % (3,0). Pola ruangnya sama,
   hanya garis front yang bergeser, jadi kesimpulan kualitatif tidak berubah.
4. Validasi dengan stasiun pasut Saumlaki (UHSLC per jam, 2015–2020; `scripts/proc_05_station.py`): amplitudo M2 stasiun 0.621 m vs TPXO 0.609 m (+2.0 %, beda fase +0.1°); S2 0.218 vs 0.218 m (+1.3°); K1 0.282 vs 0.289 m (-2.2°); O1 0.206 vs 0.209 m (+0.3°). Elevasi TPXO sangat baik di sana, tetapi Saumlaki berada di luar domain (131,3° BT) dan validasi ini tidak menguji arus pasut di paparan dangkal Papua (`data/processed/station_harmonics_vs_tpxo.csv`).
5. Frekuensi teraduk dihitung untuk 2024. Pasut astronomis berulang hampir sama tiap tahun (modulasi nodal
   18,6 tahun ±4 % untuk M2), sehingga pola 2015–2024 secara praktis identik. Variasi antartahun
   klorofil karena itu tidak bisa dijelaskan oleh pasut.

## 5. Pustaka (bagian pasut)

- Egbert, G. D., & Erofeeva, S. Y. (2002). Efficient inverse modeling of barotropic ocean tides.
  *Journal of Atmospheric and Oceanic Technology*, 19(2), 183–204.
- Simpson, J. H., & Hunter, J. R. (1974). Fronts in the Irish Sea. *Nature*, 250, 404–406.
- Pingree, R. D., & Griffiths, D. K. (1978). Tidal fronts on the shelf seas around the British Isles.
  *Journal of Geophysical Research*, 83(C9), 4615–4622.
- Simpson, J. H., & Sharples, J. (2012). *Introduction to the Physical and Biological Oceanography of Shelf Seas*.
  Cambridge University Press.
- Pugh, D. T. (1987). *Tides, Surges and Mean Sea-Level*. John Wiley & Sons.
- Sutterley, T. C., dkk. pyTMD: Python-based tidal prediction software. https://github.com/pyTMD/pyTMD
  (versi 3.1.0).

*Periksa kembali setiap entri pustaka terhadap sumber aslinya sebelum dikumpulkan (aturan −10 poin per
referensi salah kutip).*

# Teks Penjelasan Bagian Pasut per Panel
*Teks bagian pasut. Versi yang tampil di dashboard (app.py) membaca angka langsung dari data/processed/. Putusan lengkap ada di Panel 5 dan `data/processed/claim_verdict.csv`.*

---

## Panel 2 — Layer peta

### Layer: Parameter Simpson–Hunter log₁₀(h/U³) dan garis front pasut
**Tujuan.** Menunjukkan di mana arus pasut cukup kuat untuk mengaduk kolom air dari dasar sampai permukaan, dan di
mana air bisa tetap berlapis. Batas kedua zona itu adalah front pasut, tempat nutrien dari bawah sering bertemu
cahaya di permukaan.

**Metode.** h adalah kedalaman, U adalah kecepatan arus pasut rata-rata kedalaman dari TPXO10-atlas v2
(1/30°). U memakai enam konstituen (M2, S2, N2, K2, K1, O1) yang diprediksi tiap 30 menit sepanjang 2024, lalu
diringkas menjadi U_eq = [(3π/4)⟨|u|³⟩]^(1/3). Garis hitam adalah nilai kritis log₁₀(h/U³) = 2,7.

**Interpretasi.** Warna merah (nilai kecil) berarti perairan dangkal dengan arus kuat, yaitu teraduk pasut. Warna
biru (nilai besar) berarti perairan dalam atau arus lemah, sehingga kolom air dapat berlapis. Hampir seluruh
pantai selatan Papua, mulut Selat Torres, dan perairan dangkal di timur Kepulauan Aru berada di sisi teraduk.
Front utama mengikuti kedalaman sekitar 46–56 m. Tepi paparan di barat Aru jauh dari kriteria (nilai > 6),
sehingga pasut tidak berperan mengaduk di sana.

**Keterbatasan.** Nilai kritis bergantung pada pemanasan permukaan dan angin setempat; garis front adalah
perkiraan, bukan batas tegas. Model pasut barotropik tidak mewakili pasut internal.

### Layer: Frekuensi teraduk pasut (% hari, 2024)
**Tujuan.** Memperlihatkan bahwa front pasut tidak diam, tetapi maju-mundur mengikuti siklus purnama–perbani.

**Metode.** Untuk setiap hari dan setiap sel dihitung log₁₀(h/U_eq³) harian, lalu dicatat berapa persen hari dalam
setahun nilainya di bawah 2,7.

**Interpretasi.** Sel dengan nilai mendekati 100 % selalu teraduk; mendekati 0 % hampir selalu berlapis. Pita di
antaranya, sekitar separuh luas domain, adalah wilayah yang bergantian teraduk dan berlapis setiap dua minggu.
Di pita inilah front berpindah.

**Keterbatasan.** Hanya memperhitungkan pengadukan oleh pasut; pengadukan angin dan pendinginan musiman tidak
dimasukkan.

### Layer: Kecepatan dan arah arus pasut
**Tujuan.** Menunjukkan kekuatan dan arah utama arus pasut.

**Metode.** Sumbu mayor elips arus M2 (rata-rata kedalaman) dan amplitudo purnama M2+S2 dari TPXO10. Arah garis
adalah inklinasi sumbu mayor.

**Interpretasi.** Arus terkuat ada di sepanjang pantai selatan Papua dan Selat Torres. Arus maksimum harian di
dekat Pulau Kolepom mencapai 1,03 m/s, dengan rata-rata 0,68 m/s. Arah arus di sana kira-kira sejajar
pantai (inklinasi 14–25° dari timur).

**Keterbatasan.** Arus rata-rata kedalaman; arus permukaan dan dekat dasar bisa berbeda. Sel tepat di garis pantai
tidak tersedia.

### Layer: Amplitudo M2, fase M2, dan tipe pasut (Formzahl)
**Tujuan.** Memberi konteks: seberapa besar pasang surut dan apakah pasutnya harian ganda atau tunggal.

**Metode.** Amplitudo dan fase Greenwich langsung dari konstanta harmonik TPXO10. F = (K1+O1)/(M2+S2).

**Interpretasi.** Amplitudo M2 berkisar 0,16–0,88 m (persentil 5–95 %) dan terbesar di sekitar Merauke. Ada titik
amfidromik M2 di sekitar 136,7° BT, 6,3° LS, tempat pasut semidiurnal hampir nol. Akibatnya pasut di sekitar Aru
dan pantai Papua bagian utara bertipe diurnal atau campuran condong diurnal. Secara keseluruhan pasut Arafura
bertipe campuran: 57 % luas condong semidiurnal, 43 % condong diurnal atau diurnal.

**Keterbatasan.** Fase dinyatakan relatif terhadap Greenwich (UTC).

---

## Panel 3 — Deret waktu arus pasut

**Tujuan.** Menunjukkan bagaimana tunggang pasut dan kekuatan arus berubah dari hari ke hari, terutama siklus
purnama–perbani sekitar 14,8 hari.

**Metode.** Prediksi per jam 2015–2024 dari TPXO10 (6 konstituen, koreksi nodal) di enam titik kunci, diringkas
menjadi tunggang harian, arus maksimum harian, dan U_eq harian. Grafik fraksi luas teraduk memakai 2024.

**Interpretasi.** Di lepas pantai Merauke tunggang pasut harian rata-rata 3,5 m dan mencapai 5,1 m saat
purnama. Luas wilayah yang teraduk pasut naik turun antara 3 % dan 72 % domain dalam satu siklus dua mingguan.
Jadi pengadukan pasut di Arafura bersifat berdenyut, bukan tetap.

**Keterbatasan.** Ini prediksi model. Di stasiun Saumlaki (di luar domain) TPXO cocok dengan pengamatan: amplitudo M2 beda +2.0 %, fase +0.1°.
Pasut astronomis hampir identik dari tahun ke tahun, sehingga tidak menjelaskan variasi antartahun.

Grafik stasiun pengamatan (Saumlaki: mentah, prediksi, residu, residu terfilter Godin, spektrum, tabel harmonik vs TPXO) ada di Panel 3, tab “Stasiun Saumlaki”.

---

## Panel 4 — Prediksi vs hasil (baris pasut)

Baris pasut di `prediction_vs_result.csv` dibuat oleh `scripts/tide_02_prediction.py`.

**Catatan jujur untuk panel ini.** Proposal H3 (bagian 7.6) hanya memuat prediksi **kualitatif**. Nilai
numeriknya tidak dikunci sebelum pengolahan, padahal proposal sendiri menyebut nilai itu "harus dicatat ...
sebelum dibandingkan". Karena itu perbandingan dilakukan secara kualitatif (sesuai/tidak sesuai), dan hasil yang
tidak punya prediksi ditandai "Tidak ada prediksi di proposal H3". Prediksi tidak dibuat ulang setelah hasil
diketahui.

| Prediksi H3 (bag. 7.6) | Hasil pasut | Penilaian |
|---|---|---|
| No. 3: paparan dangkal berarus pasut kuat memiliki S_H kecil | log₁₀(h/U³) 1,73–2,25 di pantai selatan Papua dan Selat Torres, di bawah kritis 2,7 | Sesuai |
| No. 2: tepi paparan konsisten dengan upwelling | arus pasut di tepi paparan barat Aru 0,05 m/s, log₁₀(h/U³) 6,4; pasut tidak mengaduk | Konsisten dari sisi pasut; lihat baris Ekman di `prediction_vs_result.csv` |
| No. 5 dan hipotesis: tidak satu mekanisme; pasut memodifikasi pola di paparan dangkal | 53 % domain teraduk pasut, front di kedalaman ±50 m | Pasut berperan luas; lihat Panel 5 |
| (tidak ada) | Hanya M2: 13 % teraduk; pergeseran front purnama–perbani 12,6 km | Temuan tambahan |

Prediksi no. 4 (PEA) dan no. 1 (klorofil musim timur) diisi anggota yang mengolah GLORYS dan klorofil.

---

## Panel 5 — Bukti dari sisi pasut untuk uji klaim

Klaim: *"Klorofil tinggi di Laut Arafura pada musim timur disebabkan upwelling, bukan pasut."*

Bukti pasut yang bisa ditautkan ke peta:
1. **Ada zona teraduk pasut yang luas dan tetap.** 16 % luas domain teraduk pada ≥ 90 % hari, terutama di pantai
   selatan Papua dan timur Aru (layer frekuensi teraduk). Bila klorofil tinggi berimpit dengan zona ini, pasut
   berperan.
2. **Tepi paparan barat Aru bukan wilayah pasut.** Arus pasut < 0,1 m/s, log₁₀(h/U³) > 6. Klorofil tinggi di
   sana harus dijelaskan oleh upwelling/Ekman.
3. **Uji pemisah.** Pengadukan pasut berdenyut 14,8 hari dan sama setiap musim; upwelling bersifat musiman (musim
   timur). Bila klorofil musim timur juga naik di zona teraduk pasut yang tidak berubah sepanjang tahun, penyebabnya
   adalah faktor musiman (angin, upwelling, nutrien), bukan pasut itu sendiri.

Putusan akhir (dari data, lihat Panel 5 dan `claim_verdict.csv`): **sebagian benar**. Klorofil tertinggi sepanjang tahun ada di zona teraduk pasut dan kenaikan absolut musim timur terbesar di zona front pasut; kenaikan relatif terbesar dan variasi antartahun ada di tepi paparan, yang mengikuti angin.

---

## Panel 6 — Kalkulator "bagaimana jika" (komponen pasut)

Masukan: kedalaman h (m) dan arus pasut U (m/s). Keluaran: log₁₀(h/U³), zona, arus minimum agar teraduk, dan
kedalaman maksimum yang masih teraduk. Fungsi ada di `scripts/hu3_calculator.py`.

Nilai bawaan dari `tidal_points.csv`, contoh paparan tengah Arafura: h = 57,8 m, U_eq rata-rata 0,42 m/s →
log₁₀(h/U³) = 2,89, zona front. Bila arus melemah 20 % (perbani), nilainya 3,18 dan kolom menjadi berlapis.

**Asumsi dan batas.** Kriteria energi sederhana; pemanasan, angin, dan salinitas tidak dihitung. Hanya berlaku
untuk paparan dangkal (h < ±200 m).

---

## Panel 8 — Metode, data, keterbatasan
Gunakan isi `docs/pasut_metode.md` bagian 1, 2, dan 4.

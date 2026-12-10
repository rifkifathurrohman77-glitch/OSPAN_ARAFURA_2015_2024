# Bahan Tanya Jawab Individu — Kelompok 20 (Laut Arafura)

Tanya jawab: **tanpa catatan, laptop, atau AI; dinilai per individu (45 %)**. Dosen bisa menanyakan bagian mana pun ke anggota mana pun,
termasuk menggeser kalkulator Panel 6 dan meminta prediksi arah perubahan sebelum hasil ditampilkan. **Semua anggota wajib membaca seluruh
dokumen ini**, bukan hanya bagiannya sendiri. Bahan pasut yang lebih rinci ada di `pasut_tanya_jawab.md`.

Angka di bawah berasal dari berkas `data/processed/` (nama berkas ditulis dalam kurung). Hafalkan urutan besarnya, bukan semua desimalnya.

---

## 0. Jawaban inti dalam 30 detik
- **Putusan klaim: sebagian benar.** Upwelling/angin menjelaskan *kenaikan musiman* di tepi paparan barat Aru (×3,1) dan variasinya antartahun.
  Pasut menjelaskan *di mana* klorofil tinggi sepanjang tahun (zona teraduk 1,31 mg/m³ Jun–Agu vs 0,74 zona berlapis) dan kenaikan absolut
  terbesar ada di zona front pasut (60 %). Bagian "bukan pasut" ditolak. (`claim_verdict.csv`)
- **Untuk KKP:** pesisir selatan Papua–Selat Torres–timur Aru subur sepanjang tahun dan stabil antartahun; puncak seluruh Arafura Agu–Sep;
  tepi paparan barat Aru subur Jul–Sep dan lebih subur pada tahun El Niño/IOD+ (×1,37).

---

## 1. Pasang surut dan front (h/U³)

**Konsep (C2)**
- *Mengapa U pangkat tiga?* Tegangan geser dasar τ = ρC_D u²; daya yang hilang = τ·u ∝ ρC_D u³. Rata-rata satu siklus (4/3π)ρC_D Û³.
  Hanya sebagian kecil (ε ≈ 0,4 %) yang mengaduk, dan harus mengaduk kolom setebal h → laju pengadukan per volume ∝ Û³/h.
  Pemanasan per volume tidak bergantung h. Seimbang bila h/Û³ = konstan.
- *Mengapa 2,7?* Dari keseimbangan αgQ/(2c_p) = εkρ(4/3π)Û³/h dengan Q ≈ 25 W/m², α 3×10⁻⁴, c_p 4000, ε 0,004, k 0,0025 → h/Û³ ≈ 470,
  log₁₀ ≈ 2,7 (Materi 7, slide 20). Nilainya bervariasi 2,5–3,0 antarkawasan.
- *Mengapa front produktif?* Sisi teraduk membawa nutrien dari dasar; sisi berlapis menahan fitoplankton di lapisan bercahaya. Di batasnya keduanya bertemu.
- *Mengapa pasut Arafura campuran?* Ada titik amfidromik M2 di ±136,7° BT, 6,3° LS; dekat sana M2 hampir nol tetapi K1/O1 tidak, sehingga Formzahl besar.

**Membaca hasil (C3)**
- Luas teraduk: hanya M2 13 %, purnama 23 %, perbani 4 %, semua konstituen 53 % (`tidal_stats.csv`, `tidal_hu3_sensitivity.csv`).
- Front utama pada kedalaman ±50 m (kuartil 46–56 m), masuk rentang analisis skala B1 32–108 m.
- Validasi di Saumlaki: M2 0,621 m (stasiun) vs 0,609 m (TPXO), beda fase 0,1°; K1 0,282 vs 0,289 m (`station_harmonics_vs_tpxo.csv`).
- Front SST: rata-rata |∇SST| dalam 10 km dari front pasut 1,43× (Jun–Agu) sampai 1,51× (Sep–Nov) daripada di luarnya; sel gradien tertinggi berjarak
  median ±10 km dari front, sedangkan rata-rata sel paparan 29 km (`front_sst_vs_tidal.csv`).

**Bagaimana jika (C4)**
- Arus pasut −20 % (perbani): Û³ × 0,51 → h_front turun ~49 % → front bergeser ke perairan lebih dangkal (ke arah pantai); luas teraduk mengecil.
- Kedalaman 2× lebih dalam: perlu arus ∛2 ≈ 1,26× lebih kuat agar tetap teraduk.
- Nilai kritis 2,5 → luas teraduk 38 %; 3,0 → 70 %. Pola ruang sama, hanya garis front bergeser.
- Pemanasan lebih kuat (Q naik): nilai kritis turun → lebih banyak perairan berlapis.

---

## 2. Angin, transpor Ekman, dan w_E

**Konsep (C2)**
- τ = ρ_a C_D |U₁₀| U₁₀ (ρ_a 1,22; C_D 1,3×10⁻³). Dihitung **per jam lalu dirata-rata**, karena τ ∝ U² dan rata-rata dari angin rata-rata akan lebih kecil.
- M_x = τ_y/(ρ_w f), M_y = −τ_x/(ρ_w f); f = 2Ω sin φ **negatif** di belahan selatan → transpor 90° **ke kiri** arah angin.
- Musim timur: angin bertiup **ke** barat laut → transpor Ekman ke **barat daya** → menjauhi pantai selatan Papua (upwelling pantai) dan menuju Australia.
- w_E = (1/ρ_w)[∇×(τ/f)]_z, positif = naik. Membagi dengan f sebelum curl menangani tanda di kedua belahan bumi.

**Membaca hasil (C3)** (`ekman_seasonal_summary.csv`)
- |τ| domain: 0,096 N/m² (Jun–Agu) vs 0,055 (Des–Feb), hampir 2×. |M| Jun–Agu ±4,6 m²/s.
- Menjauhi pantai selatan Papua: +3,68 m²/s (Jun–Agu) vs −1,71 (Des–Feb, menuju pantai). w_E pantai Papua +2,3 m/hari (Jun–Agu).
- Tegak lurus isobath 200 m (tepi paparan): hanya +0,33 m²/s → Ekman lokal lemah di tepi paparan barat Aru.
- Analisis skala B1: U₁₀ 7,6 m/s → |M| ≈ 4,7 m²/s; data 4,6 m²/s.

**Bagaimana jika (C4)**
- Angin +10 % → τ dan M +21 %; angin +20 % → +44 %.
- Angin berbalik (monsun barat, ke tenggara) → transpor ke timur laut → menuju pantai Papua → downwelling pantai (w_E pantai Papua Des–Feb −0,99 m/hari).
- Lintang lebih dekat ekuator (|f| kecil) → M membesar untuk τ yang sama; teori Ekman tidak berlaku tepat di ekuator.
- Mengapa klorofil tepi paparan naik ×3 padahal Ekman lokal kecil? Kämpf (2016): arus bawah membawa air lereng Laut Banda (upwelling bukan Ekman lokal).

---

## 3. Stratifikasi φ

**Konsep (C2)**
- φ = (1/H)∫₋H⁰(ρ̄ − ρ)gz dz: energi per m³ untuk mengaduk kolom air sampai homogen. φ = 0 teraduk penuh; makin besar makin berlapis.
  Contoh: 90 J/m³ setara mengangkat tiap m³ air ±9 mm.
- ρ dari TEOS-10 (SA, CT, p) dengan gsw. z negatif ke bawah.

**Membaca hasil (C3)** (`pea_timeseries.csv`)
- Klimatologi: zona teraduk 12–30, front 21–55, berlapis 178–318 J/m³ → prediksi H3 no. 4 sesuai.
- Tepi paparan (222 m teratas): 1244 (Des–Feb) → 981 J/m³ (Jun–Agu): stratifikasi atas melemah di musim timur.
- Keterbatasan: GLORYS hanya diunduh 0–222 m; ±6 % sel lebih dalam.

**Bagaimana jika (C4)**
- Termoklin naik 30 m lebih dangkal: air dingin kaya nutrien lebih mudah terangkat/teraduk ke lapisan bercahaya → klorofil cenderung naik; φ kolom penuh tetap besar tetapi
  angin lebih mudah mengaduk lapisan atas.
- Angin lebih kencang: pengadukan angin (∝ W³/h) bertambah → φ zona front/berlapis tipis turun.

---

## 4. Muka laut dan setup monsun

**Konsep (C2)**
- Setup: keseimbangan gradien tekanan dan tegangan angin di perairan dangkal: ρgh ∂η/∂x = τ → Δη ≈ τL/(ρgh). Dangkal (h kecil) → setup besar.
- SLA bukan hanya setup: ada pasut sisa, sirkulasi regional (Arlindo), gelombang Kelvin, efek sterik.

**Membaca hasil (C3)** (`sla_harmonic_regions.csv`, `sla_setup.csv`, `psmsl_saumlaki_seasonal.csv`)
- Amplitudo tahunan SLA ±15 cm (zona teraduk 19 cm, paparan timur 24 cm); tinggi Jan–Feb, rendah Jun–Sep.
- PSMSL Saumlaki vs SLA: siklus musiman r = 0,96.
- Setup: SLA barat − timur −12,4 cm (Des–Feb) dan +9,9 cm (Jun–Agu) → ayunan 22,3 cm vs teori 19,8 cm, arah sesuai
  (angin tenggara menumpuk air di sisi barat/hilir).

**Bagaimana jika (C4)**
- Paparan 2× lebih dangkal → setup 2×. Angin +20 % → τ +44 % → setup +44 %.

---

## 5. Klorofil, SST, dan uji klaim

**Konsep (C2)**
- Mengapa SST dingin saja bukan bukti upwelling? Di Arafura SST turun ±2,8 °C merata di semua zona pada musim timur: itu pendinginan musiman skala besar
  (angin kencang, udara kering dari Australia), bukan sinyal lokal.
- Korelasi ≠ sebab-akibat; sel bertetangga tidak independen.
- Klorofil satelit di perairan keruh bisa bias tinggi (sedimen, bahan organik terlarut).

**Membaca hasil (C3)** (`claim_region_table.csv`, `claim_increase_share.csv`, `claim_spatial_corr.csv`, `claim_interannual_corr.csv`)
- Rasio Jun–Agu/Des–Feb: tepi paparan 3,1×, berlapis 1,9×, front 1,7×, teraduk 1,0×.
- Sumbangan kenaikan absolut: front 60 % (luas 32 %), berlapis 31 %, tepi paparan 9 %, teraduk 7 %.
- Spasial: log klorofil Jun–Agu vs log₁₀(h/U³) ρ = −0,41; rasio kenaikan vs w_E ρ = 0,03 (tidak cocok); vs φ ρ = 0,61.
- Antartahun tepi paparan: klorofil vs SST ρ = −0,90, vs τ ρ = 0,62; zona teraduk vs τ ρ = 0,13.
- Lag-korelasi τ → klorofil tepi paparan: r 0,70 (lag 0), 0,73 (lag 1 bulan).

**Tiga bukti putusan (sebut dengan layer/berkasnya)**
1. Layer "Rasio klorofil timur/barat": kenaikan relatif terbesar di zona tanpa pengadukan pasut, mengikuti angin antartahun → bagian upwelling benar.
2. Layer "Klorofil-a" + garis front pasut: klorofil tertinggi di sisi teraduk dan kenaikan absolut terbesar di pita front → pasut berperan.
3. w_E tidak cocok dengan pola kenaikan dan SST turun merata → upwelling yang terjadi tidak sepenuhnya Ekman lokal.

**Di mana teori sederhana gagal** — (1) h/U³ M2 saja 13 % vs semua konstituen 53 %; (2) Ekman lokal tidak menjelaskan kenaikan di tepi paparan;
(3) nilai kritis 2,7 dari perairan beriklim sedang.

---

## 6. Skenario H8 (El Niño/IOD+ vs La Niña/IOD−)

- Aturan: 3 tahun tertinggi dan terendah ONI + DMI rata-rata Jun–Agu → hangat 2015, 2019, 2023; dingin 2016, 2021, 2022 (`h8_years.csv`).
  *Kenapa 2017 tidak masuk?* Indeks gabungan 0,57, peringkat ke-4 (2019: 0,93).
- Uji B1: rasio U₁₀ hangat/dingin 1,088 → prediksi rasio τ 1,184; data 1,155.
- Tepi paparan (hangat − dingin): |τ| +23 %, |M| +24 %, SST −1,2 °C, SLA −12,8 cm, φ −8 %, klorofil ×1,37. Zona teraduk klorofil ×0,95; berlapis ×0,86.
- Tafsiran: selisih terpusat di tepi paparan → angin/upwelling di sana lebih kuat; pasut menjaga pesisir subur di kedua kelompok (pasut sebagai kontrol).
- Keterbatasan: hanya 3 tahun per kelompok, nilai tahunan klorofil tumpang tindih; 2019 hangat terutama karena IOD+.

---

## 7. Stasiun Saumlaki dan pengolahan data

- Kenapa Saumlaki? Stasiun per jam terdekat yang tersedia; Dobo/Merauke tidak ada. Di luar domain (131,3° BT), jadi dipakai untuk validasi TPXO dan siklus muka laut.
- QC: 992 jam di luar 0–4 m dibuang (termasuk nilai negatif), 6 spike; 2022–2024 kosong; pasut menjelaskan 98 % varians.
- Spektrum: puncak diurnal (~1 siklus/hari) dan semidiurnal (~2 siklus/hari) sama-sama penting → pasut campuran.
- Filter Godin: rata-rata bergerak 24-24-25 jam untuk membuang sisa pasut dari residu.

---

## 8. Pertanyaan yang sering dipakai dosen untuk menjebak
- "Kalau pasut sama tiap tahun, kenapa klorofil zona teraduk berubah antartahun?" → berubahnya kecil (×0,95 pada H8); variasi antartahun dari angin/iklim, bukan pasut.
- "Bukankah klorofil tinggi di pesisir Papua karena upwelling Ekman pantai?" → transpor Ekman memang menjauhi pantai Papua di musim timur, tetapi klorofil di zona itu
  hampir sama tinggi pada musim barat (rasio 1,0) saat transpor menuju pantai; jadi tingkat tinggi itu tidak bergantung musim angin.
- "Angka dashboard diketik?" → tidak; semua dibaca dari `data/processed/` hasil skrip `scripts/`; jalankan `python run_all.py`.
- "Apakah prediksi H3 diubah?" → tidak; analisis skala tambahan diberi label "dilengkapi setelah proposal H3".

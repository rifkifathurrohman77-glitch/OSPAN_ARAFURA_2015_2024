# Persiapan Tanya Jawab — Bagian Pasut
*Untuk semua anggota. Latih dijawab tanpa catatan, dengan sketsa di papan.*

## C2 — Konsep

**1. Apa arti h/U³ secara fisis?**
Laju kerja arus pasut di dasar (gesekan) sebanding dengan ρ·C_D·|u|³. Energi itu dipakai untuk mengaduk kolom
setebal h, sedangkan pemanasan matahari terus menstratifikasi. Kolom teraduk bila energi pengadukan per satuan
kedalaman cukup besar, yaitu U³/h besar atau h/U³ kecil. Jadi h/U³ adalah perbandingan "kedalaman yang harus
diaduk" terhadap "tenaga pengaduk".

**2. Kenapa U dipangkatkan tiga?**
Tegangan dasar sebanding U², dan daya (tegangan × kecepatan) sebanding U³.

**3. Apa itu front pasut dan kenapa produktif?**
Batas antara air teraduk (nutrien tinggi tetapi fitoplankton teraduk keluar dari zona cahaya) dan air berlapis
(cahaya cukup tetapi nutrien habis di lapisan atas). Di front, keduanya tersedia sehingga klorofil sering tinggi.

**4. Kenapa front bergeser antara purnama dan perbani?**
Saat purnama, M2 dan S2 sefase sehingga U ≈ M2 + S2, lebih besar, dan zona teraduk meluas ke perairan yang lebih
dalam. Saat perbani U ≈ M2 − S2 dan front mundur ke perairan dangkal. Siklusnya 14,8 hari.

**5. Apa itu titik amfidromik?**
Titik dengan amplitudo konstituen tertentu ≈ 0. Garis fase berputar mengelilinginya. M2 di Arafura punya
amfidromik sekitar 136,7° BT, 6,3° LS.

**6. Bagaimana membaca Formzahl?**
F = (K1+O1)/(M2+S2). Di bawah 0,25 semidiurnal, 0,25–1,5 campuran condong ganda, 1,5–3 campuran condong tunggal,
di atas 3 diurnal.

## C3 — Membaca hasil sendiri

- **"Dari mana angka 53 %?"** Persentase luas perairan domain 133–141° BT, 10–5° LS dengan log₁₀(h/U_eq³) < 2,7.
  U_eq dihitung dari prediksi arus 6 konstituen TPXO10 tiap 30 menit sepanjang 2024.
- **"Kenapa M2 saja memberi 13 %?"** Karena arus diurnal (K1, O1) diabaikan, padahal di Arafura besarnya sebanding
  dengan M2.
- **"Bagaimana U didapat dari TPXO?"** TPXO memberi transpor (cm²/s). Transpor dibagi kedalaman menjadi kecepatan
  rata-rata kedalaman, lalu dihitung sumbu mayor elipsnya.
- **"Kenapa kedalaman dari TPXO, bukan GEBCO?"** Supaya h konsisten dengan transpor yang dibagi kedalaman di model
  yang sama.

## C4 — Bagaimana jika

| Perubahan | Arah | Alasan |
|---|---|---|
| Arus pasut melemah 20 % | front bergeser ke perairan lebih dangkal, luas teraduk turun | h/U³ naik (U³ turun ±49 %) |
| Kedalaman 2× lipat | lebih mudah berlapis | h/U³ naik 2× (+0,3 dalam log) |
| Pemanasan permukaan lebih kuat | nilai kritis turun, zona teraduk menyempit | butuh energi lebih besar untuk melawan stratifikasi |
| Angin kencang musim timur | zona teraduk meluas melebihi prediksi h/U³ | angin menambah energi pengadukan dari permukaan |
| Saat purnama | front maju ke perairan dalam (median ±13 km) | U ≈ M2 + S2 |

## Jebakan yang mungkin ditanyakan
- *"Kalau pasut sama setiap tahun, apakah pasut bisa menjelaskan perbedaan klorofil antartahun?"* Tidak. Pasut
  hanya bisa menjelaskan pola ruang yang tetap dan denyut dua mingguan. Variasi antartahun harus dicari di angin,
  ENSO/IOD, atau upwelling.
- *"Apakah front h/U³ pasti terlihat di SST?"* Tidak selalu. Di tropis kontras suhu kecil dan awan mengganggu citra,
  jadi kecocokan front h/U³ dengan gradien SST harus diuji, bukan diasumsikan.

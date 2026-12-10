# Panduan Deploy: GitHub → Streamlit Cloud → tag v1.0-final

Batas: **H14 pukul 23.59**. Hanya versi dengan tag `v1.0-final` yang dinilai. Perkiraan waktu: 20–30 menit.

## 1. Unggah folder proyek ke GitHub (GitHub Desktop)
1. Pasang **GitHub Desktop** (desktop.github.com), buka, lalu **Sign in to GitHub.com**.
2. Menu **File → Add local repository…** → **Choose…** → pilih folder
   `C:\Users\shelm\Downloads\dashboard_tampilan_awal\dashboard_tampilan_awal\OSPAN_ARAFURA_2015_2024`.
3. Akan muncul tulisan *“This directory does not appear to be a Git repository”*. Klik tautan **create a repository**.
   - Name: `OSPAN_ARAFURA_2015_2024` · Git ignore: **None** (proyek sudah punya `.gitignore`) · License: None → **Create repository**.
4. Di kolom kiri (tab **Changes**), **periksa**: berkas `Klorofil 2015-2025.nc`, `SST 2015-2025.nc`, `Sea Level Anomaly 2015-2025.nc`,
   `ocean physich Monthly 2015-2025.nc`, dan `Kecepatan Angin ….nc` **tidak boleh ada** di daftar. Jika ada, hentikan dan tanyakan.
5. Isi *Summary* di kiri bawah: `Dashboard dan pengolahan lengkap` → klik **Commit to main**.
6. Klik **Publish repository** (bar atas). **Hapus centang “Keep this code private”** (repo harus publik) → **Publish repository**.

## 2. Deploy dashboard di Streamlit Community Cloud
1. Buka **share.streamlit.io** → **Continue with GitHub** (izinkan akses).
2. Klik **Create app** → **Deploy a public app from GitHub**.
3. Repository: `<akun-anda>/OSPAN_ARAFURA_2015_2024` · Branch: `main` · Main file path: `app.py`.
4. **Advanced settings** → Python version **3.11** → Save.
5. (Opsional) App URL: misalnya `ospan-k20-arafura`. Klik **Deploy**. Tunggu 3–8 menit sampai dashboard tampil.
6. Buka tiap panel 1–8; di Panel 2 pilih beberapa layer dan klik peta. Salin URL dashboard (tanpa login) untuk dikumpulkan.

Jika muncul error “ModuleNotFoundError”: pastikan `requirements.txt` ikut ter-commit. Jika peta kosong: muat ulang halaman.

## 3. Kunci versi final dengan tag `v1.0-final`
Cara paling mudah lewat situs GitHub:
1. Buka halaman repo di github.com → di kanan klik **Releases** → **Create a new release** (atau *Draft a new release*).
2. **Choose a tag** → ketik `v1.0-final` → klik **Create new tag: v1.0-final on publish**. Target: `main`.
3. Judul: `v1.0-final` → **Publish release**.

Lakukan langkah 3 **setelah** dashboard dicek dan **sebelum 23.59**. Bila setelah itu ada perbaikan, commit + push lagi lalu
buat tag baru hanya bila dosen mengizinkan (yang dinilai adalah `v1.0-final`).

## 4. Kumpulkan
- URL dashboard Streamlit (publik, tanpa login).
- URL repo GitHub + tag `v1.0-final`.
- Ringkasan teknis PDF: `docs/Ringkasan_Teknis_K20_Arafura.pdf`.

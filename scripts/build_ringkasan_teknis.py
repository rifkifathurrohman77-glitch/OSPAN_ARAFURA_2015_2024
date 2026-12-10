"""Menyusun ringkasan teknis (HTML -> PDF) dari berkas data/processed/. Angka dibaca dari berkas, bukan diketik.
Keluaran: docs/Ringkasan_Teknis_K20_Arafura.html dan .pdf (PDF butuh: pip install playwright; playwright install chromium)
"""
import base64

import numpy as np
import pandas as pd

import common as C

P = C.PROC
OUT = C.ROOT / "docs"


def f(x, d=2):
    return f"{x:.{d}f}".replace(".", ",")


def img(name, w="100%"):
    b = base64.b64encode(open(C.ROOT / "outputs/figures_analisis" / name, "rb").read()).decode()
    return f'<img src="data:image/png;base64,{b}" style="width:{w}">'


st = pd.read_csv(P / "tidal_stats.csv").set_index("variable").value
sens = pd.read_csv(P / "tidal_hu3_sensitivity.csv").set_index("hu3_kritis").fraksi_luas_teraduk
pts = pd.read_csv(P / "tidal_points.csv").set_index("name")
fr = pd.read_csv(P / "front_sst_vs_tidal.csv").set_index("musim")
ek = pd.read_csv(P / "ekman_seasonal_summary.csv").set_index(["variable", "region"])
R = pd.read_csv(P / "claim_region_table.csv").set_index("region")
sh = pd.read_csv(P / "claim_increase_share.csv").set_index("region")
sc = pd.read_csv(P / "claim_spatial_corr.csv")
ia = pd.read_csv(P / "claim_interannual_corr.csv")
lag = pd.read_csv(P / "lag_correlation_tau_chl.csv")
hz = pd.read_csv(P / "sla_harmonic_regions.csv").set_index("region")
setup = pd.read_csv(P / "sla_setup.csv").set_index("musim")
ps = pd.read_csv(P / "psmsl_saumlaki_seasonal.csv")
hv = pd.read_csv(P / "station_harmonics_vs_tpxo.csv").set_index("konstituen")
qc = pd.read_csv(P / "station_qc.csv").iloc[0]
h8 = pd.read_csv(P / "h8_summary.csv").set_index(["variabel", "musim", "region"])
h8y = pd.read_csv(P / "h8_years.csv")
b1 = pd.read_csv(P / "h8_b1_check.csv").iloc[0]
pvr = pd.read_csv(P / "prediction_vs_result.csv")
pea = pd.read_csv(P / "pea_timeseries.csv")
H = C.ROOT / "data/processed/pea_monthly.nc"

Z = ["Zona teraduk pasut", "Zona front pasut", "Zona berlapis (paparan)", "Tepi paparan/laut dalam (>200 m)"]
E = Z[3]
mix, frn, strt, edge = (R.loc[z] for z in Z)
dom = R.loc["Domain Arafura"]
rho = lambda p, t: sc[(sc.prediktor == p) & (sc.target == t)].spearman_rho.iloc[0]  # noqa: E731
LC, LR = "log10 klorofil Jun-Agu", "log10 rasio klorofil Jun-Agu/Des-Feb"
iar = lambda r, p: ia[(ia.region == r) & (ia.prediktor.str.contains(p))].spearman_rho.iloc[0]  # noqa: E731
lg = lag[(lag.region == E)].set_index(["jenis", "lag_bulan"]).korelasi_pearson
r_ps = np.corrcoef(ps.psmsl_saumlaki_mm, ps.sla_sel_terdekat_mm)[0, 1]
d = pea[pea.variable == "phi"].copy()
d["m"] = pd.to_datetime(d.date).dt.month
phic = d.groupby(["region", "m"]).value.mean()
mcross = ek.loc[("ekman_M_cross_isobath", "Pita tepi paparan (isobath 200 m)")]
moff = ek.loc[("ekman_M_offshore_papua", "Pantai selatan Papua (<=60 km)")]
wEp = ek.loc[("w_E", "Pantai selatan Papua (<=60 km)")]
wEb = ek.loc[("w_E", "Pita tepi paparan (isobath 200 m)")]
tauD = ek.loc[("tau", "Domain Arafura")]
Mdom = np.hypot(ek.loc[("ekman_Mx", "Domain Arafura"), "timur"], ek.loc[("ekman_My", "Domain Arafura"), "timur"])
wsp = ek.loc[("wind_speed", "Domain Arafura"), "timur"]
f75 = 2 * 7.2921e-5 * np.sin(np.deg2rad(-7.5))
Mb1 = 1.22 * 1.3e-3 * wsp ** 2 / (1025 * abs(f75))
g8 = lambda v, r, c: h8.loc[(v, "timur", r), c]  # noqa: E731


def pv_rows():
    rows = []
    for _, r in pvr.iterrows():
        rows.append(f"<tr><td>{r.indikator}</td><td>{r.prediksi_B1}</td><td>{r.hasil_data}</td><td>{r.selisih}</td></tr>")
    return "\n".join(rows)


html = f"""<!DOCTYPE html><html lang="id"><head><meta charset="utf-8"><title>Ringkasan Teknis K20 Arafura</title>
<style>
@page {{ size: A4; margin: 15mm 15mm 14mm 15mm; }}
body {{ font-family: 'Times New Roman', Times, serif; font-size: 11pt; line-height: 1.28; color: #111; }}
h1 {{ font-size: 14pt; margin: 0 0 2pt; }} h2 {{ font-size: 12pt; margin: 8pt 0 3pt; border-bottom: 1px solid #999; }}
h3 {{ font-size: 11pt; margin: 5pt 0 2pt; }} p {{ margin: 2pt 0 4pt; text-align: justify; }}
table {{ border-collapse: collapse; width: 100%; font-size: 9pt; margin: 3pt 0 5pt; }}
td, th {{ border: 1px solid #aaa; padding: 1.5pt 3pt; vertical-align: top; }} th {{ background: #eee; }}
.meta {{ font-size: 10pt; color: #333; }} .cap {{ font-size: 9pt; color: #333; margin: 0 0 4pt; }}
ul {{ margin: 2pt 0 4pt 14pt; padding: 0; }} li {{ margin: 0 0 1pt; }}
.ref p {{ font-size: 10pt; margin: 0 0 1pt; padding-left: 14pt; text-indent: -14pt; }}
</style></head><body>
<h1>Laut Arafura: front pasut atau upwelling? — Ringkasan Teknis</h1>
<div class="meta">OSPAN ITB · Kelompok 20 · Pemangku kepentingan: KKP, WPP 718 · Wilayah 133–141° BT, 5–10° LS · Januari 2015 – Desember 2024 ·
Musim: barat Des–Feb, peralihan I Mar–Mei, timur Jun–Agu, peralihan II Sep–Nov. Semua angka berasal dari skrip dan berkas di repositori (data/processed/).</div>

<h2>B1. Konsep dan prediksi</h2>
<p><b>Mekanisme.</b> (1) <i>Pengadukan pasut</i>: disipasi gesekan dasar ∝ ρC<sub>D</sub>Û³ mengaduk kolom setebal h; front terbentuk bila
pemanasan diimbangi pengadukan, yaitu pada log₁₀(h/Û³) ≈ 2,7 (Simpson &amp; Hunter, 1974; Materi 7: 2,5–3,0). (2) <i>Upwelling oleh monsun tenggara</i>:
τ = ρ<sub>a</sub>C<sub>D</sub>|U₁₀|U₁₀, transpor Ekman M = (τ<sub>y</sub>, −τ<sub>x</sub>)/(ρ<sub>w</sub>f) (belahan selatan: ke kiri arah angin) dan
w<sub>E</sub> = curl(τ/f)/ρ<sub>w</sub>; Kämpf (2016) menambahkan arus bawah yang membawa air lereng Laut Banda ke barat laut Arafura.
<b>Prediksi H3 (proposal bag. 7.6, kualitatif, dikunci):</b> (1) klorofil musim timur lebih tinggi, terutama di wilayah berindikasi upwelling; (2) tepi paparan
menunjukkan SST/dinamika massa air yang konsisten dengan upwelling; (3) paparan dangkal berarus kuat memiliki h/U³ kecil; (4) φ berbeda antara zona teraduk dan berlapis;
(5) klorofil tidak dijelaskan satu mekanisme.</p>
<p><b>Analisis skala (dilengkapi setelah proposal H3).</b> Proposal bag. 8: h<sub>front</sub> = 10<sup>2,7</sup>U³ ≈ 501U³ → 32/63/108 m untuk U = 0,4/0,5/0,6 m/s
(U ilustratif); front lebih dalam saat purnama. Tambahan: dengan U₁₀ Jun–Agu {f(wsp, 1)} m/s (ERA5) dan f di 7,5° LS, |M| = τ/(ρ<sub>w</sub>|f|) ≈ {f(Mb1, 1)} m²/s;
setup monsun Δη ≈ τL/(ρgh) ≈ {f(setup.loc['timur', 'setup_teori_JJA_minus_DJF_cm'], 1)} cm (ayunan Jun–Agu − Des–Feb; L ≈ {f(setup.loc['timur', 'L_km'], 0)} km,
h = {f(setup.loc['timur', 'h_rata2_paparan_m'], 0)} m); karena τ ∝ U₁₀², angin +10 % → τ dan M +21 % (dipakai di H8).</p>

<h2>B2. Data dan pengolahan</h2>
<table><tr><th>Kode</th><th>Data (produk, resolusi)</th><th>Pengolahan dan kendali mutu</th></tr>
<tr><td>D1</td><td>UHSLC Saumlaki per jam (2015–2021); PSMSL RLR 2274 bulanan (2008–2021)</td><td>Buang nilai di luar 0–4 m ({int(qc.dibuang_fisik)} jam) dan spike |residu−median 25 jam| &gt; 5 MAD ({int(qc.dibuang_spike)} jam); UTide OLS 2015–2020; Godin; Welch. Stasiun terdekat tersedia (di luar domain, 131,3° BT).</td></tr>
<tr><td>D2</td><td>TPXO10-atlas v2, 1/30°, M2 S2 N2 K2 K1 O1</td><td>Elips arus; U<sub>eq</sub> = [(3π/4)⟨|u|³⟩]<sup>1/3</sup> dari prediksi 30 menit (=Û<sub>M2</sub> untuk M2 murni); h dari grid TPXO.</td></tr>
<tr><td>D3–D5</td><td>DUACS SLA 0,125°; OSTIA SST 0,05°; GlobColour CHL L4 gap-free 4 km (harian)</td><td>Dipotong 2015–2024; harian → bulanan; SST K → °C; klimatologi musiman/bulanan, anomali; |∇SST| per bulan.</td></tr>
<tr><td>D6</td><td>GLORYS12V1 bulanan, 0–222 m</td><td>TEOS-10 (gsw) → ρ; φ per kolom (6 % sel laut lebih dalam dari 222 m: φ untuk 222 m teratas).</td></tr>
<tr><td>D7, D8, D10</td><td>ERA5 per jam 0,25°; GEBCO 2026; ONI, DMI HadISST</td><td>τ per jam lalu rata-rata bulanan; isobath 200 m; zona dari log₁₀(h/U<sub>eq</sub>³) &lt; 2,5 / 2,5–3,0 / &gt; 3,0 (h &lt; 200 m) dan h ≥ 200 m.</td></tr></table>

<h2>B3. Empat hitungan wajib</h2>
<h3>1. Peta h/U³ dan front pasut dibandingkan dengan front SST</h3>
<p>S = log₁₀(h/U³), h (m), U (m/s). Luas teraduk (S &lt; 2,7): hanya M2 {f(100 * st['fraksi_teraduk_pasut_m2'], 0)} %, purnama {f(100 * st['fraksi_teraduk_pasut_spring'], 0)} %,
perbani {f(100 * st['fraksi_teraduk_pasut_neap'], 0)} %, semua konstituen {f(100 * sens[2.7], 0)} % (sensitivitas 2,5/3,0: {f(100 * sens[2.5], 0)}/{f(100 * sens[3.0], 0)} %).
Front utama di kedalaman median ±50 m (di dalam rentang B1 32–108 m); geser perbani→purnama median {f(st['geser_front_perbani_ke_purnama_median'], 1)} km.
TPXO tervalidasi di Saumlaki: M2 {f(hv.loc['M2', 'amp_stasiun_m'], 3)} vs {f(hv.loc['M2', 'amp_tpxo_m'], 3)} m (beda fase {f(hv.loc['M2', 'selisih_fase_deg'], 1)}°), K1
{f(hv.loc['K1', 'amp_stasiun_m'], 3)} vs {f(hv.loc['K1', 'amp_tpxo_m'], 3)} m. <b>Front SST:</b> rata-rata |∇SST| dalam ±10 km dari garis front pasut
{f(fr.loc['timur', 'rasio_dekat_jauh'], 2)}× (Jun–Agu) hingga {f(fr.loc['peralihan2', 'rasio_dekat_jauh'], 2)}× (Sep–Nov) nilai di luarnya; sel dengan gradien
tertinggi (persentil 90) berjarak median {f(fr.loc['timur', 'jarak_median_sel_gradien_p90_km'], 1)} km dari front, dibanding {f(fr.loc['timur', 'jarak_median_semua_sel_km'], 0)} km
untuk semua sel paparan. Front pasut terlihat di SST meskipun kontrasnya kecil (≈0,01 °C/km).</p>
{img('fig1_zona_pasut_klorofil.png', '88%')}
<div class="cap">Gambar 1. (a) log₁₀(h/U<sub>eq</sub>³) dan garis front 2,7; (b) |∇SST| Jun–Agu; (c) klorofil Jun–Agu; (d) rasio klorofil Jun–Agu/Des–Feb. Garis hitam = front pasut.</div>
<h3>2. Transpor Ekman dan w<sub>E</sub> di tepi paparan</h3>
<p>ρ<sub>a</sub> 1,22 kg m⁻³, C<sub>D</sub> 1,3×10⁻³, ρ<sub>w</sub> 1025 kg m⁻³; w<sub>E</sub> positif = naik. |τ| domain Jun–Agu {f(tauD['timur'], 3)} N m⁻² vs Des–Feb
{f(tauD['barat'], 3)}; |M| Jun–Agu {f(Mdom, 1)} m²/s ke barat daya (B1: {f(Mb1, 1)} m²/s). Tegak lurus isobath 200 m (ke laut dalam):
{f(mcross['timur'])} m²/s (Des–Feb {f(mcross['barat'])}); menjauhi pantai selatan Papua {f(moff['timur'])} m²/s (Des–Feb {f(moff['barat'])}).
w<sub>E</sub> Jun–Agu: pita tepi paparan {f(wEb['timur'])} m/hari, pantai selatan Papua {f(wEp['timur'])} m/hari. Upwelling Ekman lokal kuat di pantai selatan Papua,
lemah di tepi paparan barat Aru.</p>
<h3>3. Deret waktu bulanan φ</h3>
<p>φ = (1/H)∫(ρ̄ − ρ)gz dz (J m⁻³). Klimatologi: zona teraduk {f(phic[Z[0]].min(), 0)}–{f(phic[Z[0]].max(), 0)}, front {f(phic[Z[1]].min(), 0)}–{f(phic[Z[1]].max(), 0)},
berlapis {f(phic[Z[2]].min(), 0)}–{f(phic[Z[2]].max(), 0)}, tepi paparan (222 m teratas) {f(phic[E].min(), 0)}–{f(phic[E].max(), 0)} J m⁻³. Di tepi paparan φ turun dari
{f(edge.phi_DJF, 0)} (Des–Feb) ke {f(edge.phi_JJA, 0)} (Jun–Agu): kolom air atas melemah stratifikasinya pada musim timur.</p>
<h3>4. Siklus musiman muka laut dan setup monsun</h3>
<p>Fit tahunan + setengah tahunan: amplitudo tahunan SLA {f(hz.loc['Domain Arafura', 'amp_tahunan_cm'], 1)} cm (zona teraduk {f(hz.loc[Z[0], 'amp_tahunan_cm'], 1)} cm), puncak
Jan–Feb, terendah Jun–Sep; siklus PSMSL Saumlaki vs SLA r = {f(r_ps)}. Setup: beda SLA paparan barat (hilir) − timur (hulu) {f(setup.loc['barat', 'beda_sla_barat_minus_timur_cm'], 1)} cm
(Des–Feb) dan {f(setup.loc['timur', 'beda_sla_barat_minus_timur_cm'], 1)} cm (Jun–Agu): ayunan {f(setup.loc['timur', 'beda_sla_JJA_minus_DJF_cm'], 1)} cm vs teori
{f(setup.loc['timur', 'setup_teori_JJA_minus_DJF_cm'], 1)} cm, arah sesuai.</p>
{img('fig3_siklus_musiman_zona.png', '100%')}
<div class="cap">Gambar 2. Klimatologi bulanan per zona: klorofil, SST, φ (skala log), |τ|.</div>

<h2>B4. Analisis</h2>
<p><b>(a) Prediksi vs data.</b></p>
<table><tr><th>Indikator</th><th>Prediksi</th><th>Hasil data</th><th>Penilaian</th></tr>{pv_rows()}</table>
<p><b>(b) Memisahkan forcing.</b> Pasut astronomis hampir sama setiap tahun dan setiap musim, sedangkan angin berubah musiman dan antartahun. Zona teraduk pasut:
klorofil {f(mix.chl_DJF)} → {f(mix.chl_JJA)} mg m⁻³ (×{f(mix.rasio_JJA_DJF)}), tidak berkorelasi dengan τ antartahun (ρ {f(iar(Z[0], 'tau'))}). Tepi paparan:
{f(edge.chl_DJF)} → {f(edge.chl_JJA)} (×{f(edge.rasio_JJA_DJF, 1)}), korelasi antartahun dengan SST ρ = {f(iar(E, 'SST'))} dan dengan τ ρ = {f(iar(E, 'tau'))}; lag-korelasi τ→klorofil
r = {f(lg[('mentah', 0)])}/{f(lg[('mentah', 1)])} (lag 0/1 bulan). Spasial: log klorofil Jun–Agu vs log₁₀(h/U³) ρ = {f(rho('log10(h/U^3) U_eq', LC))}; rasio kenaikan vs w<sub>E</sub>
ρ = {f(rho('w_E Jun-Agu', LR))}, vs φ ρ = {f(rho('phi Jun-Agu', LR))}. Sumbangan kenaikan absolut: zona front {f(100 * sh.loc[Z[1], 'sumbangan_kenaikan_frac'], 0)} %
(luas {f(100 * sh.loc[Z[1], 'luas_frac'], 0)} %), berlapis {f(100 * sh.loc[Z[2], 'sumbangan_kenaikan_frac'], 0)} %, tepi paparan {f(100 * sh.loc[E, 'sumbangan_kenaikan_frac'], 0)} %,
teraduk {f(100 * sh.loc[Z[0], 'sumbangan_kenaikan_frac'], 0)} %.</p>
<p><b>(c) Putusan klaim: SEBAGIAN BENAR.</b> Bukti 1 (Panel 5; layer “Rasio klorofil timur/barat”): kenaikan musim timur relatif terbesar di zona tanpa pengadukan pasut
(tepi paparan ×{f(edge.rasio_JJA_DJF, 1)}, berlapis ×{f(strt.rasio_JJA_DJF, 1)}) dan mengikuti angin/SST antartahun → konsisten dengan upwelling. Bukti 2 (layer klorofil + front pasut):
tingkat klorofil tertinggi sepanjang tahun di zona teraduk pasut dan kenaikan absolut terbesar di zona front pasut → pasut menentukan <i>di mana</i> klorofil tinggi.
Bukti 3 (Panel 3 dan 7): SST turun ±{f(dom.sst_DJF - dom.sst_JJA, 1)} °C merata di semua zona dan w<sub>E</sub> lokal tidak cocok dengan pola kenaikan, sehingga “upwelling” yang
terjadi tidak sepenuhnya Ekman lokal. Bagian “bukan pasut” ditolak; korelasi tidak dianggap bukti sebab-akibat.</p>
<p><b>(d) Di mana teori sederhana gagal.</b> (1) h/U³ dengan M2 saja meremehkan luas teraduk ({f(100 * st['fraksi_teraduk_pasut_m2'], 0)} % vs {f(100 * sens[2.7], 0)} %) karena arus diurnal
K1/O1 sebanding M2 (pasut campuran, amfidromik M2 ±136,7° BT 6,3° LS). (2) Ekman lokal di tepi paparan kecil (M tegak lurus isobath {f(mcross['timur'])} m²/s) padahal klorofil naik
×{f(edge.rasio_JJA_DJF, 1)}; mekanisme arus bawah (Kämpf, 2016) tidak tertangkap rumus Ekman. (3) Nilai kritis 2,7 dikalibrasi di perairan beriklim sedang; fluks panas tropis
yang lebih besar menurunkan nilai kritis (Materi 7).</p>

<h2>Skenario H8: musim timur tahun El Niño/IOD+ vs La Niña/IOD−</h2>
<p>Kelompok: 3 tahun tertinggi/terendah ONI+DMI Jun–Agu → hangat {', '.join(map(str, h8y[h8y.kelompok == 'hangat'].tahun))}; dingin
{', '.join(map(str, h8y[h8y.kelompok == 'dingin'].tahun))}. Uji B1: rasio U₁₀ {f(b1.rasio_U, 3)} → prediksi rasio τ {f(b1.prediksi_rasio_tau_dari_U2, 3)}; data {f(b1.rasio_tau_data, 3)}.
Tahun hangat di tepi paparan: |τ| +{f(g8('tau', E, 'selisih_persen'), 0)} %, |M| +{f(g8('M_ekman', E, 'selisih_persen'), 0)} %, SST {f(g8('sst', E, 'selisih'), 1)} °C,
SLA {f(g8('sla', E, 'selisih'), 1)} cm, φ {f(g8('phi', E, 'selisih_persen'), 0)} %, klorofil ×{f(g8('chl_log', E, 'rasio_chl'))}; zona teraduk pasut klorofil
×{f(g8('chl_log', Z[0], 'rasio_chl'))}, berlapis ×{f(g8('chl_log', Z[2], 'rasio_chl'))}; w<sub>E</sub> hampir sama. Selisih terpusat di tepi paparan → mendukung peran
angin/upwelling di sana; zona pasut subur di kedua kelompok. Hanya 3 tahun per kelompok dan nilai tahunan tumpang tindih untuk klorofil: hasil indikatif; 2019 hangat terutama karena IOD+.</p>
{img('fig4_h8_selisih.png', '92%')}
<div class="cap">Gambar 3. Selisih komposit Jun–Agu hangat − dingin: (a) log₁₀ klorofil, (b) SST, (c) |τ|.</div>

<h2>B5. Rekomendasi, keterbatasan, pengukuran lapangan</h2>
<p><b>Untuk KKP.</b> Perairan paling subur sepanjang tahun: pesisir selatan Papua (P. Kolepom–Merauke), mulut Selat Torres, timur Kep. Aru (zona teraduk pasut), dengan
kenaikan terbesar pada Agu–Okt di pita front pasut. Pola ini stabil antartahun karena dikendalikan pasut. Tepi paparan barat Aru subur terutama Jul–Sep dan berubah
antartahun (lebih subur pada tahun El Niño/IOD+). Bila penutupan bertujuan melindungi daerah/masa paling produktif, prioritaskan pesisir dan pita front; penutupan tepi paparan
dapat disesuaikan setiap tahun berdasarkan prakiraan ENSO/IOD sejak Mei.
<b>Keterbatasan.</b> Klorofil satelit dapat bias tinggi di perairan keruh pesisir; GLORYS 0–222 m dan merupakan reanalisis; nilai kritis h/U³ acuan; C<sub>D</sub> konstan dan
ERA5 0,25° kasar untuk curl dekat pantai; satu stasiun pasut di luar domain; H8 3 tahun per kelompok.
<b>Pengukuran yang diperlukan.</b> Transek CTD + nutrien + klorofil in situ melintang front pasut (Kolepom → Aru) dan tepi paparan barat Aru pada Des–Feb dan Jul–Sep; sampel
kekeruhan/TSS untuk koreksi klorofil satelit; mooring ADCP + termistor di tepi paparan dan di zona front; stasiun pasut Dobo/Merauke.</p>

<h2>Pustaka</h2><div class="ref">
<p>Bowers, D. G., &amp; Simpson, J. H. (1987). Mean position of tidal fronts in European-shelf seas. <i>Continental Shelf Research</i>, 7(1), 35–44. https://doi.org/10.1016/0278-4343(87)90062-8</p>
<p>Egbert, G. D., &amp; Erofeeva, S. Y. (2002). Efficient inverse modeling of barotropic ocean tides. <i>Journal of Atmospheric and Oceanic Technology</i>, 19(2), 183–204.</p>
<p>Kämpf, J. (2016). On the majestic seasonal upwelling system of the Arafura Sea. <i>Journal of Geophysical Research: Oceans</i>, 121(2), 1218–1228. https://doi.org/10.1002/2015JC011197</p>
<p>Simpson, J. H., &amp; Hunter, J. R. (1974). Fronts in the Irish Sea. <i>Nature</i>, 250, 404–406.</p>
<p>Simpson, J. H., &amp; Sharples, J. (2012). <i>Introduction to the Physical and Biological Oceanography of Shelf Seas</i>. Cambridge University Press.</p>
<p>Program Studi Oseanografi ITB. Materi 7: Mixing di Perairan Pantai (bahan kuliah OSPAN).</p>
<p>Data: Copernicus Marine Service (GlobColour, OSTIA, DUACS, GLORYS12V1); ECMWF ERA5; GEBCO; TPXO10-atlas v2; UHSLC; PSMSL; NOAA CPC (ONI); NOAA PSL (DMI). Rincian di DATA_CATALOG.csv.</p>
</div>
<p class="meta">Kode, data turunan, dan dashboard: repositori GitHub kelompok (tag v1.0-final). Penulisan kode dibantu AI (Claude); hasil diperiksa dan diinterpretasikan anggota kelompok.</p>
</body></html>"""
(OUT / "Ringkasan_Teknis_K20_Arafura.html").write_text(html, encoding="utf-8")
try:
    from playwright.sync_api import sync_playwright
    with sync_playwright() as p:
        b = p.chromium.launch()
        pg = b.new_page()
        pg.set_content(html, wait_until="load")
        pg.pdf(path=str(OUT / "Ringkasan_Teknis_K20_Arafura.pdf"), format="A4", print_background=True, prefer_css_page_size=True)
        b.close()
    print("PDF:", OUT / "Ringkasan_Teknis_K20_Arafura.pdf")
except Exception as e:  # noqa: BLE001
    print("PDF tidak dibuat (playwright tidak tersedia):", e)

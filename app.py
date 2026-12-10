"""Dashboard WebGIS OSPAN Kelompok 20 — Laut Arafura (2015–2024).
Semua angka dibaca dari data/processed/ (hasil skrip di scripts/). Tidak ada angka hasil yang diketik tangan.
Jalankan: streamlit run app.py
"""
import json
import math
from pathlib import Path

import folium
import matplotlib
import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import rasterio
import streamlit as st
from branca.colormap import LinearColormap
from streamlit_folium import st_folium

matplotlib.use("Agg")
from matplotlib import colormaps  # noqa: E402

ROOT = Path(__file__).resolve().parent
PROC = ROOT / "data" / "processed"
RAST = PROC / "rasters"
TRAS = PROC / "tidal_rasters"

st.set_page_config(page_title="OSPAN K20 · Laut Arafura", layout="wide")
st.markdown("""
<style>
.block-container{padding-top:1.2rem;max-width:1450px}
.hero{padding:1.1rem 1.4rem;border-radius:14px;background:#0b3a53;color:#fff;margin-bottom:.6rem}
.hero h1{color:#fff;margin:0;font-size:1.65rem}.hero p{color:#cfe6f0;margin:.3rem 0 0;font-size:.95rem}
.verdict{padding:.9rem 1.1rem;border-left:6px solid #c2410c;background:#fff7ed;border-radius:6px;font-size:1.05rem}
</style>""", unsafe_allow_html=True)

SEASONS = {"timur": "Musim timur (Jun–Agu)", "peralihan2": "Peralihan II (Sep–Nov)",
           "barat": "Musim barat (Des–Feb)", "peralihan1": "Peralihan I (Mar–Mei)"}
MONTHS = ["Jan", "Feb", "Mar", "Apr", "Mei", "Jun", "Jul", "Agu", "Sep", "Okt", "Nov", "Des"]
ZONES = ["Zona teraduk pasut", "Zona front pasut", "Zona berlapis (paparan)", "Tepi paparan/laut dalam (>200 m)"]


# ------------------------------------------------------------------ pembaca data
@st.cache_data
def csv(name):
    p = PROC / name
    return pd.read_csv(p) if p.exists() else None


def need(df, name):
    if df is None:
        st.warning(f"File `data/processed/{name}` belum ada. Jalankan skrip pengolahan (lihat Panel 8).")
        return False
    return True


@st.cache_data
def read_raster(path):
    with rasterio.open(path) as src:
        a = src.read(1).astype("float32")
        b = src.bounds
        tags = src.tags()
    return a, (b.bottom, b.left, b.top, b.right), tags


@st.cache_data
def rgba(path, cmap, vmin, vmax):
    a, _, _ = read_raster(path)
    norm = np.clip((a - vmin) / (vmax - vmin), 0, 1)
    img = (colormaps[cmap](norm) * 255).astype("uint8")
    img[..., 3] = np.where(np.isfinite(a), 215, 0)
    return img


def sample(path, lon, lat):
    a, (s, w, n, e), _ = read_raster(path)
    ny, nx = a.shape
    if not (w <= lon <= e and s <= lat <= n):
        return np.nan
    i = min(int((lon - w) / (e - w) * nx), nx - 1)
    j = min(int((n - lat) / (n - s) * ny), ny - 1)
    return float(a[j, i])


def fmt(x, d=2):
    return "–" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{d}f}".replace(".", ",")


def panel_text(tujuan, metode, interpretasi, keterbatasan, open_=False):
    with st.expander("Tujuan · Metode · Interpretasi · Keterbatasan", expanded=open_):
        st.markdown(f"**Tujuan.** {tujuan}\n\n**Metode.** {metode}\n\n**Interpretasi.** {interpretasi}\n\n**Keterbatasan.** {keterbatasan}")


# ------------------------------------------------------------------ katalog layer peta
def seas_opts(pattern, months=False):
    o = {SEASONS[k]: pattern.format(t=k) for k in SEASONS}
    if months:
        o.update({f"Klimatologi {MONTHS[m - 1]}": pattern.format(t=f"bulan{m:02d}") for m in range(1, 13)})
    return o


LAYERS = {
    "Klorofil-a (log₁₀)": dict(opts=seas_opts("rasters/chl_log_{t}.tif", True), unit="log₁₀(mg m⁻³)", cmap="viridis", vmin=-1.3, vmax=0.8,
                               src="CMEMS GlobColour L4 gap-free 4 km, rata-rata 2015–2024"),
    "Rasio klorofil timur/barat": dict(opts={"Jun–Agu ÷ Des–Feb": "rasters/chl_ratio_timur_barat.tif"}, unit="rasio", cmap="PuOr_r", vmin=0, vmax=4,
                                       src="CMEMS GlobColour, 2015–2024"),
    "Kenaikan klorofil (timur − barat)": dict(opts={"Jun–Agu − Des–Feb": "rasters/chl_increase_timur_minus_barat.tif"}, unit="mg m⁻³",
                                              cmap="RdBu_r", vmin=-1.5, vmax=1.5, src="CMEMS GlobColour, 2015–2024"),
    "SST": dict(opts=seas_opts("rasters/sst_{t}.tif", True), unit="°C", cmap="RdYlBu_r", vmin=25.5, vmax=30.5, src="OSTIA L4 0,05°, 2015–2024"),
    "Gradien SST |∇SST|": dict(opts=seas_opts("rasters/sst_grad_{t}.tif"), unit="°C/km", cmap="magma", vmin=0, vmax=0.02, src="OSTIA L4, rata-rata gradien bulanan"),
    "Tegangan angin |τ|": dict(opts=seas_opts("rasters/tau_{t}.tif"), unit="N m⁻²", cmap="YlGnBu", vmin=0, vmax=0.14, src="ERA5 per jam 0,25°, 2015–2024"),
    "Ekman pumping w_E": dict(opts=seas_opts("rasters/wE_{t}.tif"), unit="m/hari (+ naik)", cmap="RdBu_r", vmin=-3, vmax=3, src="ERA5, curl(τ/f)/ρ"),
    "Transpor Ekman |M|": dict(opts=seas_opts("rasters/ekmanM_{t}.tif"), unit="m² s⁻¹", cmap="YlOrRd", vmin=0, vmax=7, src="ERA5, M = τ/(ρf)"),
    "Stratifikasi φ (PEA)": dict(opts=seas_opts("rasters/pea_{t}.tif", True), unit="J m⁻³", cmap="cividis", vmin=0, vmax=600,
                                 src="GLORYS12 bulanan, TEOS-10 (0–222 m)"),
    "Anomali muka laut (SLA)": dict(opts=seas_opts("rasters/sla_{t}.tif"), unit="cm", cmap="RdBu_r", vmin=-15, vmax=15, src="CMEMS DUACS L4 0,125°"),
    "Amplitudo SLA tahunan": dict(opts={"Harmonik tahunan": "rasters/sla_annual_amp.tif", "Harmonik setengah tahunan": "rasters/sla_semiannual_amp.tif"},
                                  unit="cm", cmap="viridis", vmin=0, vmax=25, src="DUACS, fit harmonik 2015–2024"),
    "Simpson–Hunter log₁₀(h/U³)": dict(opts={"Semua konstituen (U_eq, utama)": "tidal_rasters/log_hu3_eq.tif", "Hanya M2": "tidal_rasters/log_hu3_m2.tif",
                                             "Purnama (M2+S2)": "tidal_rasters/log_hu3_spring.tif", "Perbani (M2−S2)": "tidal_rasters/log_hu3_neap.tif"},
                                       unit="log₁₀(m⁻² s³)", cmap="RdBu", vmin=1.5, vmax=4.5, src="TPXO10-atlas v2; kritis 2,7"),
    "Frekuensi teraduk pasut": dict(opts={"% hari 2024": "tidal_rasters/mixed_freq.tif"}, unit="% hari", cmap="YlOrRd", vmin=0, vmax=100, src="TPXO10, 2024"),
    "Arus pasut": dict(opts={"U_eq": "tidal_rasters/U_eq.tif", "M2": "tidal_rasters/U_m2.tif", "Purnama": "tidal_rasters/U_spring.tif",
                             "Maksimum": "tidal_rasters/U_max.tif"}, unit="m/s", cmap="YlGnBu", vmin=0, vmax=1.0, src="TPXO10-atlas v2"),
    "Amplitudo pasut M2 / tipe pasut": dict(opts={"Amplitudo M2 (m)": "tidal_rasters/m2_amp.tif", "Formzahl F": "tidal_rasters/form_number.tif",
                                                  "Amplitudo K1 (m)": "tidal_rasters/k1_amp.tif"}, unit="m / –", cmap="viridis", vmin=0, vmax=1.2, src="TPXO10-atlas v2"),
    "Kedalaman (TPXO)": dict(opts={"Kedalaman": "tidal_rasters/depth.tif"}, unit="m", cmap="Blues", vmin=0, vmax=250, src="TPXO10 grid"),
}
for var, lab, unit, cmap, lim in [("chl_log", "H8 klorofil (log₁₀)", "log₁₀(mg m⁻³)", "viridis", (-1.3, 0.8)),
                                   ("sst", "H8 SST", "°C", "RdYlBu_r", (25.5, 28.5)), ("tau", "H8 |τ|", "N m⁻²", "YlGnBu", (0, 0.14)),
                                   ("wE", "H8 w_E", "m/hari", "RdBu_r", (-3, 3)), ("phi", "H8 φ", "J m⁻³", "cividis", (0, 600)),
                                   ("sla", "H8 SLA", "cm", "RdBu_r", (-20, 20)), ("M_ekman", "H8 |M Ekman|", "m² s⁻¹", "YlOrRd", (0, 7))]:
    LAYERS[lab] = dict(opts={f"Hangat ({', '.join(['2015', '2019', '2023'])}) Jun–Agu": f"rasters/h8_{var}_timur_hangat.tif",
                             "Dingin (2016, 2021, 2022) Jun–Agu": f"rasters/h8_{var}_timur_dingin.tif",
                             "Selisih hangat − dingin Jun–Agu": f"rasters/h8_{var}_timur_selisih.tif"},
                       unit=unit, cmap=cmap, vmin=lim[0], vmax=lim[1], src="Komposit H8 (lihat Panel 7)", diff_cmap="RdBu_r")

DIFF_LIM = {"H8 klorofil (log₁₀)": 0.3, "H8 SST": 1.5, "H8 |τ|": 0.03, "H8 w_E": 1.0, "H8 φ": 150, "H8 SLA": 20, "H8 |M Ekman|": 1.5}


def make_map(layer, opt, overlays, height=560, key="map"):
    L = LAYERS[layer]
    path = PROC / L["opts"][opt]
    m = folium.Map(location=[-7.5, 137.0], zoom_start=6, tiles=None, control_scale=True)
    folium.TileLayer("OpenStreetMap", name="Peta dasar OpenStreetMap").add_to(m)
    folium.TileLayer(tiles="https://server.arcgisonline.com/ArcGIS/rest/services/Ocean/World_Ocean_Base/MapServer/tile/{z}/{y}/{x}",
                     attr="Esri, GEBCO, NOAA, Garmin", name="Peta dasar laut (Esri Ocean)").add_to(m)
    cmap, vmin, vmax = L["cmap"], L["vmin"], L["vmax"]
    if "selisih" in str(path).lower() or "Selisih" in opt:
        cmap, vmax = L.get("diff_cmap", "RdBu_r"), DIFF_LIM.get(layer, vmax)
        vmin = -vmax
    if path.exists():
        _, (s, w, n, e), _ = read_raster(str(path))
        folium.raster_layers.ImageOverlay(rgba(str(path), cmap, vmin, vmax), bounds=[[s, w], [n, e]], mercator_project=True,
                                          name=f"{layer}: {opt}", opacity=0.85).add_to(m)
        cols = [colormaps[cmap](x) for x in np.linspace(0, 1, 9)]
        LinearColormap(cols, vmin=vmin, vmax=vmax, caption=f"{layer} — {opt} [{L['unit']}] · {L['src']}").add_to(m)
    else:
        st.warning(f"Layer `{path.relative_to(ROOT)}` belum ada.")
    if "Front pasut utama (U_eq, kritis 2,7)" in overlays:
        folium.GeoJson(json.load(open(PROC / "tidal_front_all_constituents.geojson")), name="Front pasut U_eq",
                       style_function=lambda f: dict(color="#111", weight=2)).add_to(m)
    if "Front purnama / perbani" in overlays:
        folium.GeoJson(json.load(open(PROC / "tidal_front_spring.geojson")), name="Front purnama",
                       style_function=lambda f: dict(color="#b91c1c", weight=1.5, dashArray="4")).add_to(m)
        folium.GeoJson(json.load(open(PROC / "tidal_front_neap.geojson")), name="Front perbani",
                       style_function=lambda f: dict(color="#1d4ed8", weight=1.5, dashArray="4")).add_to(m)
    vec_season = next((k for k, v in SEASONS.items() if v == opt), "timur")
    if "Vektor τ angin" in overlays or "Vektor transpor Ekman" in overlays:
        gj = json.load(open(PROC / f"wind_ekman_vectors_{vec_season}.geojson"))
        fg = folium.FeatureGroup(name=f"Vektor ({SEASONS[vec_season]})")
        for f in gj["features"]:
            lo, la = f["geometry"]["coordinates"]
            p = f["properties"]
            if "Vektor τ angin" in overlays:
                folium.PolyLine([[la, lo], [la + p["tauy"] * 3, lo + p["taux"] * 3]], color="#065f46", weight=2).add_to(fg)
                folium.CircleMarker([la + p["tauy"] * 3, lo + p["taux"] * 3], radius=1.5, color="#065f46").add_to(fg)
            if "Vektor transpor Ekman" in overlays:
                folium.PolyLine([[la, lo], [la + p["My"] * 0.06, lo + p["Mx"] * 0.06]], color="#7c2d12", weight=2).add_to(fg)
                folium.CircleMarker([la + p["My"] * 0.06, lo + p["Mx"] * 0.06], radius=1.5, color="#7c2d12").add_to(fg)
        fg.add_to(m)
    if "Pita tepi paparan (isobath 200 m)" in overlays and (RAST / "shelf_edge_band.tif").exists():
        _, (s, w, n, e), _ = read_raster(str(RAST / "shelf_edge_band.tif"))
        folium.raster_layers.ImageOverlay(rgba(str(RAST / "shelf_edge_band.tif"), "Greys", 0, 1), bounds=[[s, w], [n, e]],
                                          name="Pita tepi paparan", opacity=0.5).add_to(m)
    if "Titik kunci & stasiun" in overlays:
        pts = csv("tidal_points.csv")
        for _, r in pts.iterrows():
            folium.CircleMarker([r.lat, r.lon], radius=5, color="#1e293b", fill=True,
                                tooltip=f"{r['name']}: h={r.depth_m:.0f} m, log₁₀(h/U³) M2={r.log_hu3_m2:.2f}").add_to(m)
        folium.Marker([-7.9815, 131.2906], tooltip="Stasiun pasut Saumlaki (UHSLC/PSMSL) — di luar domain, stasiun terdekat yang tersedia",
                      icon=folium.Icon(color="red", icon="info-sign")).add_to(m)
    folium.Rectangle([[-10, 133], [-5, 141]], color="#0b84a5", weight=1, fill=False, tooltip="Domain 133–141° BT, 5–10° LS").add_to(m)
    m.fit_bounds([[-10.2, 132.8], [-4.8, 141.2]])
    folium.LayerControl(collapsed=True).add_to(m)
    return st_folium(m, height=height, use_container_width=True, key=key, returned_objects=["last_clicked"])


CLICK_LAYERS = [("Klorofil Jun–Agu", "rasters/chl_timur.tif", "mg m⁻³"), ("Klorofil Des–Feb", "rasters/chl_barat.tif", "mg m⁻³"),
                ("Rasio klorofil timur/barat", "rasters/chl_ratio_timur_barat.tif", "–"), ("SST Jun–Agu", "rasters/sst_timur.tif", "°C"),
                ("|∇SST| Jun–Agu", "rasters/sst_grad_timur.tif", "°C/km"), ("|τ| Jun–Agu", "rasters/tau_timur.tif", "N m⁻²"),
                ("w_E Jun–Agu", "rasters/wE_timur.tif", "m/hari"), ("|M| Ekman Jun–Agu", "rasters/ekmanM_timur.tif", "m² s⁻¹"),
                ("φ Jun–Agu", "rasters/pea_timur.tif", "J m⁻³"), ("SLA Jun–Agu", "rasters/sla_timur.tif", "cm"),
                ("log₁₀(h/U³) U_eq", "tidal_rasters/log_hu3_eq.tif", "log₁₀(m⁻² s³)"), ("Frekuensi teraduk", "tidal_rasters/mixed_freq.tif", "% hari"),
                ("U_eq", "tidal_rasters/U_eq.tif", "m/s"), ("Kedalaman TPXO", "tidal_rasters/depth.tif", "m"),
                ("Selisih klorofil H8 (log₁₀)", "rasters/h8_chl_log_timur_selisih.tif", "log₁₀")]


def click_table(ret):
    if ret and ret.get("last_clicked"):
        lat, lon = ret["last_clicked"]["lat"], ret["last_clicked"]["lng"]
        rows = [dict(layer=n, nilai=sample(str(PROC / p), lon, lat), satuan=u) for n, p, u in CLICK_LAYERS if (PROC / p).exists()]
        st.markdown(f"**Nilai semua layer di titik {lat:.3f}° LS·U, {lon:.3f}° BT** (NaN = darat/di luar data)")
        st.dataframe(pd.DataFrame(rows).round(4), hide_index=True, use_container_width=True)
    else:
        st.caption("Klik peta untuk menampilkan nilai semua layer di titik itu.")


# ------------------------------------------------------------------ angka ringkas dari file (dipakai teks)
REG = csv("claim_region_table.csv")
VER = csv("claim_verdict.csv")
SHARE = csv("claim_increase_share.csv")
SCOR = csv("claim_spatial_corr.csv")
IAC = csv("claim_interannual_corr.csv")
EKS = csv("ekman_seasonal_summary.csv")
H8S = csv("h8_summary.csv")
H8Y = csv("h8_years.csv")
STATS = csv("tidal_stats.csv")
SENS = csv("tidal_hu3_sensitivity.csv")
FRONT = csv("front_sst_vs_tidal.csv")
SETUP = csv("sla_setup.csv")
HARM = csv("station_harmonics_vs_tpxo.csv")
CHLTS = csv("chl_timeseries.csv")


def R(region, col):
    return float(REG.set_index("region").loc[region, col]) if REG is not None else float("nan")


def ek(var, region, season):
    return float(EKS.set_index(["variable", "region"]).loc[(var, region), season]) if EKS is not None else float("nan")


def h8(var, region, col, season="timur"):
    return float(H8S.set_index(["variabel", "musim", "region"]).loc[(var, season, region), col]) if H8S is not None else float("nan")


def peak_month():
    if CHLTS is None:
        return "–"
    d = CHLTS[(CHLTS.variable == "chl") & (CHLTS.region == "Domain Arafura")].copy()
    d["m"] = pd.to_datetime(d.date).dt.month
    c = d.groupby("m").value.mean()
    top = c.sort_values(ascending=False).index[:2]
    return " dan ".join(MONTHS[i - 1] for i in sorted(top))


VERDICT = VER.set_index("butir").nilai.get("putusan", "–") if VER is not None else "–"

# ------------------------------------------------------------------ tata letak
st.markdown('<div class="hero"><h1>Laut Arafura: front pasut atau upwelling?</h1>'
            '<p>OSPAN ITB · Kelompok 20 · Untuk KKP, pengelolaan perikanan WPP 718 · 133–141° BT, 5–10° LS · Januari 2015 – Desember 2024</p></div>',
            unsafe_allow_html=True)
PAGES = ["1 · Ringkasan", "2 · Peta interaktif", "3 · Stasiun & deret waktu", "4 · Prediksi vs hasil", "5 · Uji klaim",
         "6 · Kalkulator bagaimana-jika", "7 · Skenario H8", "8 · Metode, data, keterbatasan"]
page = st.sidebar.radio("Panel", PAGES)
st.sidebar.markdown("---")
st.sidebar.caption("Klaim yang diuji: “Klorofil tinggi di Laut Arafura pada musim timur disebabkan upwelling, bukan pasut.”")
st.sidebar.markdown(f"**Putusan:** {VERDICT}")

# ================================================================== PANEL 1
if page == PAGES[0]:
    st.subheader("Ringkasan untuk KKP (bahasa awam)")
    if REG is None:
        st.warning("Hasil olahan belum tersedia.")
    else:
        mix, front, strat, edge = (REG.set_index("region").loc[z] for z in ZONES)
        f_dekat = FRONT.set_index("musim").loc["timur", "rasio_dekat_jauh"] if FRONT is not None else float("nan")
        st.markdown(f"""
**Di mana paling subur?** Klorofil (petunjuk banyaknya fitoplankton, makanan dasar rantai makanan) paling tinggi
sepanjang tahun di perairan dangkal yang selalu teraduk arus pasang surut: pantai selatan Papua dari Pulau Kolepom ke
Merauke, mulut Selat Torres, dan perairan dangkal di timur Kepulauan Aru (rata-rata Jun–Agu {fmt(mix.chl_JJA)} mg/m³,
dibanding {fmt(strat.chl_JJA)} mg/m³ di paparan tengah yang berlapis).

**Kapan?** Seluruh Arafura paling subur pada {peak_month()}, yaitu akhir musim timur sampai awal peralihan II, ketika angin
tenggara bertiup paling kencang (tegangan angin hampir dua kali musim barat) dan suhu laut turun sekitar
{fmt(mix.sst_DJF - mix.sst_JJA, 1)} °C.

**Apa penyebabnya?** Dua mekanisme bekerja bersama. Arus pasang surut menjaga perairan dangkal tetap subur sepanjang
tahun. Pada musim timur, angin menambah kesuburan di tempat yang tidak teraduk pasut: di tepi paparan barat Aru klorofil
naik {fmt(edge.rasio_JJA_DJF, 1)} kali lipat, dan kenaikan terbesar dalam jumlah terjadi di pita peralihan (front) antara
perairan teraduk dan berlapis. Jadi klaim “disebabkan upwelling, bukan pasut” kami nilai **{VERDICT.lower()}**.

**Apakah polanya tetap tiap tahun?** Daerah teraduk pasut stabil dari tahun ke tahun. Tepi paparan berubah-ubah: pada tahun
El Niño atau IOD positif (2015, 2019, 2023) angin musim timur lebih kencang dan klorofil tepi paparan sekitar
{fmt(h8('chl_log', 'Tepi paparan/laut dalam (>200 m)', 'rasio_chl'), 2)} kali tahun La Niña/IOD negatif, sedangkan
perairan pesisir hampir tidak berubah.

**Saran.** Bila penutupan penangkapan ditujukan untuk melindungi daerah dan masa paling produktif, prioritaskan
pesisir selatan Papua–timur Aru dan pita front (sepanjang tahun, terutama Agu–Okt). Penutupan musiman di tepi paparan
barat Aru dapat diperketat pada tahun El Niño/IOD positif, yang bisa diantisipasi dari prakiraan iklim sejak Mei.
""")
        st.caption("Angka dihitung dari data/processed/ (claim_region_table.csv, h8_summary.csv, chl_timeseries.csv). Rincian di Panel 5 dan 7.")
        c1, c2, c3, c4 = st.columns([1.3, 1, 1, 1])
        c1.metric("Putusan klaim", VERDICT)
        c2.metric("Klorofil Jun–Agu, zona teraduk pasut", f"{fmt(mix.chl_JJA)} mg/m³")
        c3.metric("Kenaikan tepi paparan (Jun–Agu ÷ Des–Feb)", f"{fmt(edge.rasio_JJA_DJF, 1)}×")
        c4.metric("Gradien SST dekat front pasut vs jauh", f"{fmt(f_dekat, 1)}×")
    panel_text("Menjawab pertanyaan KKP: di mana dan kapan Arafura paling subur, apakah polanya tetap, dan apa artinya bagi musim/daerah penutupan.",
               "Ringkasan dari hasil Panel 2–7; seluruh angka dibaca dari berkas hasil olahan.",
               "Lihat teks di atas. Putusan klaim dan buktinya ada di Panel 5; skenario tahun El Niño/IOD di Panel 7.",
               "Klorofil satelit di perairan keruh pesisir Papua dapat terlalu tinggi karena sedimen dan bahan terlarut; perlu dicek dengan sampel lapangan.")

# ================================================================== PANEL 2
elif page == PAGES[1]:
    st.subheader("Peta interaktif berlapis")
    c1, c2 = st.columns([1, 1])
    layer = c1.selectbox("Parameter (layer)", list(LAYERS), index=0)
    opt = c2.selectbox("Waktu / varian", list(LAYERS[layer]["opts"]))
    overlays = st.multiselect("Lapisan tambahan", ["Front pasut utama (U_eq, kritis 2,7)", "Front purnama / perbani", "Vektor τ angin",
                                                   "Vektor transpor Ekman", "Pita tepi paparan (isobath 200 m)", "Titik kunci & stasiun"],
                              default=["Front pasut utama (U_eq, kritis 2,7)", "Titik kunci & stasiun"])
    ret = make_map(layer, opt, overlays)
    click_table(ret)
    st.caption(f"Sumber layer: {LAYERS[layer]['src']}. Vektor angin/Ekman mengikuti musim yang dipilih (default musim timur). "
               "Panah hijau = τ angin; panah coklat = transpor Ekman (belahan selatan: ke kiri arah angin).")
    zt = {z: R(z, "luas_frac") for z in ZONES}
    panel_text(
        "Memetakan zona teraduk pasut, zona front, zona berlapis, dan tepi paparan, lalu menumpangkannya dengan klorofil, SST, angin/Ekman, φ, dan muka laut.",
        "Raster GeoTIFF (EPSG:4326) dari skrip `scripts/proc_01`–`proc_07` dan `tide_01/02`. Musim = rata-rata bulan musim itu 2015–2024. "
        "Zona: log₁₀(h/U_eq³) < 2,5 teraduk; 2,5–3,0 front; > 3,0 berlapis (h < 200 m); h ≥ 200 m GEBCO = tepi paparan/laut dalam.",
        f"Luas zona (fraksi sel laut): teraduk {fmt(100 * zt[ZONES[0]], 0)}%, front {fmt(100 * zt[ZONES[1]], 0)}%, berlapis {fmt(100 * zt[ZONES[2]], 0)}%, "
        f"tepi paparan {fmt(100 * zt[ZONES[3]], 0)}%. Bandingkan layer klorofil musim timur dengan garis front pasut: klorofil tinggi menempel pada sisi teraduk, "
        f"dan rasio timur/barat besar di barat (tepi paparan Aru). Gradien SST rata-rata dalam 10 km dari front pasut "
        f"{fmt(FRONT.set_index('musim').loc['timur', 'rasio_dekat_jauh'], 1) if FRONT is not None else '–'}× lebih besar daripada di luarnya (musim timur).",
        "Resolusi berbeda antar data (4 km–0,25°); masker zona di-regrid nearest neighbour. Pewarnaan memakai rentang tetap agar musim bisa dibandingkan.")

# ================================================================== PANEL 3
elif page == PAGES[2]:
    st.subheader("Stasiun dan deret waktu")
    tabs = st.tabs(["Deret waktu per zona", "Stasiun Saumlaki", "Lag-korelasi", "Siklus musiman muka laut", "Pasut prediksi (titik kunci)"])
    with tabs[0]:
        SRC = {"Klorofil-a (mg m⁻³)": ("chl_timeseries.csv", "chl"), "Klorofil-a log₁₀": ("chl_timeseries.csv", "chl_log10"),
               "SST (°C)": ("sst_timeseries.csv", "sst"), "|∇SST| (°C/km)": ("sst_timeseries.csv", "sst_grad"),
               "φ PEA (J m⁻³)": ("pea_timeseries.csv", "phi"), "Beda suhu permukaan–dasar (°C)": ("pea_timeseries.csv", "dT_surface_bottom"),
               "|τ| (N m⁻²)": ("ekman_timeseries.csv", "tau"), "w_E (m/hari)": ("ekman_timeseries.csv", "w_E"),
               "Transpor Ekman tegak lurus isobath 200 m (m² s⁻¹)": ("ekman_timeseries.csv", "ekman_M_cross_isobath"),
               "Transpor Ekman menjauhi pantai selatan Papua (m² s⁻¹)": ("ekman_timeseries.csv", "ekman_M_offshore_papua"),
               "SLA (cm)": ("sla_timeseries.csv", "sla")}
        c1, c2, c3 = st.columns([2, 2, 1])
        par = c1.selectbox("Parameter", list(SRC))
        f, v = SRC[par]
        d = csv(f)
        if need(d, f):
            d = d[d.variable == v].copy()
            d["date"] = pd.to_datetime(d.date)
            regs = sorted(d.region.unique())
            sel = c2.multiselect("Zona / wilayah", regs, default=regs[:3] if len(regs) > 1 else regs)
            res = c3.selectbox("Resolusi", ["Bulanan", "Musiman", "Tahunan", "Klimatologi bulanan", "Anomali bulanan"])
            yr = st.slider("Rentang tahun", 2015, 2024, (2015, 2024))
            d = d[d.region.isin(sel) & d.date.dt.year.between(*yr)]
            if res == "Musiman":
                d["date"] = (d.date + pd.offsets.MonthBegin(1)).dt.to_period("Q-NOV").dt.start_time
                d = d.groupby(["date", "region"], as_index=False).value.mean()
            elif res == "Tahunan":
                d = d.groupby([d.date.dt.year.rename("date"), "region"], as_index=False).value.mean()
            elif res == "Klimatologi bulanan":
                d = d.groupby([d.date.dt.month.rename("date"), "region"], as_index=False).value.mean()
            elif res == "Anomali bulanan":
                d["value"] = d.value - d.groupby([d.date.dt.month, "region"]).value.transform("mean")
            fig = px.line(d, x="date", y="value", color="region", markers=res != "Bulanan", labels=dict(value=par, date="", region=""))
            fig.update_layout(height=430, legend=dict(orientation="h", y=-0.2))
            st.plotly_chart(fig, use_container_width=True)
    with tabs[1]:
        qc, top = csv("station_qc.csv"), csv("station_harmonics_top15.csv")
        dd, sp = csv("station_daily.csv"), csv("station_spectrum.csv")
        hr = csv("station_series_hourly_2019JJA.csv")
        if need(HARM, "station_harmonics_vs_tpxo.csv"):
            st.markdown("**Stasiun Saumlaki (UHSLC fast delivery, per jam; 7,98° LS, 131,29° BT).** Stasiun terdekat yang tersedia; Dobo dan Merauke "
                        "tidak punya data per jam publik. Berada ±190 km di barat domain, sehingga dipakai untuk validasi model pasut dan siklus muka laut regional.")
            if hr is not None:
                h = hr.copy()
                h["datetime"] = pd.to_datetime(h.datetime)
                fig = go.Figure()
                for c, nm in [("mentah_m", "Mentah"), ("prediksi_m", "Prediksi harmonik"), ("residu_m", "Residu"), ("residu_godin_m", "Residu terfilter (Godin)")]:
                    fig.add_scatter(x=h.datetime, y=h[c], name=nm, mode="lines", line=dict(width=1))
                fig.update_layout(height=360, title="Contoh per jam Jun–Agu 2019 (m, datum station zero; residu terhadap 0)", legend=dict(orientation="h"))
                st.plotly_chart(fig, use_container_width=True)
            if dd is not None:
                dd["date"] = pd.to_datetime(dd.date)
                fig = px.line(dd, x="date", y=["residu_m", "residu_godin_m"], labels=dict(value="m", date="", variable=""),
                              title="Residu harian 2015–2021 (data − prediksi); 2022–2024 tidak ada data")
                fig.update_layout(height=320)
                st.plotly_chart(fig, use_container_width=True)
            c1, c2 = st.columns(2)
            c1.markdown("**Harmonik stasiun (2015–2020) vs TPXO10**")
            c1.dataframe(HARM[["konstituen", "amp_stasiun_m", "amp_tpxo_m", "selisih_amp_persen", "fase_stasiun_deg", "fase_tpxo_deg",
                               "selisih_fase_deg", "amp_sd_antartahun_m"]].round(3), hide_index=True, use_container_width=True)
            if qc is not None:
                c1.markdown("**Kendali mutu**")
                c1.dataframe(qc.T.rename(columns={0: "nilai"}).round(3), use_container_width=True)
            if sp is not None:
                fig = px.line(sp[sp.freq_cpd > 0], x="freq_cpd", y=["psd_mentah_m2_per_cpd", "psd_residu_m2_per_cpd"], log_x=True, log_y=True,
                              labels=dict(freq_cpd="frekuensi (siklus/hari)", value="PSD (m²/cpd)", variable=""), title="Spektrum Welch (2015–2020)")
                fig.update_layout(height=380, legend=dict(orientation="h", y=-0.25))
                c2.plotly_chart(fig, use_container_width=True)
            m2 = HARM.set_index("konstituen").loc["M2"]
            k1 = HARM.set_index("konstituen").loc["K1"]
            panel_text("Memvalidasi model pasut TPXO10 yang dipakai untuk h/U³ dengan pengamatan, dan memisahkan pasut dari muka laut non-pasut.",
                       "QC: buang nilai di luar 0–4 m dan spike (|residu − median 25 jam| > 5×MAD). Analisis harmonik UTide (OLS) 2015–2020; ketidakpastian = "
                       "simpangan baku amplitudo dari 6 fit tahunan. Residu = data − prediksi; filter Godin (24-24-25 jam); spektrum Welch (segmen 60 hari).",
                       f"TPXO10 sangat cocok di Saumlaki: amplitudo M2 {fmt(m2.amp_stasiun_m, 3)} m (stasiun) vs {fmt(m2.amp_tpxo_m, 3)} m (TPXO), beda fase "
                       f"{fmt(m2.selisih_fase_deg, 1)}°; K1 {fmt(k1.amp_stasiun_m, 3)} vs {fmt(k1.amp_tpxo_m, 3)} m. Spektrum menunjukkan puncak diurnal dan semidiurnal yang "
                       "hampir sama penting, sesuai tipe pasut campuran. Residu terfilter memperlihatkan siklus musiman muka laut (rendah Jun–Sep).",
                       "Satu stasiun di luar domain; tidak mewakili arus pasut di paparan dangkal Papua. Datum station zero (bukan datum geodetik). 2022–2024 kosong.")
    with tabs[2]:
        lc = csv("lag_correlation_tau_chl.csv")
        if need(lc, "lag_correlation_tau_chl.csv"):
            k = st.radio("Jenis deret", ["mentah", "anomali"], horizontal=True)
            fig = px.line(lc[lc.jenis == k], x="lag_bulan", y="korelasi_pearson", color="region", markers=True,
                          labels=dict(lag_bulan="lag (bulan, τ mendahului klorofil)", korelasi_pearson="r", region=""))
            fig.update_layout(height=400, legend=dict(orientation="h", y=-0.25))
            st.plotly_chart(fig, use_container_width=True)
            e = lc[(lc.region == ZONES[3])].set_index(["jenis", "lag_bulan"]).korelasi_pearson
            m_ = lc[(lc.region == ZONES[0])].set_index(["jenis", "lag_bulan"]).korelasi_pearson
            panel_text("Melihat apakah angin mendahului kenaikan klorofil, dan berapa lama jedanya.",
                       "Korelasi Pearson τ rata-rata domain (bulanan) dengan log₁₀ klorofil per zona, klorofil digeser 0–4 bulan. 'Anomali' = setelah siklus musiman dibuang.",
                       f"Di tepi paparan r mentah {fmt(e[('mentah', 0)])} (lag 0) dan {fmt(e[('mentah', 1)])} (lag 1 bulan); setelah musim dibuang r = {fmt(e[('anomali', 0)])} (lag 0). "
                       f"Di zona teraduk pasut r mentah {fmt(m_[('mentah', 0)])}: klorofil di sana hampir tidak mengikuti angin.",
                       "Korelasi bukan sebab-akibat; deret bulanan saling berautokorelasi sehingga jumlah data efektif jauh lebih kecil dari 120.")
    with tabs[3]:
        ps = csv("psmsl_saumlaki_seasonal.csv")
        hz = csv("sla_harmonic_regions.csv")
        if need(ps, "psmsl_saumlaki_seasonal.csv"):
            fig = px.line(ps, x="month", y=["psmsl_saumlaki_mm", "sla_sel_terdekat_mm"], markers=True,
                          labels=dict(month="bulan", value="mm (anomali terhadap rata-rata)", variable=""))
            fig.update_layout(height=360)
            st.plotly_chart(fig, use_container_width=True)
            st.caption(ps.keterangan.iloc[0])
            if hz is not None:
                st.dataframe(hz.round(2), hide_index=True, use_container_width=True)
            if SETUP is not None:
                st.markdown("**Setup monsun di paparan (analisis skala vs data)**")
                st.dataframe(SETUP.round(3), hide_index=True, use_container_width=True)
            r_ = np.corrcoef(ps.psmsl_saumlaki_mm, ps.sla_sel_terdekat_mm)[0, 1]
            sj = SETUP.set_index("musim") if SETUP is not None else None
            panel_text("Hitungan wajib 4: siklus musiman muka laut dan setup oleh angin monsun di paparan.",
                       "SLA DUACS harian → bulanan; fit harmonik tahunan + setengah tahunan per sel. Setup: Δη ≈ τL/(ρgh), τ rata-rata musim di paparan, "
                       "L = panjang paparan searah angin (persentil 5–95 proyeksi sel paparan), h = kedalaman rata-rata paparan GEBCO. Data: beda SLA kotak paparan barat (hilir) "
                       "dan timur (hulu).",
                       f"Muka laut tinggi Des–Feb dan rendah Jun–Sep; siklus PSMSL Saumlaki dan SLA berkorelasi r = {fmt(r_)}. "
                       + (f"Setup teori Jun–Agu minus Des–Feb {fmt(sj.loc['timur', 'setup_teori_JJA_minus_DJF_cm'], 1)} cm vs data "
                          f"{fmt(sj.loc['timur', 'beda_sla_JJA_minus_DJF_cm'], 1)} cm, dengan arah sesuai (sisi barat lebih tinggi saat angin tenggara)." if sj is not None else ""),
                       "Rumus setup mengabaikan Coriolis, sirkulasi regional (Arlindo) dan gelombang Kelvin; SLA di dekat pantai kurang akurat; PSMSL 2008–2021 vs SLA 2015–2024.")
    with tabs[4]:
        tt = csv("tidal_timeseries.csv")
        if need(tt, "tidal_timeseries.csv"):
            c1, c2 = st.columns(2)
            vv = c1.selectbox("Variabel", sorted(tt.variable.unique()))
            rr = c2.multiselect("Titik", sorted(tt.region.unique()), default=sorted(tt.region.unique())[:2])
            yy = st.slider("Tahun", 2015, 2024, 2024, key="tt")
            x = tt[(tt.variable == vv) & tt.region.isin(rr)].copy()
            x["date"] = pd.to_datetime(x.date)
            x = x[x.date.dt.year == yy]
            st.plotly_chart(px.line(x, x="date", y="value", color="region", height=380), use_container_width=True)
            mf = csv("tidal_mixed_fraction_daily_2024.csv")
            if mf is not None:
                mf["date"] = pd.to_datetime(mf.date)
                st.plotly_chart(px.area(mf, x="date", y="value", height=260, title="Fraksi luas domain teraduk pasut, harian 2024"), use_container_width=True)

# ================================================================== PANEL 4
elif page == PAGES[3]:
    st.subheader("Prediksi (proposal H3 dan analisis skala B1) vs hasil data")
    p = csv("prediction_vs_result.csv")
    if need(p, "prediction_vs_result.csv"):
        st.dataframe(p, hide_index=True, use_container_width=True, height=560)
    panel_text("Membandingkan prediksi yang dikunci di proposal H3 (bag. 7.6) dan analisis skala B1 dengan hasil data.",
               "Prediksi H3 bersifat kualitatif dan tidak diubah. Analisis skala kuantitatif diberi label “dilengkapi setelah proposal H3” "
               "(proposal bag. 8 untuk h/U³; “B1 tambahan” untuk Ekman dan setup). Tabel ditulis otomatis oleh `tide_02`, `proc_06`, `proc_07`.",
               "Prediksi no. 3, 4, 5 sesuai. No. 1 sesuai sebagian (kenaikan relatif terbesar di tepi paparan, kenaikan absolut terbesar di zona front pasut). "
               "No. 2 sebagian: SST dan φ berubah sesuai, tetapi transpor Ekman lokal yang memotong isobath 200 m kecil.",
               "Karena prediksi H3 kualitatif, penilaiannya juga kualitatif. Rentang U pada analisis skala h/U³ bersifat ilustratif.")

# ================================================================== PANEL 5
elif page == PAGES[4]:
    st.subheader("Uji klaim")
    st.markdown("**Klaim:** “Klorofil tinggi di Laut Arafura pada musim timur disebabkan upwelling, bukan pasut.”")
    if need(VER, "claim_verdict.csv") and REG is not None:
        V = VER.set_index("butir")
        st.markdown(f'<div class="verdict"><b>Putusan: {VERDICT}.</b> Kenaikan klorofil musim timur memang paling kuat (relatif) di wilayah yang '
                    'tidak teraduk pasut dan berhubungan dengan angin; tetapi klorofil tertinggi dan sebagian besar kenaikan absolut berada di zona '
                    'teraduk dan front pasut. Bagian “bukan pasut” tidak didukung data.</div>', unsafe_allow_html=True)
        st.markdown("#### Bukti 1 — Kenaikan musim timur paling kuat di zona tanpa pengadukan pasut")
        st.caption(f"{V.loc['bukti1_kenaikan_musiman', 'nilai']} · Peta: Panel 2 → layer “Rasio klorofil timur/barat” · Berkas: claim_region_table.csv")
        rr = REG[REG.region.isin(ZONES)].melt(id_vars="region", value_vars=["chl_DJF", "chl_JJA"], var_name="musim", value_name="klorofil (mg m⁻³)")
        rr["musim"] = rr.musim.map({"chl_DJF": "Des–Feb", "chl_JJA": "Jun–Agu"})
        st.plotly_chart(px.bar(rr, x="region", y="klorofil (mg m⁻³)", color="musim", barmode="group", height=340), use_container_width=True)
        st.markdown("#### Bukti 2 — Tingkat klorofil mengikuti zona pasut (h/U³)")
        st.caption(f"{V.loc['bukti2_tingkat_klorofil_vs_pasut', 'nilai']} · Peta: Panel 2 → layer “Klorofil-a (log₁₀)” musim timur + garis front pasut · Berkas: claim_spatial_corr.csv")
        if SHARE is not None:
            sh = SHARE.copy()
            sh["kenaikan (%)"] = 100 * sh.sumbangan_kenaikan_frac
            sh["luas (%)"] = 100 * sh.luas_frac
            st.plotly_chart(px.bar(sh.melt(id_vars="region", value_vars=["kenaikan (%)", "luas (%)"]), x="region", y="value", color="variable",
                                   barmode="group", height=320, title="Sumbangan tiap zona terhadap kenaikan klorofil Jun–Agu − Des–Feb"),
                            use_container_width=True)
        st.markdown("#### Bukti 3 — Antartahun: tepi paparan mengikuti angin dan suhu, zona pasut tidak")
        st.caption(f"{V.loc['antartahun_tepi_paparan', 'nilai']} · Grafik: Panel 7 · Berkas: claim_interannual_corr.csv, claim_interannual_values.csv")
        iv = csv("claim_interannual_values.csv")
        if iv is not None:
            iv = iv[iv.region.isin([ZONES[0], ZONES[3]])]
            st.plotly_chart(px.scatter(iv, x="tau_JJA", y="log10chl_JJA", color="region", text="year", height=360,
                                       labels=dict(tau_JJA="|τ| Jun–Agu (N m⁻²)", log10chl_JJA="log₁₀ klorofil Jun–Agu")).update_traces(textposition="top center"),
                            use_container_width=True)
        st.markdown("#### Tabel lengkap per zona")
        st.dataframe(REG.round(3), hide_index=True, use_container_width=True)
        st.markdown("**Korelasi spasial (Spearman, grid 4 km)**")
        st.dataframe(SCOR.round(2), hide_index=True, use_container_width=True)
        st.markdown("#### Di mana teori sederhana gagal")
        st.markdown(f"""
1. **h/U³ hanya dengan M2** memberi luas teraduk {fmt(100 * float(STATS.set_index('variable').loc['fraksi_teraduk_pasut_m2', 'value']), 0)}%, padahal dengan semua
   konstituen {fmt(100 * float(SENS.set_index('hu3_kritis').loc[2.7, 'fraksi_luas_teraduk']), 0)}%: pasut Arafura bertipe campuran, arus diurnal K1/O1 ikut mengaduk.
2. **Ekman lokal tidak menjelaskan pola kenaikan klorofil.** w_E musim timur tidak berkorelasi dengan rasio kenaikan
   ({V.loc['korelasi_rasio', 'nilai']}). Transpor Ekman tegak lurus isobath 200 m hanya {fmt(ek('ekman_M_cross_isobath', 'Pita tepi paparan (isobath 200 m)', 'timur'))} m²/s,
   jauh lebih kecil dari transpor total ±{fmt(R('Domain Arafura', 'M_ekman_JJA_m2s'), 1)} m²/s. Kämpf (2016) menjelaskan upwelling Arafura barat laut lewat arus bawah
   (undercurrent) yang membawa air lereng Laut Banda, bukan Ekman lokal; mekanisme itu tidak terukur oleh rumus Ekman sederhana.
3. **Pendinginan SST tidak terlokalisasi.** SST turun ±{fmt(R('Domain Arafura', 'sst_DJF') - R('Domain Arafura', 'sst_JJA'), 1)} °C hampir sama di semua zona; SST dingin
   sendirian tidak bisa dipakai sebagai penanda upwelling di Arafura.
4. **Pertukaran zona tidak tegas.** Zona front (luas {fmt(100 * R('Zona front pasut', 'luas_frac'), 0)}%) menyumbang kenaikan terbesar; di sana angin musim timur yang
   lebih kencang dapat ikut mengaduk kolom air yang sebelumnya berlapis tipis, sehingga pengadukan pasut dan angin sulit dipisahkan.
""")
    panel_text("Menguji klaim dengan bukti yang bisa ditelusuri ke peta dan grafik.",
               "Rasio klorofil Jun–Agu/Des–Feb per zona; sumbangan kenaikan berbobot luas; korelasi spasial Spearman; korelasi antartahun 10 musim timur. "
               "Aturan putusan tertulis di claim_verdict.csv (skrip proc_06_claim_test.py).",
               "Upwelling/angin menjelaskan kenaikan musiman di tepi paparan dan variasi antartahunnya; pasut menjelaskan di mana klorofil tinggi sepanjang tahun. "
               "Karena itu klaim dinilai sebagian benar.",
               "Korelasi bukan sebab-akibat. Klorofil satelit di perairan pesisir keruh bisa bias tinggi. Sel bertetangga tidak independen, jadi ρ spasial bukan uji signifikansi.")

# ================================================================== PANEL 6
elif page == PAGES[5]:
    st.subheader("Kalkulator bagaimana-jika (nilai bawaan dari data Arafura)")
    t1, t2, t3 = st.tabs(["Simpson–Hunter h/U³", "Angin → Ekman", "Setup monsun"])
    with t1:
        import sys
        sys.path.insert(0, str(ROOT / "scripts"))
        from hu3_calculator import U_kritis, h_kritis, hu3, zona
        pts = csv("tidal_points.csv")
        nm = st.selectbox("Titik bawaan (TPXO10)", pts.name.tolist(), index=2)
        r = pts.set_index("name").loc[nm]
        c1, c2, c3 = st.columns(3)
        h = c1.slider("Kedalaman h (m)", 2.0, 250.0, float(round(r.depth_m, 1)), 0.5)
        U = c2.slider("Arus pasut U (m/s)", 0.01, 1.5, float(round(r.U_m2_ms, 3)), 0.01)
        Sc = c3.slider("Nilai kritis log₁₀(h/U³)", 2.3, 3.2, 2.7, 0.05)
        S = hu3(h, U)
        a, b, c = st.columns(3)
        a.metric("log₁₀(h/U³)", fmt(S))
        b.metric("U minimum agar teraduk", f"{fmt(U_kritis(h, Sc))} m/s")
        c.metric("h maksimum yang teraduk", f"{fmt(h_kritis(U, Sc), 0)} m")
        st.info(f"Kondisi: **{zona(S)}** (pita front 2,5–3,0). Bawaan: h dan U sumbu mayor M2 di “{nm}” dari tidal_points.csv. "
                f"Coba ubah U ke purnama ({fmt(r.U_spring_ms)} m/s) atau perbani ({fmt(r.U_neap_ms)} m/s).")
        st.caption("Arus 2× lebih kuat → daya pengadukan 8×; kolom 2× lebih dalam hanya butuh arus ∛2 ≈ 1,26× lebih kuat.")
    with t2:
        if need(EKS, "ekman_seasonal_summary.csv"):
            ws = ek("wind_speed", "Domain Arafura", "timur")
            tx, ty = ek("taux", "Domain Arafura", "timur"), ek("tauy", "Domain Arafura", "timur")
            ang0 = math.degrees(math.atan2(ty, tx))
            c1, c2, c3 = st.columns(3)
            W = c1.slider("Kecepatan angin U₁₀ (m/s)", 0.0, 15.0, float(round(ws, 1)), 0.1)
            ang = c2.slider("Arah angin bertiup KE (° dari timur, berlawanan jarum jam)", -180, 180, int(round(ang0)))
            lat = c3.slider("Lintang (°, selatan negatif)", -10.0, -5.0, -7.5, 0.1)
            RA, CD, RW, OM = 1.22, 1.3e-3, 1025.0, 7.2921e-5
            ux, vy = W * math.cos(math.radians(ang)), W * math.sin(math.radians(ang))
            txx, tyy = RA * CD * W * ux, RA * CD * W * vy
            f = 2 * OM * math.sin(math.radians(lat))
            Mx, My = tyy / (RW * f), -txx / (RW * f)
            a, b, c = st.columns(3)
            a.metric("|τ|", f"{fmt(math.hypot(txx, tyy), 3)} N m⁻²")
            b.metric("|M| Ekman", f"{fmt(math.hypot(Mx, My))} m² s⁻¹")
            c.metric("Arah transpor (° dari timur)", fmt(math.degrees(math.atan2(My, Mx)), 0))
            L = st.slider("Skala jarak perubahan angin L untuk w_E (km)", 50, 1000, 300, 25)
            st.metric("Orde w_E ≈ |τ|/(ρ|f|L)", f"{fmt(math.hypot(txx, tyy) / (RW * abs(f) * L * 1e3) * 86400)} m/hari")
            st.caption(f"Bawaan: rata-rata ERA5 Jun–Agu domain (U₁₀ {fmt(ws, 1)} m/s; arah τ {fmt(ang0, 0)}°). Konstanta ρa 1,22; C_D 1,3×10⁻³; ρw 1025. "
                       "Di belahan selatan transpor Ekman 90° ke kiri arah angin. τ ∝ U₁₀², jadi angin +10% → τ dan M +21%.")
    with t3:
        if SETUP is not None:
            s0 = SETUP.set_index("musim").loc["timur"]
            c1, c2, c3 = st.columns(3)
            tau = c1.slider("τ (N m⁻²)", 0.0, 0.25, float(round(s0.tau, 3)), 0.005)
            Lk = c2.slider("Panjang paparan searah angin L (km)", 100, 1200, int(round(s0.L_km)), 10)
            hh = c3.slider("Kedalaman rata-rata paparan h (m)", 10, 150, int(round(s0.h_rata2_paparan_m)), 1)
            st.metric("Setup Δη = τL/(ρgh)", f"{fmt(tau * Lk * 1e3 / (1025 * 9.81 * hh) * 100, 1)} cm")
            st.caption("Bawaan dari sla_setup.csv (musim timur). Paparan dangkal → setup besar (∝ 1/h).")

# ================================================================== PANEL 7
elif page == PAGES[6]:
    st.subheader("Skenario H8: musim timur pada tahun El Niño/IOD+ vs La Niña/IOD−")
    st.markdown("**Pertanyaan.** Bila musim timur terjadi bersamaan dengan El Niño atau IOD positif, apakah upwelling dan klorofil Arafura lebih kuat dibanding "
                "tahun La Niña/IOD negatif, dan perlukah KKP menggeser musim atau daerah penutupan?")
    if need(H8S, "h8_summary.csv"):
        c1, c2 = st.columns([1, 2])
        c1.markdown("**Kelompok tahun** (3 tertinggi / 3 terendah ONI+DMI Jun–Agu)")
        c1.dataframe(H8Y.round(2), hide_index=True, use_container_width=True)
        b1 = csv("h8_b1_check.csv")
        if b1 is not None:
            c1.markdown(f"**Uji B1 (τ ∝ U₁₀²):** rasio U₁₀ hangat/dingin {fmt(b1.rasio_U[0], 3)} → prediksi rasio τ {fmt(b1.prediksi_rasio_tau_dari_U2[0], 3)}; "
                        f"data {fmt(b1.rasio_tau_data[0], 3)}.")
        var = c2.selectbox("Variabel", ["chl_log", "tau", "M_ekman", "wE", "sst", "phi", "sla"],
                           format_func=lambda x: dict(chl_log="Klorofil (log₁₀)", tau="|τ|", M_ekman="|M| Ekman", wE="w_E", sst="SST", phi="φ", sla="SLA")[x])
        mus = c2.radio("Musim", ["timur", "peralihan2"], format_func=lambda x: SEASONS[x], horizontal=True)
        hy = csv("h8_yearly_values.csv")
        x = hy[(hy.variabel == var) & (hy.musim == mus) & (hy.kelompok != "netral")]
        fig = px.strip(x, x="region", y="nilai", color="kelompok", hover_data=["tahun"], height=380,
                       color_discrete_map=dict(hangat="#c2410c", dingin="#1d4ed8"))
        fig.update_layout(xaxis_title="", yaxis_title=x.satuan.iloc[0] if len(x) else "")
        c2.plotly_chart(fig, use_container_width=True)
        tb = H8S[(H8S.variabel == var) & (H8S.musim == mus)][["region", "hangat", "dingin", "selisih", "selisih_persen", "rasio_chl", "sebaran_hangat",
                                                              "sebaran_dingin", "tumpang_tindih"]]
        st.dataframe(tb.round(3), hide_index=True, use_container_width=True)
        st.markdown("**Peta selisih hangat − dingin (Jun–Agu)**")
        lay = st.selectbox("Layer", [k for k in LAYERS if k.startswith("H8")])
        opt = st.selectbox("Komposit", list(LAYERS[lay]["opts"]), index=2)
        ret = make_map(lay, opt, ["Front pasut utama (U_eq, kritis 2,7)"], height=460, key="h8map")
        click_table(ret)
        E = "Tepi paparan/laut dalam (>200 m)"
        panel_text(
            "Menjawab apakah tahun El Niño/IOD+ memperkuat upwelling dan klorofil musim timur, memakai pasut sebagai kontrol (pasut astronomis hampir sama tiap tahun).",
            "B1: τ ∝ U₁₀², M dan w_E ∝ τ (angin +10% → +21%). B3: komposit Jun–Agu dan Sep–Nov tiap kelompok untuk τ, M, w_E, SST, klorofil, φ, SLA; peta selisih; "
            "rata-rata per zona beserta sebaran tiap tahun (skrip proc_07_h8.py).",
            f"Tahun hangat: |τ| di tepi paparan +{fmt(h8('tau', E, 'selisih_persen'), 0)}%, |M| +{fmt(h8('M_ekman', E, 'selisih_persen'), 0)}%, SST "
            f"{fmt(h8('sst', E, 'selisih'), 1)} °C, φ {fmt(h8('phi', E, 'selisih_persen'), 0)}%, SLA {fmt(h8('sla', E, 'selisih'), 1)} cm, klorofil tepi paparan ×"
            f"{fmt(h8('chl_log', E, 'rasio_chl'))}. Di zona teraduk pasut klorofil ×{fmt(h8('chl_log', ZONES[0], 'rasio_chl'))} dan zona berlapis "
            f"×{fmt(h8('chl_log', ZONES[2], 'rasio_chl'))}. Jadi selisih klorofil terpusat di tepi paparan, bersama angin lebih kencang, muka laut lebih rendah, dan "
            "air lebih dingin: konsisten dengan upwelling yang lebih kuat. Zona pasut tetap subur di kedua kelompok. w_E hampir tidak berbeda, sehingga penguatan "
            "lebih mungkin lewat transpor/arus regional daripada Ekman pumping lokal.\n\n"
            "**Rekomendasi (B5).** Tidak perlu menggeser musim penutupan di pesisir teraduk pasut. Untuk tepi paparan barat Aru, pada tahun yang diprakirakan El Niño/IOD+ "
            "(prakiraan tersedia sejak Mei), produktivitas musim timur cenderung lebih tinggi; KKP dapat memprioritaskan penutupan/pemantauan di sana pada Jul–Sep tahun-tahun itu.",
            "Hanya 3 tahun per kelompok → indikatif, bukan uji statistik kuat; sebaran tiap tahun ditampilkan dan banyak yang tumpang tindih (kolom tumpang_tindih). "
            "2019 hangat terutama karena IOD+ (El Niño lemah). Komposit menunjukkan keterkaitan, bukan sebab-akibat.")

# ================================================================== PANEL 8
elif page == PAGES[7]:
    st.subheader("Metode, data, keterbatasan, repositori, pembagian kerja")
    st.markdown("""
#### Data (D1–D8)
| Kode | Produk | Versi / resolusi | Periode dipakai | Berkas mentah |
|---|---|---|---|---|
| D1 | UHSLC fast delivery Saumlaki (per jam); PSMSL RLR 2274 Saumlaki (bulanan) | mm, station zero | 2015–2021; 2008–2021 | `tide_station_uhslc_saumlaki.csv.csv`, `2274.rlrdata.txt` |
| D2 | TPXO10-atlas v2 (Egbert & Erofeeva, 2002) | 1/30°, 6 konstituen | statis | `tidal_model.nc` |
| D3 | CMEMS SEALEVEL_GLO_PHY_L4 (DUACS DT, all sat) | 0,125° harian, `sla` | 2015–2024 | `Sea Level Anomaly 2015-2025.nc` |
| D4 | CMEMS OSTIA L4 (METOFFICE-GLO-SST-L4-REP-OBS-SST) | 0,05° harian | 2015–2024 | `SST 2015-2025.nc` |
| D5 | CMEMS GlobColour L4 gap-free (cmems_obs-oc_glo_bgc-plankton_my_l4-gapfree-multi-4km_P1D) | 4 km harian, `CHL` | 2015–2024 | `Klorofil 2015-2025.nc` |
| D6 | CMEMS GLOBAL_MULTIYEAR_PHY_001_030 (GLORYS12V1) bulanan | 1/12°, 0–222 m | 2015–2024 | `ocean physich Monthly 2015-2025.nc` |
| D7 | ERA5 single levels per jam (u10, v10) | 0,25° | 2015–2024 | `Kecepatan Angin <tahun>.nc` |
| D8 | GEBCO 2026 grid | 15″ | statis | `batimetri.nc` |
| D10 | ONI (NOAA CPC); DMI HadISST1.1 (NOAA PSL) | bulanan | 2015–2024 | `oni.ascii.txt`, `dmi.had.long.data.txt` |

Tanggal unduh data: 7 Desember 2026. Data mentah sampai 2025 dipotong ke 2015–2024 saat diolah; berkas mentah tidak diubah.

#### Langkah dan rumus utama
1. **Pasut (tide_01, tide_02):** amplitudo/fase, Formzahl, elips arus, log₁₀(h/U³) dengan U_eq = [(3π/4)⟨|u|³⟩]^⅓ (6 konstituen), kritis 2,7 (Materi 7: 2,5–3,0).
2. **Klorofil & SST (proc_01):** harian → bulanan; klimatologi musiman/bulanan; anomali; |∇SST| per bulan; gradien SST dalam ±10 km dari front pasut vs di luarnya.
3. **Angin & Ekman (proc_02):** τ = ρa C_D|U₁₀|U₁₀ per jam (ρa 1,22; C_D 1,3×10⁻³) → bulanan; M = (τy, −τx)/(ρw f); w_E = curl(τ/f)/ρw (positif naik); transpor tegak lurus isobath 200 m; transpor menjauhi pantai selatan Papua.
4. **Stratifikasi (proc_03):** TEOS-10 (gsw) → ρ; φ = (1/H)∫(ρ̄ − ρ) g z dz.
5. **Muka laut (proc_04):** SLA bulanan, harmonik tahunan/setengah tahunan, PSMSL, setup Δη ≈ τL/(ρgh).
6. **Stasiun (proc_05):** QC, UTide, validasi TPXO, residu, Godin, Welch.
7. **Uji klaim (proc_06) & H8 (proc_07).**

Zona: teraduk log₁₀(h/U_eq³) < 2,5; front 2,5–3,0; berlapis > 3,0 (h < 200 m); tepi paparan/laut dalam h ≥ 200 m (GEBCO).
Musim: barat Des–Feb, peralihan I Mar–Mei, timur Jun–Agu, peralihan II Sep–Nov.
""")
    st.markdown("""
#### Keterbatasan
- Klorofil satelit di perairan pesisir keruh (Papua selatan, Selat Torres) dapat bias tinggi oleh sedimen dan bahan organik terlarut; zona teraduk pasut paling terdampak.
- GLORYS hanya diunduh 0–222 m: di ±6% sel laut yang lebih dalam, φ mewakili 222 m teratas. GLORYS adalah reanalisis, bukan pengamatan.
- Kriteria h/U³ memakai nilai kritis acuan 2,7 (Materi 7, dikalibrasi di perairan lain); fluks panas tropis yang lebih besar menurunkan nilai kritis. Sensitivitas 2,5/2,7/3,0 → luas teraduk 38/53/70%.
- Ekman memakai C_D konstan; ERA5 0,25° kasar untuk curl dekat pantai; mekanisme arus bawah (Kämpf, 2016) tidak tertangkap rumus Ekman.
- Stasiun pasut hanya Saumlaki (di luar domain, 2015–2021).
- H8: 3 tahun per kelompok; indikatif.
- Korelasi tidak membuktikan sebab-akibat.

#### Pengukuran lapangan yang diperlukan (B5)
- Transek CTD + nutrien (nitrat, fosfat, silikat) + klorofil in situ melintang front pasut (Pulau Kolepom → Kep. Aru) dan melintang tepi paparan barat Aru, pada Des–Feb dan Jul–Sep.
- Sampel kekeruhan/TSS untuk mengoreksi klorofil satelit di pesisir Papua.
- Mooring ADCP + rantai termistor di tepi paparan barat Aru (arus bawah/upwelling) dan di zona front (siklus purnama–perbani).
- Stasiun pasut di Dobo atau Merauke.

#### Repositori dan reprodusibilitas
Kode dan data turunan ada di repositori GitHub publik kelompok (tag `v1.0-final`). Urutan menjalankan ulang ada di `README.md`. Dashboard hanya membaca `data/processed/`.

#### Pembagian kerja
| No | Nama (NIM) | Peran | Tugas | Panel | Ringkasan teknis |
|---|---|---|---|---|---|
| 1 | Rifki Fathur Rohman (12924010) | Koordinator; pasang surut dan front | TPXO10 (cotidal, elips arus, Formzahl), h/U³ & front Simpson–Hunter, pergeseran front purnama–perbani, validasi stasiun Saumlaki | 2 (layer pasut), 3 (stasiun) | B1 analisis skala, B3 hitungan 1; penyunting akhir |
| 2 | Muhammad Darrel Izzaki Adam (12924003) | Angin dan upwelling | ERA5 per jam, tegangan angin, transpor Ekman, w_E, indeks upwelling tepi paparan | 2 (angin/Ekman), 6 (kalkulator angin) | B3 hitungan 2 |
| 3 | Fazle Merah Mawla Andi (12923002) | Stratifikasi | GLORYS12 (TEOS-10, N², φ bulanan), peta tiga zona | 2 (PEA), 3 (deret φ) | B3 hitungan 3 |
| 4 | Farrel Abhirama (12924025) | Muka laut dan variasi antartahun | SLA & PSMSL (siklus musiman, setup monsun), ONI/DMI, skenario H8 | 3 (SLA), 7 (H8) | B3 hitungan 4, H8, B5 |
| 5 | Natan Ivanoely Siregar (12924051) | Produktivitas dan dashboard | Klorofil & SST (klimatologi, anomali, front SST), WebGIS Streamlit, repo GitHub | 1, 4, 5, 8; integrasi | B2, B4 uji klaim, ringkasan awam |

Dikerjakan bersama: uji klaim B4, proposal H3, simulasi tanya jawab.
*Penulisan kode pengolahan dan dashboard dibantu AI (Claude); seluruh hasil diperiksa dan diinterpretasikan oleh anggota kelompok.*

#### Pustaka
- Bowers, D. G., & Simpson, J. H. (1987). Mean position of tidal fronts in European-shelf seas. *Continental Shelf Research*, 7(1), 35–44. https://doi.org/10.1016/0278-4343(87)90062-8
- Egbert, G. D., & Erofeeva, S. Y. (2002). Efficient inverse modeling of barotropic ocean tides. *Journal of Atmospheric and Oceanic Technology*, 19(2), 183–204.
- Kämpf, J. (2016). On the majestic seasonal upwelling system of the Arafura Sea. *Journal of Geophysical Research: Oceans*, 121(2), 1218–1228. https://doi.org/10.1002/2015JC011197
- Pingree, R. D., & Griffiths, D. K. (1978). Tidal fronts on the shelf seas around the British Isles. *Journal of Geophysical Research*, 83(C9), 4615–4622.
- Pugh, D. T. (1987). *Tides, Surges and Mean Sea-Level*. John Wiley & Sons.
- Sheehan, P. M. F., dkk. (2018). Shelf sea tidal currents and mixing fronts determined from ocean glider observations. *Ocean Science*, 14, 225–236. https://doi.org/10.5194/os-14-225-2018
- Simpson, J. H., & Hunter, J. R. (1974). Fronts in the Irish Sea. *Nature*, 250, 404–406.
- Simpson, J. H., & Sharples, J. (2012). *Introduction to the Physical and Biological Oceanography of Shelf Seas*. Cambridge University Press.
- Perangkat lunak: pyTMD (Sutterley), UTide (port Python, github.com/wesleybowman/UTide), GSW-Python (TEOS-10), xarray, Streamlit, Folium, Plotly.
""")
    found = sorted(p.relative_to(PROC).as_posix() for p in PROC.rglob("*") if p.is_file())
    with st.expander(f"Berkas hasil olahan yang terdeteksi ({len(found)})"):
        st.write(found)

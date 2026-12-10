"""Gambar pratinjau statis (PNG) untuk ringkasan teknis dan cek cepat. Bukan layer dashboard.
Keluaran: outputs/figures_analisis/*.png
"""
import json

import matplotlib
import numpy as np
import pandas as pd
import rasterio

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import common as C  # noqa: E402

OUT = C.ROOT / "outputs/figures_analisis"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 9})


def tif(rel):
    with rasterio.open(C.PROC / rel) as s:
        return s.read(1), [s.bounds.left, s.bounds.right, s.bounds.bottom, s.bounds.top]


def front(ax, name="tidal_front_all_constituents.geojson", **kw):
    gj = json.load(open(C.PROC / name))
    for f in gj["features"]:
        g = f["geometry"]
        for ln in (g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]):
            ln = np.array(ln)
            ax.plot(ln[:, 0], ln[:, 1], **({"color": "k", "lw": 0.7} | kw))


def panel(ax, rel, cmap, vmin, vmax, title, unit, fr=True):
    a, ext = tif(rel)
    im = ax.imshow(a, extent=ext, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    if fr:
        front(ax)
    ax.set_title(title, fontsize=9)
    ax.set_xlim(133, 141); ax.set_ylim(-10, -5)
    plt.colorbar(im, ax=ax, shrink=0.85, label=unit)


# Gambar 1: zona pasut dan klorofil
fig, ax = plt.subplots(2, 2, figsize=(10, 6.2))
panel(ax[0, 0], "tidal_rasters/log_hu3_eq.tif", "RdBu", 1.5, 4.5, "(a) log10(h/U_eq^3), garis = kritis 2,7", "log10(m-2 s3)")
panel(ax[0, 1], "rasters/sst_grad_timur.tif", "magma", 0, 0.02, "(b) |grad SST| Jun-Agu", "degC/km")
panel(ax[1, 0], "rasters/chl_log_timur.tif", "viridis", -1.3, 0.8, "(c) log10 klorofil Jun-Agu", "log10(mg m-3)")
panel(ax[1, 1], "rasters/chl_ratio_timur_barat.tif", "PuOr_r", 0, 4, "(d) rasio klorofil Jun-Agu / Des-Feb", "rasio")
fig.tight_layout(); fig.savefig(OUT / "fig1_zona_pasut_klorofil.png", dpi=150); plt.close(fig)

# Gambar 2: angin/Ekman musim timur
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
panel(ax[0], "rasters/wE_timur.tif", "RdBu_r", -3, 3, "(a) w_E Jun-Agu (+ naik) dan vektor tau", "m/hari")
panel(ax[1], "rasters/pea_timur.tif", "cividis", 0, 600, "(b) phi Jun-Agu", "J m-3")
gj = json.load(open(C.PROC / "wind_ekman_vectors_timur.geojson"))
xy = np.array([f["geometry"]["coordinates"] for f in gj["features"]])
pr = pd.DataFrame([f["properties"] for f in gj["features"]])
ax[0].quiver(xy[:, 0], xy[:, 1], pr.taux, pr.tauy, color="#065f46", scale=1.2, width=0.004)
ax[0].quiver(xy[:, 0], xy[:, 1], pr.Mx, pr.My, color="#7c2d12", scale=60, width=0.003)
fig.tight_layout(); fig.savefig(OUT / "fig2_ekman_pea_timur.png", dpi=150); plt.close(fig)

# Gambar 3: siklus musiman per zona
Z = C.REGIONS[1:]
items = [("chl_timeseries.csv", "chl", "Klorofil (mg m-3)"), ("sst_timeseries.csv", "sst", "SST (degC)"),
         ("pea_timeseries.csv", "phi", "phi (J m-3)"), ("ekman_timeseries.csv", "tau", "|tau| (N m-2)")]
fig, ax = plt.subplots(1, 4, figsize=(11, 2.8))
for a, (f, v, lab) in zip(ax, items):
    d = pd.read_csv(C.PROC / f)
    d = d[d.variable == v]
    d["m"] = pd.to_datetime(d.date).dt.month
    for z in Z:
        c = d[d.region == z].groupby("m").value.mean()
        a.plot(c.index, c.values, marker=".", label=z)
    a.set_title(lab, fontsize=9); a.set_xticks(range(1, 13, 2))
    if v == "phi":
        a.set_yscale("log")
ax[0].legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(OUT / "fig3_siklus_musiman_zona.png", dpi=150); plt.close(fig)

# Gambar 4: H8 selisih
fig, ax = plt.subplots(1, 3, figsize=(11, 2.9))
panel(ax[0], "rasters/h8_chl_log_timur_selisih.tif", "RdBu_r", -0.3, 0.3, "(a) log10 klorofil, hangat - dingin", "log10")
panel(ax[1], "rasters/h8_sst_timur_selisih.tif", "RdBu_r", -1.5, 1.5, "(b) SST, hangat - dingin", "degC")
panel(ax[2], "rasters/h8_tau_timur_selisih.tif", "RdBu_r", -0.03, 0.03, "(c) |tau|, hangat - dingin", "N m-2")
fig.tight_layout(); fig.savefig(OUT / "fig4_h8_selisih.png", dpi=150); plt.close(fig)

# Gambar 5: muka laut dan stasiun
fig, ax = plt.subplots(1, 2, figsize=(10, 2.8))
ps = pd.read_csv(C.PROC / "psmsl_saumlaki_seasonal.csv")
ax[0].plot(ps.month, ps.psmsl_saumlaki_mm, "o-", label="PSMSL Saumlaki 2008-2021")
ax[0].plot(ps.month, ps.sla_sel_terdekat_mm, "s-", label="SLA DUACS 133 BT 2015-2024")
ax[0].set_title("(a) siklus musiman muka laut (mm)", fontsize=9); ax[0].legend(fontsize=7)
sp = pd.read_csv(C.PROC / "station_spectrum.csv")
ax[1].loglog(sp.freq_cpd[1:], sp.psd_mentah_m2_per_cpd[1:], label="mentah")
ax[1].loglog(sp.freq_cpd[1:], sp.psd_residu_m2_per_cpd[1:], label="residu")
ax[1].set_xlabel("siklus/hari"); ax[1].set_title("(b) spektrum Welch Saumlaki 2015-2020", fontsize=9); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(OUT / "fig5_mukalaut_stasiun.png", dpi=150); plt.close(fig)
print("gambar disimpan di", OUT)

"""
Kalkulator "bagaimana jika" Simpson-Hunter untuk Panel 6 dashboard.
Dipakai pembuat dashboard: from hu3_calculator import hu3, zona, U_kritis, h_kritis

Rumus:  S = log10(h / U^3)   [h dalam m, U amplitudo arus pasut rata-rata kedalaman dalam m/s]
        kolom air teraduk pasut bila S < S_kritis (default 2,7)
Nilai bawaan diambil dari data/processed/csv/tidal_points.csv (hasil TPXO10), bukan angka karangan.
"""
import math

S_KRITIS = 2.7
BAND = (2.5, 3.0)


def hu3(h_m: float, U_ms: float) -> float:
    """log10(h/U^3)."""
    if h_m <= 0 or U_ms <= 0:
        return float("nan")
    return math.log10(h_m / U_ms ** 3)


def zona(S: float) -> str:
    if math.isnan(S):
        return "tidak terdefinisi"
    if S < BAND[0]:
        return "teraduk pasut (kolom air homogen)"
    if S <= BAND[1]:
        return "zona front pasut (transisi)"
    return "berlapis (stratifikasi bisa bertahan)"


def U_kritis(h_m: float, S_kritis: float = S_KRITIS) -> float:
    """Arus minimum (m/s) agar kolom setebal h teraduk: U = (h / 10^S)^(1/3)."""
    return (h_m / 10 ** S_kritis) ** (1 / 3)


def h_kritis(U_ms: float, S_kritis: float = S_KRITIS) -> float:
    """Kedalaman maksimum (m) yang masih teraduk oleh arus U: h = 10^S * U^3."""
    return 10 ** S_kritis * U_ms ** 3


if __name__ == "__main__":
    # contoh: titik "Paparan tengah Arafura" (h = 57,8 m; U_eq rata-rata 0,42 m/s dari tidal_timeseries.csv)
    h, U = 57.8, 0.42
    S = hu3(h, U)
    print(f"S = {S:.2f} -> {zona(S)}; U kritis = {U_kritis(h):.2f} m/s; h kritis = {h_kritis(U):.0f} m")
    # bila arus melemah 20 % (perbani)
    S2 = hu3(h, 0.8 * U)
    print(f"arus -20% : S = {S2:.2f} -> {zona(S2)}")

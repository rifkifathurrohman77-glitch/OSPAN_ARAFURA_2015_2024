from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data/processed"
PROC.mkdir(parents=True, exist_ok=True)
# Build a unified monthly table from actual processed outputs only.
frames = []
for fname in ["ekman_monthly.csv", "sst_monthly.csv", "chlorophyll_monthly.csv", "sla_monthly.csv", "phi_monthly.csv"]:
    p = PROC / fname
    if p.exists():
        df = pd.read_csv(p)
        frames.append(df)
        print("Loaded", fname, len(df), "rows")
if not frames:
    raise SystemExit("Belum ada CSV hasil olahan. Jalankan proses data sumber terlebih dahulu.")
# Normalize a common month key if files have a time/date column
merged = None
for df in frames:
    timecol = next((c for c in ["valid_time", "time", "date", "month"] if c in df.columns), None)
    if timecol is None:
        print("Skip merge: tidak ada kolom waktu pada", df.columns.tolist())
        continue
    df = df.copy()
    df["month"] = pd.to_datetime(df[timecol]).dt.to_period("M").astype(str)
    df = df.drop(columns=[timecol])
    merged = df if merged is None else merged.merge(df, on="month", how="outer")
if merged is not None:
    merged.sort_values("month").to_csv(PROC / "monthly_master.csv", index=False)
    print("Saved monthly_master.csv", merged.shape)

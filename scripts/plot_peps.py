from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

csv_path = Path("results/peps_2x2_scan.csv")
out_dir = Path("results")
out_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(csv_path)

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)

axes[0].plot(df["d_max"], df["last_trunc_err"], marker="o", linewidth=2)
axes[0].set_xlabel("Bond dimension d_max")
axes[0].set_ylabel("Max truncation error")
axes[0].set_title("2D PEPS Simple Update Error vs d_max")
axes[0].grid(True, alpha=0.3)

axes[1].plot(df["d_max"], df["runtime_ms"], marker="s", linewidth=2, color="#d62728")
axes[1].set_xlabel("Bond dimension d_max")
axes[1].set_ylabel("Runtime (ms)")
axes[1].set_title("2D PEPS Runtime vs d_max")
axes[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(out_dir / "peps_truncation_scan.png")
print("Saved results/peps_truncation_scan.png")
import pandas as pd
import matplotlib.pyplot as plt
import glob
import numpy as np
import re
import seaborn as sns
import scienceplots  # noqa: F401
from pathlib import Path

# Anchored to this file's own location (scripts/) rather than the caller's
# cwd -- matches the pattern in model/intersections_lean_code.py.
REPO_ROOT = Path(__file__).resolve().parent.parent

# === Configuration ===
SHOW_PLOTS = False  # Set to True to display plots interactively
USE_NEW_STYLING = True  # Toggle between new (higher DPI, larger fonts) and old styling

FILL_WITH_BORDERS_ONLY = False  # Set to True to replace solid fills with thin dotted boundary lines
LINE_WIDTH = 2

plt.rcParams.update({
        'font.size': 14,
        'axes.titlesize': 14,
        'axes.labelsize': 12,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
        'legend.fontsize': 12
    })

if USE_NEW_STYLING:
    plt.style.use(["science", "no-latex"])
    sns.set_palette("colorblind")
    plt.rcParams.update({
        'figure.dpi': 300,
        'font.size': 18,
        'axes.titlesize': 16,
        'axes.labelsize': 14,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
        'legend.fontsize': 12
    })
    plt.rcParams.update({'figure.dpi': 100})  # Fix for plt.show() creating giant windows

# === Pfad zu deinen CSV-Dateien ===
files = glob.glob(
    str(REPO_ROOT / "results" / "ACSOS" / "ACSOS_SISMO" / "*.csv")
)

print(f"Found {len(files)} CSV files.")

data_by_food = {}

# === CSV-Dateien laden und Mixing Ratio berechnen ===
for filename in files:
    # food=5, food=10, ... aus Dateiname extrahieren
    match = re.search(r"food=(\d+)", filename)

    if not match:
        print(f"Skipped file, no food value found: {filename}")
        continue

    food = int(match.group(1))
    df = pd.read_csv(filename)

    # Prüfen, ob nötige Spalten vorhanden sind
    required_cols = {"blue", "yellow", "green"}
    if not required_cols.issubset(df.columns):
        print(f"Skipped file, missing columns: {filename}")
        print("Columns found:", df.columns.tolist())
        continue

    # Mixing Ratio laut Paper:
    # M(t) = p_green(t) = green / (blue + yellow + green)
    total = df["blue"] + df["yellow"] + df["green"]
    M = df["green"] / total.replace(0, np.nan)
    M = M.fillna(0)

    if food not in data_by_food:
        data_by_food[food] = []

    data_by_food[food].append(M.values)

    print(f"Loaded: {filename} | food={food} | time steps={len(M)}")

print("Food groups found:", sorted(data_by_food.keys()))

if not data_by_food:
    raise ValueError("No valid data found. Check file names and CSV columns.")


# === Hilfsfunktion: Zeitpunkt bis Schwelle ===
def time_to_threshold(M, threshold):
    """
    Gibt den ersten Zeitpunkt zurück, an dem M(t) >= threshold.
    Falls die Schwelle nie erreicht wird, wird NaN zurückgegeben.
    """
    indices = np.where(M >= threshold)[0]
    if len(indices) == 0:
        return np.nan
    return indices[0]


# === Plot: Mean M(t) mit Standardabweichung ===
plt.figure(figsize=(8, 6))

summary_rows = []

for food, runs in sorted(data_by_food.items()):
    # Falls Runs unterschiedliche Länge haben: auf maximale Länge mit letztem Wert auffüllen
    max_len = max(len(r) for r in runs)
    padded_runs = []
    for r in runs:
        if len(r) < max_len:
            padded_runs.append(np.pad(r, (0, max_len - len(r)), mode='edge'))
        else:
            padded_runs.append(r)
    runs = np.array(padded_runs)

    mean_M = np.mean(runs, axis=0)
    std_M = np.std(runs, axis=0)

    time = np.arange(max_len)

    # Mittelwertkurve
    line, = plt.plot(
        time,
        mean_M,
        linewidth=LINE_WIDTH,
        label=f"{food} food sources"
    )
    color = line.get_color()

    # Streuungsband
    if FILL_WITH_BORDERS_ONLY:
        plt.plot(time, np.maximum(mean_M - std_M, 0), color=color, linestyle=":", linewidth=1, alpha=0.7)
        plt.plot(time, np.minimum(mean_M + std_M, 1), color=color, linestyle=":", linewidth=1, alpha=0.7)
    else:
        plt.fill_between(
            time,
            np.maximum(mean_M - std_M, 0),
            np.minimum(mean_M + std_M, 1),
            color=color,
            alpha=0.2
        )

    # === t0.5 / t0.9 pro Run berechnen ===
    t05_values = []
    t09_values = []
    final_values = []

    for run in runs:
        t05_values.append(time_to_threshold(run, 0.5))
        t09_values.append(time_to_threshold(run, 0.9))
        final_values.append(run[-1])

    t05_values = np.array(t05_values)
    t09_values = np.array(t09_values)
    final_values = np.array(final_values)

    # Zusammenfassung pro Food-Level
    summary_rows.append({
        "Food sources": food,
        "Runs": len(runs),
        "Mean t0.5": np.nanmean(t05_values),
        "Std t0.5": np.nanstd(t05_values),
        "Reached t0.5": np.sum(~np.isnan(t05_values)),
        "Mean t0.9": np.nanmean(t09_values),
        "Std t0.9": np.nanstd(t09_values),
        "Reached t0.9": np.sum(~np.isnan(t09_values)),
        "Mean final M(T)": np.nanmean(final_values),
        "Std final M(T)": np.nanstd(final_values)
    })

plt.xlabel("Time step")
plt.ylabel("Mixing ratio M(t)")
plt.title("Information mixing for different numbers of food sources")
plt.ylim(0, 1)
plt.axhline(y=0.5, color='gray', linestyle=':', alpha=0.7, zorder=1)
plt.legend()
plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()

plt.savefig(str(REPO_ROOT / "mixing_food_comparison.png"), dpi=300)
if SHOW_PLOTS:
    plt.show()

print("Saved plot as mixing_food_comparison.png")


# === Plot: Small Multiples (Faceted Plot) ===
use_common_x_range = True  # Flag: Use max length across all simulations for x-axis
override_x_range = 0      # If > 0, overrides use_common_x_range and forces this x max

effective_sharex = use_common_x_range or (override_x_range > 0)

num_plots = len(data_by_food)

# Special case: exactly 5 food levels -> 3 plots on top row, 2 centered on bottom row
special_5_layout = (num_plots == 5)

if special_5_layout:
    rows, cols = 2, 3
elif num_plots < 5:
    rows, cols = 1, num_plots
else:
    cols = 3
    rows = (num_plots + cols - 1) // cols

if special_5_layout:
    fig = plt.figure(figsize=(3.5 * cols, 3.5 * rows))
    gs = fig.add_gridspec(2, 6)

    ax0 = fig.add_subplot(gs[0, 0:2])
    shared_x = ax0 if effective_sharex else None
    ax1 = fig.add_subplot(gs[0, 2:4], sharex=shared_x, sharey=ax0)
    ax2 = fig.add_subplot(gs[0, 4:6], sharex=shared_x, sharey=ax0)
    ax3 = fig.add_subplot(gs[1, 1:3], sharex=shared_x, sharey=ax0)
    ax4 = fig.add_subplot(gs[1, 3:5], sharex=shared_x, sharey=ax0)

    axes = [ax0, ax1, ax2, ax3, ax4]
    bottom_indices = {3, 4}   # bottom row -> gets the x-axis label
    left_indices = {0, 3}    # leftmost plot of each row -> gets the y-axis label
else:
    fig, axes = plt.subplots(rows, cols, figsize=(3.5 * cols, 3.5 * rows), sharey=True, sharex=effective_sharex, squeeze=False)
    axes = axes.flatten()
    bottom_indices = {i for i in range(num_plots) if i + cols >= num_plots}
    left_indices = {i for i in range(num_plots) if i % cols == 0}

global_max_len = 0
if override_x_range > 0:
    global_max_len = override_x_range
elif use_common_x_range:
    global_max_len = max(max(len(r) for r in runs) for runs in data_by_food.values()) - 1

for i, (food, runs) in enumerate(sorted(data_by_food.items())):
    ax = axes[i]
    max_len = max(len(r) for r in runs)
    padded_runs = []
    for r in runs:
        if len(r) < max_len:
            padded_runs.append(np.pad(r, (0, max_len - len(r)), mode='edge'))
        else:
            padded_runs.append(r)
    runs_arr = np.array(padded_runs)
    
    mean_M = np.mean(runs_arr, axis=0)
    std_M = np.std(runs_arr, axis=0)
    time = np.arange(max_len)
    
    color = f"C{i % 10}"
    ax.plot(time, mean_M, linewidth=LINE_WIDTH, color=color)
    
    if FILL_WITH_BORDERS_ONLY:
        ax.plot(time, np.maximum(mean_M - std_M, 0), color=color, linestyle=":", linewidth=1, alpha=0.7)
        ax.plot(time, np.minimum(mean_M + std_M, 1), color=color, linestyle=":", linewidth=1, alpha=0.7)
    else:
        ax.fill_between(time, np.maximum(mean_M - std_M, 0), np.minimum(mean_M + std_M, 1), alpha=0.2, color=color)
    
    ax.set_title(f"{food} information sources")
    ax.set_ylim(0, 1)
    ax.axhline(y=0.5, color='gray', linestyle=':', alpha=0.7, zorder=1)
    if override_x_range > 0 or use_common_x_range:
        ax.set_xlim(0, global_max_len)
        
    ax.grid(True, linestyle="--", alpha=0.5)
    
    # X-Achsen-Label für die untersten Plots jeder Spalte/Zeile
    if i in bottom_indices:
        ax.set_xlabel("Time step")
        if override_x_range > 0 or use_common_x_range:
            ax.tick_params(labelbottom=True)
    elif special_5_layout and effective_sharex:
        ax.tick_params(labelbottom=False)

    if i in left_indices:
        ax.set_ylabel("Mixing ratio M(t)")

# Verbleibende leere Subplots verstecken (nur relevant für das reguläre Grid)
for j in range(num_plots, len(axes)):
    fig.delaxes(axes[j])

#plt.suptitle("Information mixing per information source", y=1.02)
plt.tight_layout()

plt.savefig(str(REPO_ROOT / "mixing_food_comparison_faceted.png"), dpi=300, bbox_inches="tight")
if SHOW_PLOTS:
    plt.show()

print("Saved plot as mixing_food_comparison_faceted.png")


# === Tabelle erstellen ===
summary = pd.DataFrame(summary_rows)

# Schöner runden
summary_rounded = summary.copy()
numeric_cols = summary_rounded.select_dtypes(include=[np.number]).columns
summary_rounded[numeric_cols] = summary_rounded[numeric_cols].round(3)

print("\n=== Summary Table ===")
print(summary_rounded.to_string(index=False))

# Tabelle als CSV speichern
summary_rounded.to_csv("mixing_summary_table.csv", index=False)

print("\nSaved table as mixing_summary_table.csv")


# === Optional: zusätzlicher Plot t0.5 gegen Food Sources ===
plt.figure(figsize=(7, 5))

valid_t05 = summary.dropna(subset=["Mean t0.5"])

plt.errorbar(
    valid_t05["Food sources"],
    valid_t05["Mean t0.5"],
    yerr=valid_t05["Std t0.5"],
    marker="o",
    linewidth=LINE_WIDTH,
    capsize=4
)

plt.xlabel("Number of food sources")
plt.ylabel("Time to reach M(t) ≥ 0.5")
plt.title("Time to 50% information mixing")
plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()

plt.savefig(str(REPO_ROOT / "time_to_50_mixing.png"), dpi=300)
if SHOW_PLOTS:
    plt.show()

print("Saved plot as time_to_50_mixing.png")

# === Plot: Final Mixing ===
plt.figure(figsize=(7, 5))

plt.errorbar(
    summary["Food sources"],
    summary["Mean final M(T)"],
    yerr=summary["Std final M(T)"],
    marker="o",
    linewidth=LINE_WIDTH,
    capsize=4
)

plt.xlabel("Number of food sources")
plt.ylabel("Final mixing ratio M(T)")
plt.title("Final information mixing")
plt.ylim(0, 1)
plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()

plt.savefig(str(REPO_ROOT / "final_mixing_by_food.png"), dpi=300)
if SHOW_PLOTS:
    plt.show()

print("Saved plot as final_mixing_by_food.png")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path


def plot_slice_analysis(slices_info, distances, title_name="", save=False, y_max=None, output_dir="outputs"):
    """Plot slice analysis and optionally save.

    If save=True, the figure is saved to:
        {output_dir}/{title_name}.png

    output_dir can be an absolute path or a path relative to the working directory.
    """
    y_vals = np.array([s["y_mid"] for s in slices_info])
    if y_vals.size == 0:
        raise ValueError("No slices found: slices_info is empty")

    y_vals = y_vals - y_vals.min()  # normalize to start at 0

    radius = [s["radius"] for s in slices_info]
    errors = [s["error"] for s in slices_info]

    fig, ax1 = plt.subplots(figsize=(10, 6))

    ax1.set_xlabel("Position along axis (mm)")
    ax1.set_ylabel("Distance to regression line (mm)", color="tab:green")
    ax1.plot(y_vals, distances, marker="o", color="tab:green", label="Distance to line")
    ax1.tick_params(axis="y", labelcolor="tab:green")
    ax1.set_xlim(left=0)

    if isinstance(y_max, (int, float)):
        ax1.set_ylim(-y_max, y_max)
    elif isinstance(y_max, (tuple, list)) and len(y_max) == 6:
        ax1.set_ylim(y_max[0], y_max[1])

    ax2 = ax1.twinx()
    ax2.set_ylabel("Radius (mm)", color="tab:blue")
    ax2.plot(y_vals, radius, marker="s", linestyle="--", color="tab:blue", label="Radius")
    ax2.tick_params(axis="y", labelcolor="tab:blue")

    if isinstance(y_max, (int, float)):
        ax2.set_ylim(-y_max, y_max)
    elif isinstance(y_max, (tuple, list)) and len(y_max) == 6:
        ax2.set_ylim(y_max[2], y_max[3])

    ax3 = ax1.twinx()
    ax3.spines["right"].set_position(("outward", 60))
    ax3.set_ylabel("Fit RMS error", color="tab:red")
    ax3.plot(y_vals, errors, marker="x", linestyle=":", color="tab:red", label="Fit error")
    ax3.tick_params(axis="y", labelcolor="tab:red")

    if isinstance(y_max, (int, float)):
        ax3.set_ylim(-y_max, y_max)
    elif isinstance(y_max, (tuple, list)) and len(y_max) == 6:
        ax3.set_ylim(y_max[4], y_max[5])

    plt.title(f"Slice Analysis: Distance, Radius, and Error {title_name}")
    fig.tight_layout()

    if save:
        out_dir = Path(output_dir).expanduser().resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        filename = out_dir / f"{title_name if title_name else 'slice_analysis'}.png"
        plt.savefig(str(filename), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved plot to {filename}")
    else:
        plt.show()


def plot_slice_analysis_old(slices_info, distances, title_name="", save=False, y_max=None, output_dir="outputs"):
    # kept for backward compatibility
    y_vals = [s["y_mid"] for s in slices_info]
    radius = [s["radius"] for s in slices_info]
    errors = [s["error"] for s in slices_info]

    fig, ax1 = plt.subplots(figsize=(10, 6))

    ax1.set_xlabel("Y position (slice mid)")
    ax1.set_ylabel("Distance to regression line (mm)", color="tab:green")
    ax1.plot(y_vals, distances, marker="o", color="tab:green", label="Distance to line")
    ax1.tick_params(axis="y", labelcolor="tab:green")

    if isinstance(y_max, (int, float)):
        ax1.set_ylim(-y_max, y_max)
    elif isinstance(y_max, (tuple, list)) and len(y_max) == 6:
        ax1.set_ylim(y_max[0], y_max[1])

    ax2 = ax1.twinx()
    ax2.set_ylabel("Radius (mm)", color="tab:blue")
    ax2.plot(y_vals, radius, marker="s", linestyle="--", color="tab:blue", label="Axis ratio (a/b)")
    ax2.tick_params(axis="y", labelcolor="tab:blue")

    if isinstance(y_max, (int, float)):
        ax2.set_ylim(-y_max, y_max)
    elif isinstance(y_max, (tuple, list)) and len(y_max) == 6:
        ax2.set_ylim(y_max[2], y_max[3])

    ax3 = ax1.twinx()
    ax3.spines["right"].set_position(("outward", 60))
    ax3.set_ylabel("Fit RMS error", color="tab:red")
    ax3.plot(y_vals, errors, marker="x", linestyle=":", color="tab:red", label="Fit error")
    ax3.tick_params(axis="y", labelcolor="tab:red")

    if isinstance(y_max, (int, float)):
        ax3.set_ylim(-y_max, y_max)
    elif isinstance(y_max, (tuple, list)) and len(y_max) == 6:
        ax3.set_ylim(y_max[4], y_max[5])

    plt.title(f"Slice Analysis: Distance, Axis Ratio, and Error {title_name}")
    fig.tight_layout()

    if save:
        out_dir = Path(output_dir).expanduser().resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        filename = out_dir / f"{title_name if title_name else 'slice_analysis'}.png"
        plt.savefig(str(filename), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved plot to {filename}")
    else:
        plt.show()

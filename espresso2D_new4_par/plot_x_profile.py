#!/usr/bin/env python3
"""
Plot x-profiles from OpenFOAM averaged profile files.
"""

from pathlib import Path
import re
import argparse
import sys
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import matplotlib as mpl

# -------------------------------------------------
# Paths
# -------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
PROFILES_DIR = SCRIPT_DIR / "profiles"
FIGURES_DIR = SCRIPT_DIR / "figures"

# -------------------------------------------------
# Matplotlib style
# -------------------------------------------------

try:
    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "font.size": 11,
        "axes.labelsize": 12,
        "legend.fontsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "axes.linewidth": 0.8,
        "lines.linewidth": 2.0,
        "legend.frameon": True,
        "legend.framealpha": 0.9,
        "legend.fancybox": False,
        "legend.edgecolor": "black",
        "figure.dpi": 300,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
        "grid.color": "gray",
        "grid.alpha": 0.3,
        "grid.linewidth": 0.5,
        "grid.linestyle": "--",
    })
except:
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 11,
        "axes.labelsize": 12,
        "legend.fontsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "axes.linewidth": 0.8,
        "lines.linewidth": 2.0,
        "legend.frameon": True,
        "legend.framealpha": 0.9,
        "legend.fancybox": False,
        "legend.edgecolor": "black",
        "figure.dpi": 300,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
        "grid.color": "gray",
        "grid.alpha": 0.3,
        "grid.linewidth": 0.5,
        "grid.linestyle": "--",
    })

# -------------------------------------------------
# Helpers
# -------------------------------------------------

def extract_time(filename: str) -> float:
    """Extract time from avgs_<time>.tsv"""
    m = re.match(r"avgs_(.+)\.tsv", filename)
    if not m:
        raise ValueError(f"Cannot extract time from {filename}")
    return float(m.group(1))

def detect_variables(df: pd.DataFrame):
    """Detect variables from columns avg_<var> / std_<var>"""
    variables = []
    for col in df.columns:
        if col.startswith("avg_"):
            var = col.replace("avg_", "")
            if f"std_{var}" in df.columns:
                variables.append(var)
    return sorted(variables)

def format_axis_label(variable: str) -> str:
    """Format variable name for axis label with LaTeX formatting"""
    var_mapping = {
        "Ux": r"$U_x$ (m/s)",
        "Uy": r"$U_y$ (m/s)",
        "Uz": r"$U_z$ (m/s)",
        "p": r"$p$ (Pa)",
        "k": r"$k$ (m$^2$/s$^2$)",
        "epsilon": r"$\varepsilon$ (m$^2$/s$^3$)",
        "omega": r"$\omega$ (1/s)",
        "nut": r"$\nu_t$ (m$^2$/s)",
        "T": r"$T$ (K)",
        "alpha": r"$\alpha$",
        "porosity": r"$\varepsilon$",
        "pressure": r"$p$ (Pa)",
        "velocity": r"$U$ (m/s)",
        "temperature": r"$T$ (K)",
        "C": r"$C$",
        "Cdeposited": r"$C_{\mathrm{deposited}}$",
        "Cmobile": r"$C_{\mathrm{mobile}}$",
        "permeability": r"$K$ (m$^2$)",
    }
    
    if variable in var_mapping:
        return var_mapping[variable]
    
    if len(variable) <= 3 and variable[0].isalpha():
        return rf"${variable}$"
    else:
        return variable

def format_time_label(t: float) -> str:
    """Format time with appropriate precision"""
    if t == 0:
        return r"$t = 0$ s"
    elif abs(t) >= 1000:
        return rf"$t = {t:.0f}$ s"
    elif abs(t) >= 100:
        return rf"$t = {t:.1f}$ s"
    elif abs(t) >= 10:
        return rf"$t = {t:.2f}$ s"
    elif abs(t) >= 1:
        return rf"$t = {t:.3f}$ s"
    else:
        if abs(t) < 0.0001:
            return rf"$t = {t:.2e}$ s"
        else:
            return rf"$t = {t:.4f}$ s"

# -------------------------------------------------
# Main
# -------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Plot x-profiles with publication-quality styling"
    )
    parser.add_argument("--xmin", type=float, default=None, help="Minimum x")
    parser.add_argument("--xmax", type=float, default=None, help="Maximum x")
    parser.add_argument("--width", type=float, default=5.2, help="Figure width in inches")
    parser.add_argument("--height", type=float, default=3.6, help="Figure height in inches")
    parser.add_argument("--cmap", type=str, default="viridis", 
                       choices=["viridis", "plasma", "inferno", "magma", "cividis", 
                                "tab10", "tab20", "Set2", "Dark2", "rainbow"],
                       help="Colormap to use")
    parser.add_argument("--equal-colors", action="store_true",
                       help="Force equal color spacing (for distinct colors when times are close)")
    args = parser.parse_args()

    print("📂 Script directory:", SCRIPT_DIR)
    print("📂 Profiles directory:", PROFILES_DIR)

    if not PROFILES_DIR.exists():
        sys.exit("❌ profiles/ directory does not exist")

    FIGURES_DIR.mkdir(exist_ok=True)

    files = sorted(PROFILES_DIR.glob("avgs_*.tsv"))
    print(f"📄 Found {len(files)} profile files")

    if not files:
        sys.exit("❌ No avgs_*.tsv files found")

    # Read all files
    profiles = []
    for f in files:
        t = extract_time(f.name)
        df = pd.read_csv(f, sep="\t")

        if "x" not in df.columns:
            sys.exit(f"❌ Column 'x' missing in {f.name}")

        if args.xmin is not None:
            df = df[df["x"] >= args.xmin]
        if args.xmax is not None:
            df = df[df["x"] <= args.xmax]

        if df.empty:
            sys.exit(f"❌ No data left after x filtering in {f.name}")

        profiles.append((t, df))

    profiles.sort(key=lambda x: x[0])
    times = [t for t, _ in profiles]
    
    print(f"⏱️  Time steps: {times}")
    print(f"📊 Time range: {min(times):.6f} to {max(times):.6f}")
    print(f"📐 Time spread: {max(times)-min(times):.6f}")

    # Detect variables
    variables = detect_variables(profiles[0][1])
    print("✅ Detected variables:", variables)

    if not variables:
        sys.exit("❌ No variables detected (avg_*/std_* pairs missing)")

    # Get colormap
    cmap = plt.get_cmap(args.cmap)

    # Plot one figure per variable
    for var in variables:
        print(f"🖊️  Plotting variable: {var}")

        fig, ax = plt.subplots(figsize=(args.width, args.height))
        
        # Choose normalization based on user preference
        if args.equal_colors:
            # Equal spacing: each time gets equally spaced colors
            print("🎨 Using EQUAL color spacing (distinct colors for each time)")
            color_positions = np.linspace(0, 1, len(profiles))
            time_to_color = {times[i]: color_positions[i] for i in range(len(times))}
        else:
            # Continuous mapping based on actual time values
            print("🎨 Using CONTINUOUS color mapping (similar times get similar colors)")
            if len(times) > 1 and (max(times) - min(times)) > 1e-10:
                norm = mpl.colors.Normalize(vmin=min(times), vmax=max(times))
            else:
                norm = mpl.colors.Normalize(vmin=0, vmax=1)

        for i, (t, df) in enumerate(profiles):
            # Get color
            if args.equal_colors:
                color = cmap(time_to_color[t])
            else:
                if len(times) > 1 and (max(times) - min(times)) > 1e-10:
                    color = cmap(norm(t))
                else:
                    color = cmap(i / max(1, len(profiles)-1))
            
            # Check if std column exists
            std_col = f"std_{var}"
            avg_col = f"avg_{var}"
            
            if std_col in df.columns:
                # Plot the average line
                ax.plot(
                    df["x"],
                    df[avg_col],
                    lw=2.0,
                    color=color,
                    solid_capstyle='round',
                    label=format_time_label(t),
                )
                
                # Add shading for standard deviation
                ax.fill_between(
                    df["x"],
                    df[avg_col] - df[std_col],
                    df[avg_col] + df[std_col],
                    color=color,
                    alpha=0.2,
                    linewidth=0,
                )
            else:
                ax.plot(
                    df["x"],
                    df[avg_col],
                    lw=2.0,
                    color=color,
                    solid_capstyle='round',
                    label=format_time_label(t),
                )

        # Format axes
        ax.set_xlabel(r"$x$ (m)", fontsize=12)
        ax.set_ylabel(format_axis_label(var), fontsize=12)
        
        # Set scientific notation for axes
        ax.ticklabel_format(axis='both', style='sci', scilimits=(-3, 3))
        ax.xaxis.get_offset_text().set_fontsize(9)
        ax.yaxis.get_offset_text().set_fontsize(9)
        
        # Grid in gray
        ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
        
        # Legend
        if len(profiles) <= 8:
            legend = ax.legend(
                frameon=True,
                framealpha=0.9,
                edgecolor='black',
                fancybox=False,
                loc='best',
                ncol=1 if len(profiles) <= 4 else 2,
                fontsize=9,
                handlelength=1.5,
                columnspacing=0.8,
                handletextpad=0.5,
            )
        else:
            sm = plt.cm.ScalarMappable(cmap=cmap, 
                                     norm=norm if (not args.equal_colors and len(times) > 1 and (max(times) - min(times)) > 1e-10) 
                                     else mpl.colors.Normalize(vmin=0, vmax=1))
            sm.set_array([])
            cbar = fig.colorbar(sm, ax=ax, pad=0.02)
            cbar.set_label(r'Time $t$ (s)', fontsize=10)
            cbar.ax.tick_params(labelsize=9)

        # Adjust layout
        fig.tight_layout(pad=0.3)

        # Save only PDF
        outfile_pdf = FIGURES_DIR / f"{var}_x_profiles.pdf"
        fig.savefig(outfile_pdf, dpi=600, bbox_inches='tight')
        plt.close(fig)

        print(f"✅ Saved {outfile_pdf}")

    print("\n🎉 All figures generated successfully!")
    print(f"📁 Figures saved in: {FIGURES_DIR}")
    print(f"🎨 Colormap used: {args.cmap}")
    if args.equal_colors:
        print("🔢 Color mode: EQUAL spacing (distinct colors for each time)")
    else:
        print("🔢 Color mode: CONTINUOUS mapping (similar times = similar colors)")
        if len(times) > 1:
            print(f"   Time range: {min(times):.6f} to {max(times):.6f}")
            print(f"   Time spread: {max(times)-min(times):.6f}")


if __name__ == "__main__":
    main()

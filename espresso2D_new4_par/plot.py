#!/usr/bin/env python3
"""
Plot espresso extraction time-series data.
Publication-ready PDFs with consistent styling.
"""

import pandas as pd
import numpy as np
import matplotlib
# Use non-interactive backend
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from pathlib import Path

# Create figures directory
FIGURES_DIR = Path("figures")
FIGURES_DIR.mkdir(exist_ok=True)

# ======================
# PUBLICATION-QUALITY STYLING (consistent with profile plots)
# ======================

try:
    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "font.size": 11,
        "axes.labelsize": 12,
        "axes.titlesize": 13,
        "legend.fontsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "axes.linewidth": 0.8,
        "lines.linewidth": 2.0,
        "lines.markersize": 6,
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
    # Fallback if LaTeX is not available
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 11,
        "axes.labelsize": 12,
        "axes.titlesize": 13,
        "legend.fontsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "axes.linewidth": 0.8,
        "lines.linewidth": 2.0,
        "lines.markersize": 6,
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

# Discrete color palette (tab10 colormap)
COLORS = plt.cm.tab10(np.linspace(0, 1, 10))

# ======================
# DATA LOADING
# ======================

def load_data(filepath='coffeeExtractionData.tsv'):
    """Load TSV data with proper parsing"""
    try:
        df = pd.read_csv(filepath, sep='\t')
        print(f"📊 Data loaded: {len(df)} rows, {len(df.columns)} columns")
        print(f"   Time range: {df['Time[s]'].min():.2f} to {df['Time[s]'].max():.2f} s")
        return df
    except FileNotFoundError:
        print(f"❌ Error: File '{filepath}' not found")
        return None
    except Exception as e:
        print(f"❌ Error loading data: {e}")
        return None

# ======================
# INDIVIDUAL PLOT FUNCTIONS
# ======================

def plot_flow_rate(df):
    """Plot flow rate vs time"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    flow_rate = df['FlowRate[m3/s]'] * 1e6  # Convert to mL/s

    ax.plot(time, flow_rate, color=COLORS[0], linewidth=2.0)

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Flow Rate (mL/s)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Set scientific notation if needed
    if flow_rate.max() < 0.1 or flow_rate.max() > 1000:
        ax.ticklabel_format(axis='y', style='sci', scilimits=(-3, 3))
        ax.yaxis.get_offset_text().set_fontsize(9)
    
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'flow_rate_evolution.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_mass_fractions(df):
    """Plot normalized mass fractions"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    initial_mass = df['InitialMass[kg]'].iloc[0]

    in_system = df['FinesInSystem[kg]'] / initial_mass * 100
    exited = df['FinesExited[kg]'] / initial_mass * 100
    total = in_system + exited

    ax.plot(time, in_system, color=COLORS[0], linewidth=2.0, label=r'In System')
    ax.plot(time, exited, color=COLORS[1], linewidth=2.0, label=r'Exited')
    ax.plot(time, total, color=COLORS[2], linewidth=2.0, linestyle='--', label=r'Total')

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Mass Fraction (\%)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Add horizontal line at 100%
    ax.axhline(y=100, color='gray', linestyle=':', linewidth=1, alpha=0.7)
    
    # Legend
    legend = ax.legend(
        frameon=True,
        framealpha=0.9,
        edgecolor='black',
        fancybox=False,
        loc='best',
        fontsize=9,
        handlelength=1.5,
        columnspacing=0.8,
        handletextpad=0.5,
    )
    
    ax.set_ylim([0, 110])
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'mass_fractions.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_porosity(df):
    """Plot average porosity evolution"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    porosity = df['AvgPorosity']

    ax.plot(time, porosity, color=COLORS[3], linewidth=2.0)

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Porosity $\varepsilon$ (-)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Set appropriate y-limits
    y_min = max(0, porosity.min() * 0.98)
    y_max = min(1, porosity.max() * 1.02)
    ax.set_ylim([y_min, y_max])
    
    # Add horizontal line at initial porosity
    if len(porosity) > 0:
        ax.axhline(y=porosity.iloc[0], color='gray', linestyle=':', linewidth=1, alpha=0.7)
    
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'porosity_evolution.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_permeability(df):
    """Plot average permeability evolution"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    permeability = df['AvgPermeability[m2]']

    ax.semilogy(time, permeability, color=COLORS[4], linewidth=2.0)

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Permeability $K$ (m$^2$)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Format y-axis
    ax.yaxis.set_major_formatter(ScalarFormatter())
    ax.ticklabel_format(axis='y', style='sci', scilimits=(-3, 3))
    ax.yaxis.get_offset_text().set_fontsize(9)
    
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'permeability_evolution.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_mass_balance_error(df):
    """Plot mass balance error"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    error = df['MassBalanceError[%]']

    ax.plot(time, error, color=COLORS[5], linewidth=2.0)

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Mass Balance Error (\%)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Add zero line
    ax.axhline(y=0, color='gray', linestyle='-', linewidth=1, alpha=0.5)
    
    # Set symmetric y-limits
    max_abs_error = max(abs(error.min()), abs(error.max()))
    if max_abs_error > 0:
        ax.set_ylim([-max_abs_error*1.1, max_abs_error*1.1])
    
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'mass_balance_error.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_deposition_rate(df):
    """Plot deposition rate over time"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    dep_rate = df['TotalDepositionRate[kg/s]']

    ax.plot(time, dep_rate, color=COLORS[6], linewidth=2.0)

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Deposition Rate $\dot{D}$ (kg/s)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Format axes
    ax.ticklabel_format(axis='both', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)
    ax.yaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'deposition_rate.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_erosion_rate(df):
    """Plot erosion rate over time"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    ero_rate = df['TotalErosionRate[kg/s]']

    ax.plot(time, ero_rate, color=COLORS[7], linewidth=2.0)

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Erosion Rate $\dot{E}$ (kg/s)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Format axes
    ax.ticklabel_format(axis='both', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)
    ax.yaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'erosion_rate.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_deposition_erosion_comparison(df):
    """Plot both deposition and erosion rates on the same plot for comparison"""
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df['Time[s]']
    dep_rate = df['TotalDepositionRate[kg/s]']
    ero_rate = df['TotalErosionRate[kg/s]']

    ax.plot(time, dep_rate, color=COLORS[6], linewidth=2.0, label=r'Deposition $\dot{D}$')
    ax.plot(time, ero_rate, color=COLORS[7], linewidth=2.0, label=r'Erosion $\dot{E}$')

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Rate (kg/s)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Legend
    legend = ax.legend(
        frameon=True,
        framealpha=0.9,
        edgecolor='black',
        fancybox=False,
        loc='best',
        fontsize=9,
        handlelength=1.5,
        columnspacing=0.8,
        handletextpad=0.5,
    )
    
    # Format axes
    ax.ticklabel_format(axis='both', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)
    ax.yaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'deposition_erosion_comparison.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

def plot_deposition_erosion_ratio(df):
    """Plot deposition/erosion ratio (optional - for backward compatibility)"""
    # Calculate ratio from individual rates
    df_ratio = df.copy()
    df_ratio['D_E_Ratio'] = df['TotalDepositionRate[kg/s]'] / df['TotalErosionRate[kg/s]'].replace(0, np.nan)
    
    fig, ax = plt.subplots(figsize=(5.2, 3.6))

    time = df_ratio['Time[s]']
    ratio = df_ratio['D_E_Ratio']

    ax.semilogy(time, ratio, color=COLORS[8], linewidth=2.0)

    ax.set_xlabel(r'Time $t$ (s)', fontsize=12)
    ax.set_ylabel(r'Deposition/Erosion Ratio $D/E$ (-)', fontsize=12)
    ax.grid(True, which='both', color='gray', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # Add line at D/E = 1
    ax.axhline(y=1.0, color='gray', linestyle='--', linewidth=1.5, alpha=0.7)
    
    # Format axes
    ax.yaxis.set_major_formatter(ScalarFormatter())
    ax.ticklabel_format(axis='y', style='sci', scilimits=(-3, 3))
    ax.yaxis.get_offset_text().set_fontsize(9)
    
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3))
    ax.xaxis.get_offset_text().set_fontsize(9)

    fig.tight_layout(pad=0.3)
    outfile = FIGURES_DIR / 'deposition_erosion_ratio.pdf'
    fig.savefig(outfile, dpi=600, bbox_inches='tight')
    plt.close(fig)
    return True

# ======================
# MAIN FUNCTION
# ======================

def main():
    print("="*60)
    print("ESPRESSO EXTRACTION DATA VISUALIZATION")
    print("="*60)
    print("📈 Generating publication-ready PDF plots")
    print(f"📁 Output directory: {FIGURES_DIR}")
    print("-"*60)

    # Load data
    df = load_data()
    if df is None:
        return

    # Create individual plots
    print("\n🖊️  Generating individual plots...")
    results = []
    results.append(("Flow Rate", plot_flow_rate(df)))
    results.append(("Mass Fractions", plot_mass_fractions(df)))
    results.append(("Porosity", plot_porosity(df)))
    results.append(("Permeability", plot_permeability(df)))
    results.append(("Mass Balance Error", plot_mass_balance_error(df)))
    results.append(("Deposition Rate", plot_deposition_rate(df)))
    results.append(("Erosion Rate", plot_erosion_rate(df)))
    results.append(("Deposition/Erosion Comparison", plot_deposition_erosion_comparison(df)))
    
    # Optional: Still create ratio plot if desired
    # results.append(("Deposition/Erosion Ratio", plot_deposition_erosion_ratio(df)))

    # Check results
    for name, success in results:
        if success:
            print(f"  ✅ {name} plot saved")
        else:
            print(f"  ❌ Failed to create {name} plot")

    # Print summary statistics
    print("\n" + "="*50)
    print("SUMMARY STATISTICS:")
    print("="*50)

    if len(df) > 0:
        print(f"Simulation Duration: {df['Time[s]'].max():.2f} s")
        print(f"Final Flow Rate: {df['FlowRate[m3/s]'].iloc[-1]*1e6:.3f} mL/s")
        print(f"Final Extraction Yield: {(df['FinesExited[kg]'].iloc[-1]/df['InitialMass[kg]'].iloc[0]*100):.2f}%")
        print(f"Final Porosity: {df['AvgPorosity'].iloc[-1]:.4f}")
        print(f"Final Permeability: {df['AvgPermeability[m2]'].iloc[-1]:.2e} m²")
        print(f"Max Mass Balance Error: {df['MassBalanceError[%]'].abs().max():.2e} %")
        
        # Deposition/Erosion statistics
        final_dep = df['TotalDepositionRate[kg/s]'].iloc[-1]
        final_ero = df['TotalErosionRate[kg/s]'].iloc[-1]
        print(f"Final Deposition Rate: {final_dep:.2e} kg/s")
        print(f"Final Erosion Rate: {final_ero:.2e} kg/s")
        
        if final_ero > 1e-15:  # Avoid division by zero
            final_ratio = final_dep / final_ero
            if final_ratio > 2.0:
                regime = "DEPOSITION DOMINANT"
            elif final_ratio > 0.5:
                regime = "Mostly Deposition"
            elif final_ratio > 0.2:
                regime = "Balanced"
            elif final_ratio > 0.0:
                regime = "Mostly Erosion"
            else:
                regime = "EROSION DOMINANT"
            print(f"Final D/E Ratio: {final_ratio:.2f} ({regime})")
        else:
            print(f"Final D/E Ratio: ∞ (Pure deposition)")
        
    print("\n" + "="*60)
    print("🎉 All plots generated successfully as PDF files!")
    print(f"📁 Files saved in: {FIGURES_DIR}")
    print("  - flow_rate_evolution.pdf")
    print("  - mass_fractions.pdf")
    print("  - porosity_evolution.pdf")
    print("  - permeability_evolution.pdf")
    print("  - mass_balance_error.pdf")
    print("  - deposition_rate.pdf")
    print("  - erosion_rate.pdf")
    print("  - deposition_erosion_comparison.pdf")
    print("="*60)

# ======================
# EXECUTION
# ======================
if __name__ == "__main__":
    main()

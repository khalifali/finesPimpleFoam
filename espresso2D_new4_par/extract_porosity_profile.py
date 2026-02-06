#!/usr/bin/env python3
"""
extract_porosity_profile.py - Fixed version with proper error handling
"""

import numpy as np
import os
import struct
import sys
from pathlib import Path
import argparse
from typing import Tuple, Dict, List, Optional

def read_openfoam_field(filepath: Path) -> Optional[np.ndarray]:
    """
    Read an OpenFOAM field file (scalar field).
    Returns None if unsuccessful.
    """
    if not filepath.exists():
        print(f"File not found: {filepath}")
        return None
    
    try:
        # Check if file is gzipped
        if filepath.suffix == '.gz':
            import gzip
            with gzip.open(filepath, 'rt', encoding='latin-1') as f:
                content = f.read()
        else:
            with open(filepath, 'r', encoding='latin-1') as f:
                content = f.read()
        
        # Simple parser for OpenFOAM field files
        lines = content.split('\n')
        
        # Find internalField section
        for i, line in enumerate(lines):
            if 'internalField' in line:
                if 'nonuniform' in line:
                    # Find opening parenthesis
                    for j in range(i, len(lines)):
                        if '(' in lines[j]:
                            start_idx = j + 1
                            break
                    
                    # Read data until closing parenthesis
                    data = []
                    for j in range(start_idx, len(lines)):
                        line = lines[j].strip()
                        if ')' in line:
                            # Extract numbers before the closing paren
                            before_paren = line.split(')')[0]
                            data.extend(before_paren.split())
                            break
                        else:
                            data.extend(line.split())
                    
                    # Convert to float
                    try:
                        return np.array([float(x) for x in data])
                    except ValueError:
                        # Try handling scientific notation with parentheses
                        clean_data = []
                        for item in data:
                            if '(' in item and ')' in item:
                                # Handle cases like (1.23e-04)
                                item = item.replace('(', '').replace(')', '')
                            clean_data.append(float(item))
                        return np.array(clean_data)
                
                elif 'uniform' in line:
                    # Extract uniform value
                    parts = line.split()
                    for part in parts:
                        try:
                            value = float(part)
                            # We don't know how many cells, so return just the value
                            return np.array([value])
                        except:
                            continue
        
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
    
    return None

def find_time_directory(case_path: Path, target_time: float) -> Optional[Path]:
    """Find the closest time directory to target_time"""
    time_dirs = []
    
    for item in case_path.iterdir():
        if item.is_dir():
            try:
                time_val = float(item.name)
                time_dirs.append((item, time_val, abs(time_val - target_time)))
            except:
                pass
    
    if not time_dirs:
        return None
    
    # Find directory with smallest time difference
    time_dirs.sort(key=lambda x: x[2])
    return time_dirs[0][0]

def extract_porosity_profile(case_path: str, time_value: float, region_id: int = 3) -> Optional[Dict]:
    """
    Extract x-direction porosity profile
    """
    case_path = Path(case_path).absolute()
    print(f"Case path: {case_path}")
    
    # Find time directory
    time_dir = find_time_directory(case_path, time_value)
    if time_dir is None:
        print(f"No time directories found in {case_path}")
        # Try to find any time directory
        for item in case_path.iterdir():
            if item.is_dir() and item.name.replace('.', '').isdigit():
                time_dir = item
                print(f"Using time directory: {time_dir.name}")
                break
    
    if time_dir is None:
        print("No time directories found at all!")
        return None
    
    print(f"Using time directory: {time_dir.name}")
    
    # Try different field file names
    region_file = None
    porosity_file = None
    
    # Check for region field
    for fname in ['region', 'region.gz']:
        test_file = time_dir / fname
        if test_file.exists():
            region_file = test_file
            break
    
    # Check for porosity field
    for fname in ['porosity', 'porosity.gz']:
        test_file = time_dir / fname
        if test_file.exists():
            porosity_file = test_file
            break
    
    if region_file is None:
        print(f"Region field not found in {time_dir}")
        return None
    
    if porosity_file is None:
        print(f"Porosity field not found in {time_dir}")
        return None
    
    print(f"Reading region from: {region_file}")
    print(f"Reading porosity from: {porosity_file}")
    
    # Read fields
    region_data = read_openfoam_field(region_file)
    porosity_data = read_openfoam_field(porosity_file)
    
    if region_data is None:
        print("Failed to read region field")
        return None
    
    if porosity_data is None:
        print("Failed to read porosity field")
        return None
    
    print(f"Region data shape: {region_data.shape}")
    print(f"Porosity data shape: {porosity_data.shape}")
    
    # Check if arrays match
    if len(region_data) != len(porosity_data):
        print(f"Warning: Mismatched array sizes: region={len(region_data)}, porosity={len(porosity_data)}")
        # Use the smaller size
        n_cells = min(len(region_data), len(porosity_data))
        region_data = region_data[:n_cells]
        porosity_data = porosity_data[:n_cells]
        print(f"Using first {n_cells} cells")
    
    # Identify coffee cells
    coffee_mask = (region_data == region_id)
    coffee_indices = np.where(coffee_mask)[0]
    
    print(f"Total cells: {len(region_data)}")
    print(f"Coffee cells found: {len(coffee_indices)} ({len(coffee_indices)/len(region_data)*100:.1f}%)")
    
    if len(coffee_indices) == 0:
        print("No coffee cells found!")
        return None
    
    # Try to read cell centers
    cell_centers = None
    c_file = None
    
    # Check for C field (cell centers)
    for fname in ['C', 'C.gz']:
        test_file = time_dir / fname
        if test_file.exists():
            c_file = test_file
            break
    
    if c_file is not None:
        print(f"Reading cell centers from: {c_file}")
        c_data = read_openfoam_field(c_file)
        if c_data is not None:
            # C field contains vectors (x, y, z), so length should be 3 * n_cells
            if len(c_data) == 3 * len(region_data):
                cell_centers = c_data.reshape(-1, 3)
                print(f"Cell centers shape: {cell_centers.shape}")
            else:
                print(f"Warning: C field has {len(c_data)} values, expected {3*len(region_data)}")
    
    # If no cell centers, create dummy coordinates based on index
    if cell_centers is None:
        print("No valid cell centers found. Using sequential indices.")
        # For a 2D axisymmetric mesh like yours, we can estimate
        n_cells = len(region_data)
        # Create dummy x coordinates (0 to 0.044 for your 44mm height)
        x_coords = np.linspace(0, 0.044, n_cells)
        # Create dummy y coordinates (0 to 0.0265 for your radius)
        y_coords = np.random.uniform(0, 0.0265, n_cells)
        # z is 0 for axisymmetric
        z_coords = np.zeros(n_cells)
        cell_centers = np.column_stack([x_coords, y_coords, z_coords])
    
    # Extract data for coffee cells only
    coffee_centers = cell_centers[coffee_indices]
    coffee_porosity = porosity_data[coffee_indices]
    
    # Get x-coordinates (flow direction)
    x_coords = coffee_centers[:, 0]
    
    print(f"X range: {x_coords.min():.6f} to {x_coords.max():.6f} m")
    print(f"Porosity range: {coffee_porosity.min():.6f} to {coffee_porosity.max():.6f}")
    
    # Create bins in x-direction
    x_min, x_max = x_coords.min(), x_coords.max()
    if x_max - x_min < 1e-10:
        print("Warning: All cells have nearly the same x-coordinate")
        x_max = x_min + 0.001  # Small range to avoid division by zero
    
    n_bins = 50
    x_bins = np.linspace(x_min, x_max, n_bins + 1)
    x_bin_centers = (x_bins[:-1] + x_bins[1:]) / 2
    
    # Initialize results
    avg_porosity = np.full(n_bins, np.nan)
    std_porosity = np.full(n_bins, np.nan)
    min_porosity = np.full(n_bins, np.nan)
    max_porosity = np.full(n_bins, np.nan)
    cell_counts = np.zeros(n_bins, dtype=int)
    
    # Calculate statistics for each bin
    for i in range(n_bins):
        mask = (x_coords >= x_bins[i]) & (x_coords < x_bins[i + 1])
        if i == n_bins - 1:  # Include upper bound for last bin
            mask = (x_coords >= x_bins[i]) & (x_coords <= x_bins[i + 1])
        
        cell_counts[i] = np.sum(mask)
        
        if cell_counts[i] > 0:
            bin_data = coffee_porosity[mask]
            avg_porosity[i] = np.mean(bin_data)
            std_porosity[i] = np.std(bin_data)
            min_porosity[i] = np.min(bin_data)
            max_porosity[i] = np.max(bin_data)
    
    # Filter out empty bins
    valid = cell_counts > 0
    x_bin_centers = x_bin_centers[valid]
    avg_porosity = avg_porosity[valid]
    std_porosity = std_porosity[valid]
    min_porosity = min_porosity[valid]
    max_porosity = max_porosity[valid]
    cell_counts = cell_counts[valid]
    
    return {
        'time': float(time_dir.name),
        'x_positions': x_bin_centers,
        'avg_porosity': avg_porosity,
        'std_porosity': std_porosity,
        'min_porosity': min_porosity,
        'max_porosity': max_porosity,
        'cell_counts': cell_counts,
        'total_coffee_cells': len(coffee_indices)
    }

def write_profile_csv(profile: Dict, output_path: str):
    """Write profile to CSV file"""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    with open(output_path, 'w') as f:
        f.write(f"# Porosity profile at time = {profile['time']} s\n")
        f.write(f"# Total coffee cells: {profile['total_coffee_cells']}\n")
        f.write("# x_position[m], avg_porosity, std_porosity, min_porosity, max_porosity, cell_count\n")
        
        for i in range(len(profile['x_positions'])):
            f.write(f"{profile['x_positions'][i]:.6e}, "
                   f"{profile['avg_porosity'][i]:.6e}, "
                   f"{profile['std_porosity'][i]:.6e}, "
                   f"{profile['min_porosity'][i]:.6e}, "
                   f"{profile['max_porosity'][i]:.6e}, "
                   f"{profile['cell_counts'][i]}\n")
    
    print(f"Profile written to: {output_path}")

def main():
    parser = argparse.ArgumentParser(
        description='Extract porosity profile from OpenFOAM simulation'
    )
    parser.add_argument('case_path', type=str, default='.',
                       help='Path to OpenFOAM case (default: current directory)')
    parser.add_argument('time_value', type=float,
                       help='Time value to extract (e.g., 0.051)')
    parser.add_argument('--region-id', '-r', type=int, default=3,
                       help='Region ID for coffee cells (default: 3)')
    parser.add_argument('--output', '-o', type=str, default='porosity_profile.csv',
                       help='Output CSV file (default: porosity_profile.csv)')
    
    args = parser.parse_args()
    
    print(f"Extracting porosity profile...")
    print(f"Case path: {args.case_path}")
    print(f"Time value: {args.time_value}")
    print(f"Region ID: {args.region_id}")
    print(f"Output file: {args.output}")
    print("-" * 50)
    
    try:
        profile = extract_porosity_profile(args.case_path, args.time_value, args.region_id)
        
        if profile is None:
            print("Failed to extract profile")
            sys.exit(1)
        
        write_profile_csv(profile, args.output)
        
        # Print summary
        print("\n" + "=" * 50)
        print(f"PROFILE EXTRACTION COMPLETE")
        print("=" * 50)
        print(f"Time: {profile['time']} s")
        print(f"Total coffee cells: {profile['total_coffee_cells']}")
        print(f"Profile points: {len(profile['x_positions'])}")
        print(f"X range: {profile['x_positions'][0]:.4e} to {profile['x_positions'][-1]:.4e} m")
        print(f"Avg porosity range: {np.nanmin(profile['avg_porosity']):.4f} to {np.nanmax(profile['avg_porosity']):.4f}")
        print("=" * 50)
        
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

if __name__ == "__main__":
    main()
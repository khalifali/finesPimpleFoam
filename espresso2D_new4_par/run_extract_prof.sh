#!/bin/bash

conda init 
conda activate demkha

TIMES=(
  2.3181
)

for t in "${TIMES[@]}"; do
    echo "Processing time $t"
    python extract_profiles_avg.py "$t"
done


python plot_x_profile.py --xmin 0.002 --xmax 0.02



# # 1. BASIC: Default settings (continuous colors, viridis colormap, full x-range)
# python plot_x_profiles.py

# # 2. CUSTOM X-RANGE: Plot only between specific x values
# python plot_x_profiles.py --xmin 0.001 --xmax 0.1

# # 3. DISTINCT COLORS: Force different colors for each time (even if times are close)
# python plot_x_profiles.py --equal-colors

# # 4. DIFFERENT COLORMAP: Use tab10 for distinct categorical colors
# python plot_x_profiles.py --cmap tab10 --equal-colors

# # 5. LARGER FIGURE: Increase figure size for better visibility
# python plot_x_profiles.py --width 7 --height 5

# # 6. COMPREHENSIVE: All options together
# python plot_x_profiles.py --xmin 0.0 --xmax 0.05 --width 6 --height 4 --cmap plasma --equal-colors

# # 7. SCIENTIFIC DATA: Small x-range with scientific notation
# python plot_x_profiles.py --xmin 1e-5 --xmax 1e-3 --equal-colors

# # 8. PUBLICATION READY: Optimized for paper figures
# python plot_x_profiles.py --width 5.2 --height 3.6 --cmap viridis --equal-colors

# # 9. VISUAL DISTINCTION: Best for many similar time values
# python plot_x_profiles.py --cmap tab20 --equal-colors

# # 10. BLACK & WHITE FRIENDLY: Cividis colormap
# python plot_x_profiles.py --cmap cividis --equal-colors

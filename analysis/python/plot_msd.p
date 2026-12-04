# --- Plot Settings ---
set title "Mean-Squared Displacement (MSD) vs. Time"
set xlabel "Time (t)"
set ylabel "<r^2(t)>"
set grid
# Set both axes to a logarithmic scale, which is standard for MSD plots
set logscale xy

# --- Define Theoretical Scaling Laws ---
# Define a function for Rouse-like sub-diffusion (MSD ~ t^0.5)
# The constant 'A' is an arbitrary scaling factor to position the line
A = 1.0
sub_diffusion(x) = A * (x**0.5)

# Define a function for Fickian (free) diffusion (MSD ~ t^1.0)
# The constant 'B' is an arbitrary scaling factor
B = 1.0
free_diffusion(x) = B * (x**1.0)

# --- Plotting Commands ---
# Plot the simulation data from msd.txt, and overlay the theoretical lines
# for visual comparison. You may need to adjust the scaling factors A and B
# to move the reference lines up or down to match your data's magnitude.
plot 'msd.txt' using 1:2 with linespoints title "Simulation Data", \
     sub_diffusion(x) with lines dashtype 2 title "Sub-diffusion (slope=0.5)", \
     free_diffusion(x) with lines dashtype 3 title "Free Diffusion (slope=1.0)"



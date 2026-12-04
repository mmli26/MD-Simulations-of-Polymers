# --- Plot Settings ---
set title "Bond-Bond Correlation Function"
set xlabel "Bond Separation (l)"
set ylabel "<n_i * n_{i+l}>"
set grid

# To see an exponential decay as a straight line, uncomment the following line:
# set logscale y

# --- Plotting Commands ---
# This plots your BIBK data from the file 'bibk.txt'.
plot 'bibk.txt' using 1:2 with linespoints title "Simulation Data (NN=8)"

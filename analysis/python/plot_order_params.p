# Gnuplot: nematic order S and biaxiality B versus timestep.
# Input: order_params.txt written by order_params.py
#   columns: 1 Timestep, 2 Biaxiality_B, 3 Nematic_S, 4 Smectic_Tau
# Usage: gnuplot -p plot_order_params.p

datafile = 'order_params.txt'
set datafile commentschars "#"
set xlabel "Timestep"
set key top left
set grid

set title "Nematic Order Parameter (S) vs. Timestep"
set ylabel "S"
set yrange [0:1]
plot datafile using 1:3 with linespoints pt 7 ps 0.5 lc "blue" title "S"

pause -1 "Press Enter for the B vs. Timestep plot"

set title "Biaxiality Parameter (B) vs. Timestep"
set ylabel "B"
set autoscale y
plot datafile using 1:2 with linespoints pt 5 ps 0.5 lc "red" title "B"

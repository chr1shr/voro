# Gnuplot script for the cell_statistics_2d example. It draws the cell with its
# vertices numbered counter-clockwise, and an arrow along the outward normal
# of each edge, labeled with the ID of the neighbor across that edge.
set term pngcairo size 700,700 font "sans,14"
set output 'cell_statistics_2d.png'
set size ratio -1
set xrange [-1.3:1.3]
set yrange [-1.3:1.3]
set key off
plot 'cell_statistics_2d.gnu' w filledcurves closed fc rgb '#ddffdd', \
     '' w l lc rgb '#00bb00' lw 2, \
     'cell_statistics_2d_e.gnu' u 4:5:($6*0.3):($7*0.3) w vectors head filled lc rgb '#990099' lw 2, \
     '' u ($4+$6*0.42):($5+$7*0.42):8 w labels tc rgb '#990099', \
     '' u 2:3 w p pt 7 ps 1.2 lc rgb '#0000cc', \
     '' u ($2*0.82):($3*0.82):1 w labels tc rgb '#0000cc', \
     '-' w p pt 7 ps 1.2 lc rgb 'black'
0 0
e

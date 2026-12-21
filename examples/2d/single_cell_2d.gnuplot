# Gnuplot script for the single_cell_2d example, which draws the Voronoi cell
# together with the circle of radius 0.5 that it approximates
set term pngcairo size 600,600 font "sans,13"
set output 'single_cell_2d.png'
set size ratio -1
set xrange [-0.6:0.6]
set yrange [-0.6:0.6]
set key off
set parametric
set trange [0:2*pi]
plot 'single_cell_2d.gnu' w filledcurves closed fc rgb '#ddddff', \
     '' w l lc rgb '#0000cc' lw 2, \
     0.5*cos(t),0.5*sin(t) w l lc rgb '#dd0000' lw 1.5 dt 2

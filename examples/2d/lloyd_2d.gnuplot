# Gnuplot script for the lloyd_2d example. It draws the initial and final
# Voronoi tessellations, coloring each cell by its number of sides, and plots
# the normalized energy at each iteration. Since the domain is periodic, each
# cell is also drawn shifted by one unit in each direction, so that the cells
# that cross the sides of the square fill in the opposite side.
set term pngcairo size 1200,620 font "sans,15"
set output 'lloyd_2d.png'
set multiplot layout 1,2
set size ratio -1
set xrange [0:1]
set yrange [0:1]
set key off
col(n)=n<=3?0xe0a3ff:n==4?0xaaaaff:n==5?0x99e699:n==6?0xeeee77:n==7?0xffcc88:0xffaaaa
set title 'Initial random points'
plot for [i=-1:1] for [j=-1:1] 'lloyd_2d_initial.gnu' u ($1+i):($2+j):(col($3)) \
         w filledcurves closed fc rgb variable, \
     for [i=-1:1] for [j=-1:1] '' u ($1+i):($2+j) w l lc rgb '#333333' lw 1.2
set title 'After 200 iterations'
plot for [i=-1:1] for [j=-1:1] 'lloyd_2d_final.gnu' u ($1+i):($2+j):(col($3)) \
         w filledcurves closed fc rgb variable, \
     for [i=-1:1] for [j=-1:1] '' u ($1+i):($2+j) w l lc rgb '#333333' lw 1.2
unset multiplot

set term pngcairo size 700,450 font "sans,13"
set output 'lloyd_2d_energy.png'
unset title
set size noratio
set autoscale
set yrange [0.079:0.09]
set xlabel 'Iteration'
set ylabel 'Normalized energy'
set key top right
plot 'lloyd_2d_energy.dat' w l lc rgb '#0000cc' lw 2 t 'Lloyd iterations', \
     5/(36*sqrt(3)) w l lc rgb '#dd0000' lw 2 dt 2 t 'Hexagonal arrangement'

# Gnuplot script for the periodic_2d example, which colors each Voronoi cell by
# its number of sides, and draws the periodic domain as a thick square
set term pngcairo size 700,700 font "sans,13"
set output 'periodic_2d.png'
set size ratio -1
set xrange [-0.1:1.1]
set yrange [-0.1:1.1]
set key off
col(n)=n<=3?0xe0a3ff:n==4?0xaaaaff:n==5?0x99e699:n==6?0xeeee77:n==7?0xffcc88:0xffaaaa
plot 'periodic_2d_v.gnu' u 1:2:(col($3)) w filledcurves closed fc rgb variable, \
     '' u 1:2 w l lc rgb '#333333' lw 1.5, \
     'periodic_2d_p.gnu' u 2:3 w p pt 7 ps 0.5 lc rgb 'black', \
     'periodic_2d_d.gnu' w l lc rgb 'black' lw 4

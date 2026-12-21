# Gnuplot script for the random_points_2d example, which draws the Voronoi cells
# and the particles. The cells are filled with six colors in turn.
set term pngcairo size 700,700 font "sans,13"
set output 'random_points_2d.png'
set size ratio -1
set xrange [0:1]
set yrange [0:1]
set key off
col(n)=n==0?0xffaaaa:n==1?0xffcc88:n==2?0xeeee77:n==3?0x99e699:n==4?0xaaaaff:0xe0a3ff
plot 'random_points_2d_v.gnu' u 1:2:(col(int(column(-1))%6)) w filledcurves closed fc rgb variable, \
     '' w l lc rgb '#333333' lw 1.5, \
     'random_points_2d_p.gnu' u 2:3 w p pt 7 ps 0.6 lc rgb 'black'

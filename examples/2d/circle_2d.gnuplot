# Gnuplot script for the circle_2d example, which draws the Voronoi cells inside
# the circular wall, together with the circle itself as a dashed line
set term pngcairo size 700,700 font "sans,13"
set output 'circle_2d.png'
set size ratio -1
set xrange [-1:1]
set yrange [-1:1]
set key off
set parametric
set trange [0:2*pi]
col(n)=n==0?0xffaaaa:n==1?0xffcc88:n==2?0xeeee77:n==3?0x99e699:n==4?0xaaaaff:0xe0a3ff
plot 'circle_2d_v.gnu' u 1:2:(col(int(column(-1))%6)) w filledcurves closed fc rgb variable, \
     '' w l lc rgb '#333333' lw 1.2, \
     'circle_2d_p.gnu' u 2:3 w p pt 7 ps 0.4 lc rgb 'black', \
     0.9*cos(t),0.9*sin(t) w l lc rgb '#dd0000' lw 2 dt 2

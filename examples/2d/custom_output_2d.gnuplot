# Gnuplot script for the custom_output_2d example, which draws the five cells
# and labels each particle with its ID
set term pngcairo size 600,600 font "sans,15"
set output 'custom_output_2d.png'
set size ratio -1
set xrange [0:1]
set yrange [0:1]
set key off
col(n)=n==0?0xffaaaa:n==1?0xffcc88:n==2?0xeeee77:n==3?0x99e699:n==4?0xaaaaff:0xe0a3ff
plot 'custom_output_2d_v.gnu' u 1:2:(col(int(column(-1))%6)) w filledcurves closed fc rgb variable, \
     '' w l lc rgb '#333333' lw 1.5, \
     'custom_output_2d_p.gnu' u 2:3 w p pt 7 ps 0.8 lc rgb 'black', \
     '' u ($2+0.035):($3+0.035):1 w labels

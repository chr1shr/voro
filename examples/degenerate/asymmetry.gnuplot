# Gnuplot script for the asymmetry example. The left panel shows how often a
# trial has a pair of particles where only one of them lists the other as a
# neighbor, and the right panel shows the percentage of trials where two
# opposite cells agree that they share a small face.
set term pngcairo size 1200,500 font "sans,14"
set output 'asymmetry.png'
set multiplot layout 1,2
set logscale x
set format x '10^{%L}'
set xrange [7e-16:1.4e-12]
set xlabel 'Standard deviation of the perturbation'
set grid lc rgb '#dddddd'
set logscale y
set yrange [0.005:100]
set format y '%g'
set ylabel 'Trials with one-sided neighbors (%)'
plot 'asymmetry.dat' u 1:($2>0?$2:NaN) w lp lc rgb '#cc0000' pt 7 lw 2 notitle
unset logscale y
set yrange [0:100]
set ylabel 'Trials where opposite cells share a face (%)'
plot 'asymmetry.dat' u 1:4 w lp lc rgb '#0000cc' pt 7 lw 2 notitle
unset multiplot

# Gnuplot script for the asymmetry_2d example. The left panel shows how often a
# trial has a pair of particles where only one of them lists the other as a
# neighbor, and the right panel shows the percentage of the lattice's
# vertices that split into two in a way that both cells agree on.
set term pngcairo size 1200,500 font "sans,14"
set output 'asymmetry_2d.png'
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
plot 'asymmetry_2d.dat' u 1:($2>0?$2:NaN) w lp lc rgb '#cc0000' pt 7 lw 2 notitle
unset logscale y
set yrange [0:100]
set ylabel 'Lattice vertices split consistently (%)'
plot 'asymmetry_2d.dat' u 1:4 w lp lc rgb '#0000cc' pt 7 lw 2 notitle
unset multiplot

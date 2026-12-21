# Gnuplot script for the parallel_2d example, which plots the fraction of cells
# with each number of sides
set term pngcairo size 700,450 font "sans,13"
set output 'parallel_2d.png'
set key off
set xlabel 'Number of sides'
set ylabel 'Fraction of cells'
set xrange [2.5:12.5]
set yrange [0:*]
set xtics 1
set boxwidth 0.8
set style fill solid 1 border lc rgb '#333333'
col(n)=n<=3?0xe0a3ff:n==4?0xaaaaff:n==5?0x99e699:n==6?0xeeee77:n==7?0xffcc88:0xffaaaa
plot 'parallel_2d.dat' u 1:2:(col($1)) w boxes fc rgb variable

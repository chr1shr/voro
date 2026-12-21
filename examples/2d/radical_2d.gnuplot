# Gnuplot script for the radical_2d example, which draws the disks with the
# standard Voronoi tessellation on the left, and the radical Voronoi
# tessellation on the right
set term pngcairo size 1200,620 font "sans,15"
set output 'radical_2d.png'
set multiplot layout 1,2
set size ratio -1
set xrange [0:1]
set yrange [0:1]
set key off
set style fill transparent solid 0.6 border lc rgb '#cc6600'
set title 'Voronoi tessellation'
plot 'radical_2d_p.gnu' u 2:3:4 w circles lc rgb '#ffcc88', \
     'radical_2d_v.gnu' w l lc rgb '#0000cc' lw 1.5
set title 'Radical Voronoi tessellation'
plot 'radical_2d_p.gnu' u 2:3:4 w circles lc rgb '#ffcc88', \
     'radical_2d_r.gnu' w l lc rgb '#990099' lw 1.5
unset multiplot

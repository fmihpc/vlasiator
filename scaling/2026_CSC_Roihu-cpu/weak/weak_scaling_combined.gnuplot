set log x
set xrange [1:145]
set xlabel "Nodes"
set ylabel "Total run time (s)"
set title "Weak scaling (Roihu)"
set key left top

set term png font "Corbel,14" size 2000,1500
set output "weak_scaling_combined.png"

plot t=0 "RIB/along_y.dat" u 1:2 w lp lw 2 t "Extended along y, RIB", \
         "RIB/along_z.dat" u 1:2 w lp lw 2 t "Extended along z, RIB", \
         "RIB/along_yz.dat" u 1:2 w lp lw 2 t "Extended along y, z, RIB", \
         "RCB/along_y.dat" u 1:2 w lp lw 2 t "Extended along y, RCB", \
         "RCB/along_z.dat" u 1:2 w lp lw 2 t "Extended along z, RCB", \
         "RCB/along_yz.dat" u 1:2 w lp lw 2 t "Extended along y, z, RCB", \
         "OCTREE/along_y.dat" u 1:2 w lp lw 2 t "Extended along y, OCTREE", \
         "OCTREE/along_z.dat" u 1:2 w lp lw 2 t "Extended along z, OCTREE", \
         "OCTREE/along_yz.dat" u 1:2 w lp lw 2 t "Extended along y, z, OCTREE", \
         "BETA/along_y.dat" u 1:2 w lp lw 2 t "Extended along y, BETA", \
         "BETA/along_z.dat" u 1:2 w lp lw 2 t "Extended along z, BETA", \
         "BETA/along_yz.dat" u 1:2 w lp lw 2 t "Extended along y, z, BETA"


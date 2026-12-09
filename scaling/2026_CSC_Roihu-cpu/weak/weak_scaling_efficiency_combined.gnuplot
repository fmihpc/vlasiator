set log x
set xrange [1:145]
#set yrange [0:1.1]
set xlabel "Nodes"
set ylabel "Efficiency"
set title "Weak scaling efficiency, total run time, (Roihu)"
set key left bottom

set term png font "Corbel,14"
set output "weak_scaling_efficiency_combined.png"

plot ribt=0 "RIB/all.dat" u 1:(ribt==0?riby0=$2:riby0, ribt=ribt+1,riby0/$2) w p lw 2 t "RIB" , \
     rcbt=0 "RCB/all.dat" u 1:(rcbt==0?rcby0=$2:rcby0, rcbt=rcbt+1,rcby0/$2) w p lw 2 t "RCB" , \
     betat=0 "BETA/all.dat" u 1:(betat==0?betay0=$2:betay0, betat=betat+1,betay0/$2) w p lw 2 t "BETA" , \
     octreet=0 "OCTREE/all.dat" u 1:(octreet==0?octreey0=$2:octreey0, octreet=octreet+1,octreey0/$2) w p lw 2 t "OCTREE", \
     1 w l lw 2 lc "black" notitle




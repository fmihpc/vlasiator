#!/bin/bash

for i in along_y.dat along_z.dat along_yz.dat all.dat
do
   echo "Nodes" "Total" "Propagate" "Spatial-space" "Velocity-space" > $i
done

for i in nodes_[0-9]*
do
   echo ${i#nodes_} \
        $(grep "total run"        $i/logfile.txt   | tr "_" "|" | tr "/" "|" | tr " " "|" | cut --delimiter="|" -f 6 ) \
        $(grep "Propagate  "      $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 | tr -d "|") \
	$(grep "Spatial-space  "  $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 ) \
	$(grep "Velocity-space  " $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 )
done > .tmp
sort -V .tmp >> along_yz.dat

for i in nodes_y_*
do
   echo ${i#nodes_y_} \
        $(grep "total run"        $i/logfile.txt   | tr "_" "|" | tr "/" "|" | tr " " "|" | cut --delimiter="|" -f 6 ) \
        $(grep "Propagate  "      $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 | tr -d "|") \
        $(grep "Spatial-space  "  $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 ) \
        $(grep "Velocity-space  " $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 )
done > .tmp
sort -V .tmp >> along_y.dat

for i in nodes_z_*
do
   echo ${i#nodes_z_} \
        $(grep "total run"        $i/logfile.txt   | tr "_" "|" | tr "/" "|" | tr " " "|" | cut --delimiter="|" -f 6 ) \
        $(grep "Propagate  "      $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 | tr -d "|") \
        $(grep "Spatial-space  "  $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 ) \
        $(grep "Velocity-space  " $i/phiprof_0.txt | tr "_" "|" | tr "/" "|" | cut --delimiter="|" -f 7 )
done > .tmp
sort -V .tmp >> along_z.dat


for i in along_y.dat along_z.dat along_yz.dat
do
   grep -v Nodes $i
done > .tmp
sort -u -V .tmp >> all.dat



# Scaling results obtained on CSC's Roihu-cpu nodes in Spring 2026

Runs done on dev/roihu_cpu in May 2026.

Scaling runs done with a 3D IPshock setup modified from the one given in samples/IPshock or previous scaling runs.

Data for the logfile's "Total run time" as well as Phiprof's "Propagate", "Spatial-space", and "Velocity-space" timers are included in the dat files in the subfolders.

Plot the results with `gnuplot -p <script>.gnuplot` for png plots, comment the relevant lines to obtain interactive plots instead.

# Weak scaling

Test run on 1 node as in the given cfg file, and extended on *n* nodes by expanding the domain by a factor *n* along the *y* and *z* dimensions respectively, and both along *y* and *z* for the cases where the node count is *m^2*. All runs using 24 tasks per node, 16 threads per task.

Four different load balancing algorithms were tested, RIB, RCB, OCTREE, and BETA, the latter two being set as below in the cfg file.
```
[loadBalance]
algorithm = HSFC
optionKey = CURVE
optionValue = Octree # alternative: Beta
```

In a folder with folders names `nodes_1` and growing node counts, the script `extract.sh` can be run to extract the timings for the plotting scripts, as it becomes tedious to do everything by hand.

![](weak/weak_scaling_combined.png)
![](weak/weak_scaling_efficiency_combined.png)

Plots for the individual cases are in the subfolders.

# Strong scaling
Tests run with the given cfg. All runs using 24 tasks per node, 16 threads per task.

![](strong/strong_scaling_light.png)
![](strong/strong_scaling_medium.png)
![](strong/strong_scaling_heavy.png)

![](strong/strong_scaling_efficiency_light.png)
![](strong/strong_scaling_efficiency_medium.png)
![](strong/strong_scaling_efficiency_heavy.png)


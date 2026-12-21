In this directory can be found the configuration files for Haaja et. al. 2026, used for the results in Test 2.

After compiling Vlasiator, to reproduce the results, it can be run, in each test's respective folder with the command

../../../vlasiator --run_config \<file\>

where \<file\> is the config file of each test.

The test "tc" is the test where the wave packet propagates from the timeclass level 0 region to the timeclass level 1 region, and the test "baseline" is it's baseline

The test "tc_flip" is the test where the wave packet propagates from the timeclass level 1 region to the timeclass level 0 region, and the test "baseline_flip" is it's baseline

Note: All tests must be run with one (1) MPI process!
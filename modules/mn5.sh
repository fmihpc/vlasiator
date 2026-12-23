#!/bin/bash

# MareNostrum5 GPP partition, LLVM/Clang with Open MPI
module load openmpi/4.1.5-gcc
module load llvm/20

# Make the Open MPI wrappers (mpicc / mpicxx / mpic++) use clang instead of gcc
export OMPI_CC=clang
export OMPI_CXX=clang++

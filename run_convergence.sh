#!/bin/bash
gfortran thomas_module.f90 poisson1.f90 -o poisson1
rm -f convergence.txt                                       #cleans up file from the previous run
# N doubles at each step (h halves), so the order is easier to calculate (is the error ratio)
for N in 10 20 40 80 160 320; do echo $N | ./poisson1; done 
cat convergence.txt
python3 plot_convergence.py 
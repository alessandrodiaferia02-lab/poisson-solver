#!/bin/bash
gfortran thomas_module.f90 poisson3.f90 -o poisson3
for sigma in 0 1.d-4 -1.d-4; do echo 10 $sigma | ./poisson3; mv poisson3.txt poisson3_sigma_$sigma.txt; done

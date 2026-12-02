#!/bin/sh
#
# installs the necessary dependencies for building with GNU (`gfortran`) and OpenMPI
#
sudo apt-get update -y -o Acquire::Retries=3
sudo apt-get install -y -o Acquire::Retries=3 gfortran libopenmpi-dev libfftw3-dev

#!/bin/bash
set -e

g++ -fPIC --shared -std=c++17 -Wall -O3 -fopenmp \
    vhci_jf_functions.cpp vhci_jf_functions_wrapper.cpp \
    $(python3 -m pybind11 --includes) \
    -I${HOME}/include \
    -I${CONDA_PREFIX}/include \
    -I${CONDA_PREFIX}/include/eigen3 \
    -o vhci_jf_functions.so

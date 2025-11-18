#!/bin/bash
rm -rf build
mkdir -p build
cd third_party/kissat-sc24
chmod +x configure
chmod +x scripts/*
./configure --quiet
make -j$(nproc)
cd ../../
cd build
cmake ..
make -j$(nproc)
cd ..
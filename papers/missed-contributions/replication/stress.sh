#!/bin/sh
set -eu
cd "$(dirname "$0")"
c++ -O3 -std=c++17 -shared -fPIC live12/engine.cpp -o live12/engine.so
python3 manual/stress_check.py

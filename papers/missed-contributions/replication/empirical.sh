#!/bin/sh
set -eu
data=$(cd "$1" && pwd)
cd "$(dirname "$0")"
c++ -O3 -std=c++17 -shared -fPIC live12/engine.cpp -o live12/engine.so
python3 manual/compare.py "$data"
python3 manual/analyze.py "$data" > manual/analysis.log
diff expected/stress.csv manual/stress.csv
diff expected/summary.csv manual/summary.csv
echo 'All aggregates matched.'

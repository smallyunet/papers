#!/bin/sh
set -eu
cd "$(dirname "$0")"
c++ -std=c++17 -O3 certify.cpp -o upper_check
./upper_check 32960000 25 32 1
./upper_check 32961250 25 24 1
./upper_check 33000000 25 16 1
./upper_check 34813000 25 16 0
./upper_check 35000000 25 8 0
./upper_check 36250000 125 250 0
./upper_check 37500000 125 8 0

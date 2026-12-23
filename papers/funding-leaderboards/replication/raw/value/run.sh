#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 panel.py > quality.log
python3 engine.py > engine.log
python3 evaluate.py
python3 report.py > report.log
python3 capital.py > capital.log
python3 caps.py > caps.log
python3 verify.py > verified.log
python3 utility.py > utility.log

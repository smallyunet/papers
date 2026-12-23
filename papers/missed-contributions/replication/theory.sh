#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 threshold/verify.py
python3 assessment/frontier.py
python3 progress/alt/certify.py
(cd manual && python3 lower.py > lower.log && diff ../expected/lower.txt lower.log)
sh manual/certify.sh > manual/upper.log
diff expected/upper.txt manual/upper.log
echo 'All exact checks passed.'

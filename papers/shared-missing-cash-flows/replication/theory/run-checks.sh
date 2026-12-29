#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONHASHSEED=0
unset PYTHONOPTIMIZE
tmpdir=$(mktemp -d)
for script in boundaries arbitrary independent flowcheck edge_tests
do
  python3 "$script.py" > "$tmpdir/$script.log"
  cat "$tmpdir/$script.log"
  cmp "expected/$script.log" "$tmpdir/$script.log"
done
if [ "${1:-}" = full ]; then
  python3 verify.py > "$tmpdir/verify.log"
  cmp expected/verify.log "$tmpdir/verify.log"
fi
echo "All selected checks matched. Logs in $tmpdir"

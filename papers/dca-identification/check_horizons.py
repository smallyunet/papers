"""Optional numerical checks using NumPy and SciPy."""
import csv
import subprocess
import sys
from pathlib import Path

folder = Path(__file__).resolve().parent/'replication'
result = subprocess.run([sys.executable,'-B','horizons.py'], cwd=folder,
                        check=True, text=True, capture_output=True)
with (folder/'horizons.csv').open() as file:
    reference = list(csv.reader(file))
observed = list(csv.reader(result.stdout.splitlines()))
assert reference[0] == observed[0] and len(reference) == len(observed) == 37
for a,b in zip(reference[1:],observed[1:]):
    assert a[:4] == b[:4]
    for x,y,tolerance in zip(a[4:],b[4:],(1e-11,1e-11,1e-9)):
        assert abs(float(x)-float(y)) < tolerance, (a,b)
print('PASS 36 rows for three marginals, four grids and three horizons')

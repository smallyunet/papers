"""Recompute the accompanying tables and checks without altering the originals."""
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
import subprocess
import sys

root = Path(__file__).resolve().parent / 'replication'
with TemporaryDirectory() as name:
    work = Path(name)
    for file in root.glob('*.py'):
        shutil.copy2(file, work/file.name)
    for script, expected in [('finite.py','finite.csv'),('verify.py','verification.txt'),
                             ('verify_order.py','order-results.txt'),
                             ('verify_transition.py','transition-results.txt'),
                             ('actual.py','pairs.csv'),('audit.py','audit-results.txt')]:
        result = subprocess.run([sys.executable,'-B',script],cwd=work,check=True,
                                capture_output=True,text=True)
        data = (work/expected).read_text() if script == 'finite.py' else result.stdout
        if data.splitlines() != (root/expected).read_text().splitlines():
            raise RuntimeError('Mismatch in ' + expected)
        print('PASS',expected,len(data.splitlines()),'lines')

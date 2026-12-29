from single import flow
from itertools import product
from random import Random
import numpy as np

rng = Random(701)
for n in range(1, 10):
    for _ in range(55):
        w = [rng.randint(-4, 4) for _ in range(n)]
        inc = np.array([[rng.random() < 0.23 for j in w] for i in w])
        loss = min(
            sum(max(0, z) if not p else max(0, -z) for z, p in zip(w, pat))
            for pat in product((0, 1), repeat=n)
            if all(not pat[i] or pat[j] for i, j in zip(*np.nonzero(inc)))
        )
        for factor in (1, 2**30, 10**23):
            assert flow([factor * v for v in w], inc) == factor * loss
print("1485 closure tests passed")

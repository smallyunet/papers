import narrow as n
import numpy as np
n.cache=n.setup()
for i in range(3):
 for sign in (-1,1):
    n.adjust(lambda z:sign*.00012*(round(z/1.48)==i+1),f'b{i}{sign}')
    n.adjust(lambda z:sign*.00009*(z-[1.47672,2.95805,4.4491][i])*(round(z/1.48)==i+1),f'd{i}{sign}')

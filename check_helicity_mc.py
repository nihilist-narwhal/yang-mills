"""Sample the two terms of E50, independent runs for each rectangle."""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np


def task(args):
    a,b,beta,n,seed = args
    return float(subprocess.check_output([sys.argv[1]],text=True,input=f'{a} {b} {beta} {n} {seed}\n'))


if __name__=='__main__':
    L, sweeps, reps = map(int,sys.argv[2:])
    print('L beta  Y(L)  Y(rect)/2  Y(2L)   A  B  total   SE(A) SE(B) SE(total)')
    with ThreadPoolExecutor(4) as pool:
        for beta in [1.,1.5,2.,3.,5.,10.,30.]:
            jobs = [(a,b,beta,sweeps,4219+2017*j+79*k+int(beta*100))
                    for j in range(reps)
                    for k,(a,b) in enumerate([(L,L),(L,2*L),(2*L,2*L)])]
            y = np.array(list(pool.map(task,jobs))).reshape(reps,3)
            diff = y[:,[0,1,0]]-y[:,[1,2,2]]
            print(L,beta,*(f'{v:.6f}' for v in [*y.mean(axis=0),*diff.mean(axis=0),
                  *(diff.std(ddof=1,axis=0)/np.sqrt(reps))]),flush=True)

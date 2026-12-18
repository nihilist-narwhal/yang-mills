"""E57 parity tests. The first four keys identify a geometry and seed."""
from concurrent.futures import ThreadPoolExecutor
import sys
import subprocess


def run(job):
    L,b,n,seed=job
    data=''.join(f'{L} {w} {b} {n} {t} {seed+i}\n'
                 for i,(w,t) in enumerate([(L,0),(L,1),(L,-1),(2*L,1)]))
    res=subprocess.check_output([sys.argv[1]],input=data,text=True)
    return ' '.join(map(str,job))+' '+' '.join(res.split())


if __name__=='__main__':
    jobs=[]
    for L in (2,4,8,16):
        for b in ([.5,1.,1.5,2.,3.] if L<=4 else [1.,1.5,2.,3.] if L==8 else [1.5,2.]):
            for j in range(8):
                jobs.append((L,b,16000 if L<=8 else 10000,12903001+7*len(jobs)))
    if len(sys.argv)>2 and sys.argv[2]=='repeat':
        jobs=[(L,b,n,62903401+7*(i+8*j))
              for j,(L,b,n) in enumerate(((16,2.,50000),(2,1.,120000)))
              for i in range(8)]
    print('# L beta n seed r q_plus[0..20] q_minus[0..20] q_double[0..20]')
    with ThreadPoolExecutor(4) as pool:
        for row in pool.map(run,jobs):
            print(row,flush=True)

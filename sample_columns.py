"""Independent seeds for the E55 conditional charge estimator."""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def sample(job):
    h,w,b,n,seed = job
    data=f'{h} {w} {b} {n} 24 {seed}'
    row=subprocess.check_output([sys.argv[1]],input=data+'\n',text=True).strip()
    return f'{h} {w} {b} {n} {seed} {row}'


if __name__=='__main__':
    jobs=[]
    for h,w in [(2,4),(4,4),(4,8),(8,8),(8,16),(16,16)]:
        for b in ([1.,1.5] if w==4 else [1.5,2.,3.,4.]):
            for j in range(8):
                jobs.append((h,w,b,24000,570001+len(jobs)*23))
    print('# H W beta sweeps seed m0...m24',flush=True)
    with ThreadPoolExecutor(4) as pool:
        for row in pool.map(sample,jobs):
            print(row,flush=True)

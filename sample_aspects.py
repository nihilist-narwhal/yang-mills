"""E60–61 sampling grid. Supply the compiled program as argument."""
from concurrent.futures import ThreadPoolExecutor
import sys,subprocess

def run(job):
    h,w,b,n,seed=job
    data=f'{h} {w} {b} {n} 24 {seed}\n'
    result=subprocess.check_output([sys.argv[1]],input=data,text=True)
    return ' '.join(map(str,job))+' '+result.strip()

if __name__=='__main__':
    magnetic=len(sys.argv)>2 and sys.argv[2]=='magnetic'
    jobs=[]
    for h in (4,8,16,32):
        for w in (h//2,h,2*h):
            if (magnetic and (w<h or h==32)) or (h==32 and w==64):
                continue
            for b in ((1.,1.5,2.,3.) if magnetic else (1.5,2.)):
                for i in range(8):
                    n=(32000 if h<16 else 18000) if magnetic else (24000 if h<16 else 16000)
                    jobs.append((h,w,b,n,(6137311 if magnetic else 6013511)+17*len(jobs)))
    print('# H W beta n seed '+('m2 Kperp Kparallel [count sum_m2 sum_Kperp sum_Kparallel] x 50' if magnetic else 'q0..q24'))
    with ThreadPoolExecutor(4 if not magnetic else 2) as pool:
        for row in pool.map(run,jobs):
            print(row,flush=True)

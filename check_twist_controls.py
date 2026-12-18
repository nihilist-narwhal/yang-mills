"""E49. Compile a 3D variant of independent/klein_doubling.cpp and run both controls."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile
import sys
import numpy as np


def build(folder):
    s = Path('independent/klein_doubling.cpp').read_text()
    i = s.index('int S=L*L;')
    j = s.index('vector<vector<pair', i)
    s = s[:i]+"""int S=L*L*L;
    vector<Edge> edges;
    for (int i=0; i<S; ++i) {
        int x=i%L, y=(i/L)%L;
        edges.push_back({i,(i+L*L)%S,I,zero});
        edges.push_back({i,i+L*(y==L-1?1-L:1),y==L-1?h:I,zero});
        edges.push_back({i,i+(x==L-1?1-L:1),I,x==L-1?V{0,-2,-2}:zero});
    }
    """+s[j:]
    src = Path(folder)/'cube.cpp'
    src.write_text(s)
    for name, source in [('cube', src), ('xy', 'check_xy.cpp')]:
        subprocess.run(['g++','-std=c++17','-O3','-Wall','-Wextra','-Werror',
                        str(source),'-o',str(Path(folder)/name)],check=True)


def run(folder, n, sweeps, repeats):
    t, w = np.polynomial.legendre.leggauss(n)
    grid = ''.join(f'{(x+1)/2} {p/2}\n' for x,p in zip(t,w))

    def task(job):
        name, b, L, j = job
        seed = 12341 + int(b*100)*177 + 513*L + 37*j + n*99173
        data = f'{b} {L} {n} {sweeps} {seed}\n'+grid
        return float(subprocess.check_output([str(Path(folder)/name)],input=data,text=True))

    for name, L, betas in [('cube',2,[.5,.8,1.,1.5]),('xy',4,[1.,1.5,2.,2.5,3.,5.])]:
        def defect(m):
            if name=='cube':
                return m*({2:4.,4:5.86867592}[m]-2*np.pi)
            return 2*m*m*np.sin(np.pi/(2*m))**2-np.pi**2/2
        for b in betas:
            jobs = [(name,b,k,j) for j in range(repeats) for k in [L,2*L]]
            with ThreadPoolExecutor(4) as pool:
                logs = np.array(list(pool.map(task,jobs))).reshape(-1,2)
            d = logs[:,1]-logs[:,0]
            corrected = d.mean()+b*(defect(2*L)-defect(L))
            err = d.std(ddof=1)/np.sqrt(repeats)
            print(f'{name} {b:.1f}',*(f'{v:.5f}' for v in [*logs.mean(axis=0),d.mean(),
                  corrected,err,np.exp(corrected)]),flush=True)


if __name__ == '__main__':
    print('model beta log(r_L) log(r_2L) raw corrected SE exp(corrected)')
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        build(Path(tmp).resolve())
        run(Path(tmp).resolve(),*map(int,sys.argv[1:4]))

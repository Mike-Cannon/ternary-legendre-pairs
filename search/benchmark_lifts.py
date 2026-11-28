"""Fully orient compatible antipodal column pairs on a CUDA GPU."""
import argparse
import re
from pathlib import Path
from time import perf_counter

import cupy as cp
import numpy as np


SOURCE = r'''
extern "C" __global__ void profile(const int* cols, int t, int count, int mate,
                                    unsigned long long* result) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count) return;
    int n=2*t, h=(n+1)/3, bits=i;
    unsigned long long m[3]={};
    for(int j=0;j<t;++j){
        int x=cols[j], a=x%3, b=a;
        if(x>=3){
            a=(x+1)%3;b=(x+2)%3;
            if(bits&1){int tmp=a;a=b;b=tmp;}
            bits>>=1;
        }
        m[a]|=1ULL<<j;m[b]|=1ULL<<(j+t);
    }
    unsigned long long key=0;
    for(int s=1;s<=t;++s){
        int eq=0,fw=0;
        for(int c=0;c<3;++c){
            unsigned long long r=(m[c]>>s)|(m[c]<<(n-s));
            eq+=__popcll(m[c]&r);fw+=__popcll(m[(c+1)%3]&r);
        }
        key=(key*1000000007ULL+(mate?2*h-2-eq:eq))*1000000007ULL+(mate?2*h-fw:fw);
    }
    result[i]=key;
}
'''


def compress(w):
    t = len(w)//2
    return tuple(x if x == y else 6-x-y for x,y in zip(w[:t],w[t:]))


def orient(row, index):
    low, high = [], []
    for v in row:
        x = y = v
        if v >= 3:
            x, y = (v+1)%3, (v+2)%3
            if index & 1:
                x, y = y, x
            index >>= 1
        low.append(x)
        high.append(y)
    return low + high


def valid(a,b):
    n=len(a)
    h=(n+1)//3
    for s in range(1,n):
        counts=[0,0,0]
        for w in (a,b):
            for j in range(n):
                counts[(w[j]-w[(j+s)%n])%3]+=1
        if counts != [2*h-2,2*h,2*h]:
            return False
    return True


def canonical(row):
    # Cyclic translations and conjugate reversal preserve each word's PAF.
    rev=tuple((3-v%3)%3+3*(v>=3) for v in reversed(row))
    return min(r[s:]+r[:s] for r in (row,rev) for s in range(len(row)))


def bench(tasks):
    kernel=cp.RawKernel(SOURCE,'profile')
    kernel.compile()
    cp.cuda.Stream.null.synchronize()
    start=perf_counter()
    singles=joint=attempted=0
    for a,b in tasks:
        n_a,n_b=(1<<sum(v>=3 for v in r) for r in (a,b))
        singles+=n_a+n_b
        joint+=n_a*n_b
        attempted+=1
        keys=[]
        for row,amount,mate in ((a,n_a,0),(b,n_b,1)):
            out=cp.empty(amount,dtype=cp.uint64)
            kernel(((amount+127)//128,), (128,),
                   (cp.asarray(row,dtype=cp.int32),np.int32(len(row)),np.int32(amount),np.int32(mate),out))
            keys.append(out)
        order=cp.argsort(keys[0])
        sorted_keys=keys[0][order]
        lo=cp.searchsorted(sorted_keys,keys[1],side='left')
        hi=cp.searchsorted(sorted_keys,keys[1],side='right')
        idx=cp.flatnonzero(lo<hi)
        if idx.size:
            for j,left,right in zip(idx.get(),lo[idx].get(),hi[idx].get()):
                for i in order[int(left):int(right)].get():
                    x,y=orient(a,int(i)),orient(b,int(j))
                    if valid(x,y):
                        print('WITNESS', ''.join(map(str,x)), ''.join(map(str,y)),flush=True)
                        print('seconds_to_witness',perf_counter()-start)
                        return True
    cp.cuda.Stream.null.synchronize()
    elapsed=perf_counter()-start
    print(f'fully_tested={attempted} single_word_orientations={singles} joint_covered={joint} '
          f'lift_seconds={elapsed:.6f} arrangements_per_minute={60*attempted/elapsed:.2f}')
    return False


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('input',help='control or path to generator output')
    args=parser.parse_args()
    print('GPU',cp.cuda.runtime.getDeviceProperties(0)['name'])
    if args.input=='control':
        text=Path('Legendre.lean').read_text(encoding='utf-8')
        words=[list(map(int,re.search(r'def published'+k+r' : Word 32 := #v\[([^\]]+)\]',text)[1].split(','))) for k in 'AB']
        # The GPU receives only unordered columns. Original orientations are discarded.
        if not bench([tuple(canonical(compress(w)) for w in words)]): raise SystemExit('control failed')
    else:
        tasks=set()
        for line in Path(args.input).read_text(encoding='utf-8-sig').splitlines():
            if line.startswith('PAIR '):
                a,b=(canonical(tuple(map(int,w))) for w in line.split()[1:])
                tasks.add(tuple(sorted((a,b))))
        if not tasks: raise SystemExit('no compatible pairs supplied')
        print('distinct_tasks',len(tasks),flush=True)
        bench(sorted(tasks))

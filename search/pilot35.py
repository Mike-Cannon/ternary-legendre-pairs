"""Enumerate balanced length-35 words fixed by a multiplier and match exact PAFs."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
import cupy as cp


def orbits(mult):
    seen = set()
    result = []
    for i in range(35):
        if i in seen:
            continue
        orbit = []
        while i not in seen:
            seen.add(i)
            orbit.append(i)
            i = i * mult % 35
        result.append(orbit)
    return sorted(result, key=len)


def assignments(n, counts):
    rows = []
    for z in combinations(range(n), counts[0]):
        rest = sorted(set(range(n)).difference(z))
        for one in combinations(rest, counts[1]):
            row = [2] * n
            for j in z:
                row[j] = 0
            for j in one:
                row[j] = 1
            rows.append(row)
    return np.asarray(rows, dtype=np.int8)


def verify(a, b):
    n=len(a)
    count=2*((n+1)//3)
    return len(b)==n and all(Counter((w[j] - w[(j+s) % n]) % 3
                       for w in (a,b) for j in range(n)) == {0:count-2,1:count,2:count}
               for s in range(1,n))


def search(mult):
    cycles = orbits(mult)
    fixed = sum(len(o) == 1 for o in cycles)
    width = len(cycles[-1])
    assert all(len(o) in (1,width) for o in cycles)
    index = np.empty(35, dtype=np.int32)
    for i, o in enumerate(cycles):
        index[o] = i
    shifts = [o[0] for o in cycles if o[0] and o[0] <= min((-j) % 35 for j in o)]
    ix = cp.asarray(index)
    targets = np.array([22,24]*len(shifts), dtype=np.int8)
    profiles, words = [], []
    for singleton in product(range(3),repeat=fixed):
        remaining = [t-singleton.count(i) for i,t in enumerate((11,12,12))]
        if any(r < 0 or r % width for r in remaining):
            continue
        tail = assignments(len(cycles)-fixed,[r//width for r in remaining])
        labels = np.empty((len(tail),len(cycles)),dtype=np.int8)
        labels[:,:fixed] = singleton
        labels[:,fixed:] = tail
        words.append(labels)
        for start in range(0,len(labels),65536):
            w = cp.asarray(labels[start:start+65536])[:,ix]
            cols = []
            for s in shifts:
                d = (w - cp.roll(w,-s,axis=1)) % 3
                cols.extend(((d==0).sum(1),(d==1).sum(1)))
            profiles.append(cp.stack(cols,axis=1).astype(cp.int8).get())
    p = np.concatenate(profiles)
    labels = np.concatenate(words)
    def keys(x):
        return np.ascontiguousarray(x).view(np.dtype((np.void,x.shape[1]))).ravel()
    ks, complements = keys(p), keys(targets-p)
    order = np.argsort(ks)
    ordered = ks[order]
    pos = np.minimum(np.searchsorted(ordered,complements),len(order)-1)
    hits = np.flatnonzero(ordered[pos]==complements)
    print('multiplier',mult,'words',len(p),'shift representatives',shifts,'words with partners',len(hits),flush=True)
    if len(hits):
        i = hits[0]
        a,b = (labels[k,index].tolist() for k in (i,order[pos[i]]))
        return save(a,b)


def save(a,b):
    assert verify(a,b)
    n=len(a)
    Path(f'witness{n}.json').write_text(json.dumps([a,b]))
    Path(f'Length{n}Witness.lean').write_text(
            'import Legendre\nnamespace Legendre\n'
            + f'def found{n}A : Word {n} := #v{a}\ndef found{n}B : Word {n} := #v{b}\n'
            + 'set_option maxRecDepth 100000 in\nset_option maxHeartbeats 0 in\n'
            + f'theorem found{n} : IsPair found{n}A found{n}B := check_sound _ _ (by unfold Check; decide)\n'
            + f'#print axioms found{n}\nend Legendre\n')
    return True


def reflection(length=35):
    if length not in (35,41):
        raise ValueError("Expected length 35 or 41")
    half_length=length//2
    per_color=(length+1)//6
    zeros = list(combinations(range(1,half_length+1),per_color-1))
    ones = list(combinations(range(2*per_color),per_color))
    def mask(h):
        return sum(1 << i for i in h)
    zm = cp.asarray([mask(h) for h in zeros],dtype=cp.uint32)
    om = cp.asarray([mask(h) for h in ones],dtype=cp.uint32)
    kernel = cp.RawKernel(r'''
    extern "C" __global__ void profile(const unsigned *z,const unsigned *o,
        unsigned long long *a,unsigned long long *b,int n,int stride) {
      int id=blockIdx.x*blockDim.x+threadIdx.x;
      if (id>=n) return;
      unsigned half=z[id/stride], selected=o[id%stride];
      unsigned long long sets[3]={1,0,0};
      int k=0;
      for(int i=1;i<=LENGTH/2;i++) {
        int color=0;
        if (!(half&(1u<<i))) { color=(selected&(1u<<k)) ? 1:2; k++; }
        sets[color] |= (1ull<<i)|(1ull<<(LENGTH-i));
      }
      unsigned long long h=0,g=0;
      for(int s=1;s<=LENGTH/2;s++) {
        int c=0;
        for(int t=0;t<3;t++) {
          unsigned long long w=sets[t];
          c+=__popcll(w&((w>>s)|(w<<(LENGTH-s))));
        }
        h=h*1000003ull+c; g=g*1000003ull+(2*((LENGTH+1)/3)-2-c);
      }
      a[id]=h;b[id]=g;
    }''','profile',options=(f'-DLENGTH={length}',))
    n=len(zeros)*len(ones)
    a=cp.empty(n,dtype=cp.uint64)
    b=cp.empty_like(a)
    kernel(((n+255)//256,),(256,),(zm,om,a,b,np.int32(n),np.int32(len(ones))))
    order=cp.argsort(a)
    sorted_a=a[order]
    left=cp.searchsorted(sorted_a,b)
    right=cp.searchsorted(sorted_a,b,side='right')
    hits=cp.flatnonzero(right>left).get()
    print('reflection words',n,'fingerprint hits',len(hits),flush=True)
    def word(rank):
        z=set(zeros[rank//len(ones)])
        available=sorted(set(range(1,half_length+1))-z)
        o={available[j] for j in ones[rank%len(ones)]}
        half=[0 if j in z else 1 if j in o else 2 for j in range(1,half_length+1)]
        return [0]+half+half[::-1]
    for i in hits:
        x=word(int(i))
        for j in order[int(left[i]):int(right[i])].get():
            y=word(int(j))
            if verify(x,y):
                return save(x,y)


if __name__ == '__main__':
    print(cp.cuda.runtime.getDeviceProperties(0)['name'],flush=True)
    if not search(16):
        reflection()

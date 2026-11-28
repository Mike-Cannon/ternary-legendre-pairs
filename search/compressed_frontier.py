"""Enumerate balanced two-entry column arrangements with a prescribed multiplier."""
from collections import defaultdict
from pathlib import Path
import argparse
import json
import numpy as np
import cupy as cp
from benchmark_lifts import canonical, SOURCE
from content38 import lift
from pilot35 import save


def search(length,k,swaps=0):
    d=length//2
    h=(length+1)//3
    remaining=set(range(d))
    orbits=[]
    while remaining:
        j=min(remaining)
        group=[]
        while j in remaining:
            group.append(j)
            remaining.remove(j)
            j=k*j%d
        orbits.append(group)
    orbits.sort(key=len,reverse=True)
    cols=np.array([(2,0,0),(0,2,0),(0,0,2),(0,1,1),(1,0,1),(1,1,0)])
    target=(h-1,h,h)
    row=[0]*d
    rows=set()
    def visit(level,counts):
        if level==len(orbits):
            rows.add(canonical(tuple(row)))
            return
        group=orbits[level]
        for v,col in enumerate(cols):
            next_counts=counts+len(group)*col
            if np.any(next_counts>target):
                continue
            for j in group:
                row[j]=v
            visit(level+1,next_counts)
    visit(0,np.zeros(3,dtype=int))
    for _ in range(swaps):
        expanded=set(rows)
        for word in rows:
            for i in range(d):
                for j in range(i):
                    if word[i]==word[j]:
                        continue
                    w=list(word)
                    w[i],w[j]=w[j],w[i]
                    expanded.add(canonical(tuple(w)))
        rows=expanded
    labels=sorted(rows)
    c=cols[np.array(labels)].astype(np.int16)
    profiles=[(c*c).sum((1,2))]
    for s in range(1,d//2+1):
        shifted=np.roll(c,-s,1)
        profiles.extend([(c*shifted).sum((1,2)),(c*np.roll(shifted,1,2)).sum((1,2))])
    profiles=np.stack(profiles,1)
    desired=np.array([2*length+2*h-2]+[4*h-4,4*h]*(d//2))
    lookup=defaultdict(list)
    for i,p in enumerate(profiles):
        lookup[p.tobytes()].append(i)
    kernel=cp.RawKernel(SOURCE,'profile')
    tested=0
    for j,p in enumerate(profiles):
        for i in lookup.get((desired-p).tobytes(),()):
            if i>j:
                continue
            tested+=1
            result=lift(kernel,labels[i],labels[j])
            if result:
                save(*result)
                return dict(words=len(rows),tested=tested,witness=True)
    return dict(words=len(rows),tested=tested,witness=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('length',type=int)
    parser.add_argument('multiplier',type=int)
    parser.add_argument('--swaps',type=int,default=0)
    args=parser.parse_args()
    r=search(args.length,args.multiplier,args.swaps)
    print(r,flush=True)
    Path(f'compressed-{args.length}-{args.multiplier}-{args.swaps}.json').write_text(json.dumps(r))

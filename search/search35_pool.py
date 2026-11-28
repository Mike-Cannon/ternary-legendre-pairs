"""Replay the benchmark pool and exhaust its inequivalent seven-column pairs."""
import json
import os
import subprocess
from functools import lru_cache
from pathlib import Path
from time import time
import cupy as cp
import numpy as np
from benchmark35 import choices, exhaust, keys, pool
from math import prod

OUT=Path('pool35-results')
TYPES=[(a,b,5-a-b) for a in range(6) for b in range(6-a)]
INDEX={v:i for i,v in enumerate(TYPES)}
CONJ=bytes([INDEX[a,c,b] for a,b,c in TYPES]+list(range(len(TYPES),256)))


@lru_cache(maxsize=100000)
def images(w):
    result=[]
    for k in range(1,7):
        v=bytes(w[(k*j)%7] for j in range(7))
        r=v[::-1].translate(CONJ)
        result.append(min(t[i:]+t[:i] for t in (v,r) for i in range(7)))
    return result


def canonical(a,b):
    return min(min(x,y)+max(x,y) for x,y in zip(images(a),images(b)))


def cost(w):
    return prod(len(choices(TYPES[c])) for c in w)//5


def make_queue():
    rng=cp.random.RandomState(3507)
    a,pa=pool(7,rng)
    b,pb=pool(7,rng)
    target=np.array([158,110,120,110,120,110,120],dtype=np.int16)
    ak,bk=keys(pa),keys(target-pb)
    order=np.argsort(ak)
    left=np.searchsorted(ak[order],bk); right=np.searchsorted(ak[order],bk,side='right')
    def encode(rows):
        lookup=np.zeros((6,6),np.uint8)
        for i,(x,y,_) in enumerate(TYPES):
            lookup[x,y]=i
        return lookup[rows[:,:,0],rows[:,:,1]]
    a,b=encode(a),encode(b)
    pairs=set()
    for j in np.flatnonzero(right>left):
        for i in order[left[j]:right[j]]:
            pairs.add(canonical(a[i].tobytes(),b[j].tobytes()))
    tasks=sorted(pairs,key=lambda p:(cost(p[:7])+cost(p[7:]),p))
    print('raw',sum(right-left),'classes',len(tasks),flush=True)
    path=OUT/'queue.txt'
    tmp=path.with_suffix('.tmp')
    tmp.write_text(''.join(p.hex()+'\n' for p in tasks))
    tmp.replace(path)
    return tasks


def certify():
    proc=subprocess.run(['lake','env','lean','Length35Witness.lean'],capture_output=True,text=True)
    (OUT/'lean.log').write_text(proc.stdout+proc.stderr)
    proc.check_returncode()
    print(proc.stdout,flush=True)


def main():
    OUT.mkdir(exist_ok=True)
    q=OUT/'queue.txt'
    tasks=[bytes.fromhex(s) for s in q.read_text().splitlines()] if q.exists() else make_queue()
    ledger=OUT/'completed.jsonl'
    done={json.loads(s)['pair'] for s in ledger.read_text().splitlines()} if ledger.exists() else set()
    if Path('witness35.json').exists():
        certify()
        return
    deadline=float(os.environ.get('LEGENDRE_GPU_UNTIL','inf'))
    with ledger.open('a',buffering=1) as log:
        for i,p in enumerate(tasks):
            if time()>=deadline or (OUT/'STOP').exists():
                print('paused',i,flush=True)
                break
            if p.hex() in done:
                continue
            a,b=sorted([p[:7],p[7:]],key=cost)
            res=exhaust(dict(a=[TYPES[c] for c in a],b=[TYPES[c] for c in b]))
            print(json.dumps(dict(pair=p.hex(),**res)),file=log)
            if res['witness']:
                certify()
                return
            if (i+1)%100==0:
                print('completed',i+1,'of',len(tasks),flush=True)


if __name__=='__main__':
    main()

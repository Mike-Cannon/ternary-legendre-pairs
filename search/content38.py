"""GPU compressed-word generation, complementary matching, and exact lifting."""
import argparse
import itertools
import json
import math
import subprocess
import time
from functools import lru_cache
from pathlib import Path

import cupy as cp
import numpy as np
from benchmark_lifts import canonical, orient, valid, SOURCE

P = 1824000001
FULL = (1 << 19)-1
CHUNK = 1 << 20
OUT = Path("content38-results")


@lru_cache(maxsize=64)
def subsets(n,k,necklace):
    out=[]
    for indices in itertools.combinations(range(n),k):
        bits=sum(1<<i for i in indices)
        if necklace and any((((bits>>s)|(bits<<(19-s))) & FULL)<bits for s in range(1,19)):
            continue
        out.append(bits)
    return np.array(out,dtype=np.uint32)


class Content:
    def __init__(self,counts):
        self.order=sorted((i for i in range(6) if counts[i]),key=lambda i:(counts[i],i))
        n=19
        self.parts=[]
        for j,c in enumerate(self.order[:-1]):
            self.parts.append(subsets(n,counts[c],j==0))
            n-=counts[c]
        self.size=math.prod(map(len,self.parts))
        assert self.size==size(counts)
        offsets=np.cumsum([0]+[len(p) for p in self.parts[:-1]])
        self.gpu=[cp.asarray(np.concatenate(self.parts)),cp.array(self.order+[-1]*(6-len(self.order)),dtype='i'),
                  cp.asarray(offsets,dtype='i'),cp.array([len(p) for p in self.parts],dtype='i')]

    def decode(self,rank):
        free=list(range(19));row=[self.order[-1]]*19
        for c,part in zip(self.order,self.parts):
            rank,digit=divmod(rank,len(part))
            mask=int(part[digit])
            for i,j in enumerate(free):
                if mask>>i&1: row[j]=c
            free=[j for i,j in enumerate(free) if not (mask>>i&1)]
        return tuple(row)

    def encode(self,row):
        # Translate the first support to its selected representative.
        for s in range(19):
            w=row[s:]+row[:s]
            mask=sum(1<<i for i,c in enumerate(w) if c==self.order[0])
            idx=np.flatnonzero(self.parts[0]==mask)
            if idx.size: break
        else: raise AssertionError("missing translated support")
        free=list(range(19)); rank=0; base=1
        for c,part in zip(self.order,self.parts):
            mask=sum(1<<i for i,j in enumerate(free) if w[j]==c)
            rank+=base*int(np.flatnonzero(part==mask)[0])
            base*=len(part)
            free=[j for j in free if w[j]!=c]
        assert self.decode(rank)==w
        return rank


def size(counts):
    return math.factorial(19)//math.prod(math.factorial(k) for k in counts)//19


def types():
    for d in itertools.product(range(7),repeat=3):
        m=19-sum(d)
        c=d+tuple(m+2*i-t for i,t in zip(d,(12,13,13)))
        if sum(d)<=12 and min(c)>=0: yield c


def conjugate_type(c):
    return (c[0],c[2],c[1],c[3],c[5],c[4])


def sums_table():
    w=pow(7,(P-1)//3,P); z=pow(7,(P-1)//19,P)
    assert pow(w,3,P)==pow(z,19,P)==1 and w!=1 and z!=1
    out=np.zeros((2,2,6,3,128),dtype='uint32')
    for f,sign,c,block in itertools.product(range(2),range(2),range(6),range(3)):
        direction=1-2*sign
        coef=(2 if c<3 else -1)*pow(w,direction*(c%3),P)
        values=[coef*pow(z,direction*(f+1)*(block*7+j),P) for j in range(7)]
        out[f,sign,c,block]=[sum(v for j,v in enumerate(values) if k>>j&1)%P for k in range(128)]
    return cp.asarray(out)


def profile(row):
    # Twice real part and imaginary part divided by sqrt(3)/2.
    out=[]
    for s in range(10):
        r=v=0
        for j,x in enumerate(row):
            y=row[(j+s)%19]
            k=(x-y)%3
            weight=(2 if x<3 else -1)*(2 if y<3 else -1)
            r+=weight*(2,-1,-1)[k];v+=weight*(0,1,-1)[k]
        out.append((r,v))
    return out


def compatible(a,b):
    return all(r+q==(148 if s==0 else -8) and v+u==0
               for s,((r,v),(q,u)) in enumerate(zip(profile(a),profile(b))))


def label(row):
    return ''.join(map(str,row))


def task_id(a,b):
    # Common index multipliers preserve existence of lifts. Independent cyclic
    # rotations and conjugate reversals preserve the full PAF after lifting.
    # Odd representatives of all units mod 19 are units mod 38 as well.
    orbit=[]
    for u in range(1,19):
        images=[label(canonical(tuple(w[j*u%19] for j in range(19)))) for w in (a,b)]
        orbit.append(':'.join(sorted(images)))
    return min(orbit)


def lift(kernel,a,b):
    keys=[]
    for mate,row in enumerate((a,b)):
        n=1<<sum(c>=3 for c in row)
        arr=cp.empty(n,dtype='uint64')
        kernel(((n+127)//128,),(128,),(cp.array(row,dtype='i'),np.int32(len(row)),np.int32(n),np.int32(mate),arr))
        keys.append(arr)
    order=cp.argsort(keys[0]); ref=keys[0][order]
    lo=cp.searchsorted(ref,keys[1]);hi=cp.searchsorted(ref,keys[1],side='right')
    indices=cp.flatnonzero(lo<hi)
    for j,l,h in zip(indices.get(),lo[indices].get(),hi[indices].get()):
        for i in order[int(l):int(h)].get():
            x=orient(a,int(i));y=orient(b,int(j))
            if valid(x,y): return x,y
    return None


def certify(x,y):
    file=Path("Length38Witness.lean")
    file.write_text("import Legendre\nnamespace Legendre\n"
        +f"def foundA : Word 38 := #v{str(x)}\ndef foundB : Word 38 := #v{str(y)}\n"
        +"set_option maxRecDepth 100000 in\nset_option maxHeartbeats 0 in\n"
        +"theorem found38 : IsPair foundA foundB := check_sound _ _ (by unfold Check; decide)\n"
        +"#print axioms found38\nend Legendre\n",encoding="utf8")
    log=subprocess.run(['lake',"env","lean",str(file)],capture_output=True,text=True,encoding="utf8")
    (OUT/"lean.log").write_text(log.stdout+log.stderr,encoding="utf8")
    log.check_returncode()


def run(deadline,reference_cap):
    OUT.mkdir(exist_ok=True)
    records=OUT/"coverage.jsonl"; witness=OUT/"witness.json"
    if witness.exists():
        certify(*json.loads(witness.read_text()));return
    def readlines(path):
        return [json.loads(s) for s in path.read_text().splitlines()] if path.exists() else []
    progress={}
    for v in readlines(records):
        # Legacy records described one chunk each, sorted by increasing rank.
        job=v['job']
        stripe=tuple(job[:3])+(v['na'],)
        if v.get('start',job[3])!=progress.get(stripe,0):
            raise ValueError(f'noncontiguous checkpoint {stripe}')
        progress[stripe]=v.get('stop',job[3]+v['nb'])
    done_file=OUT/"lifts.jsonl"
    seen={v['pair'] for v in readlines(done_file)}
    gen=cp.RawKernel(Path("content38.cu").read_text(),"generate")
    orient_kernel=cp.RawKernel(SOURCE,'profile')
    sums=sums_table()
    def keys(c,start,n,mate):
        out=cp.empty(n,dtype='uint64')
        gen(((n+255)//256,),(256,),(np.uint64(start),np.int32(n),*c.gpu,sums,np.int32(mate),out))
        return out
    # Replay diverse ranks on the host; check both directions of the fingerprint.
    test=Content((2,0,0,9,4,4))
    for rank in (0,12345,test.size-1):
        row=test.decode(rank)
        z=pow(7,(P-1)//19,P); w=pow(7,(P-1)//3,P)
        for mate in (0,1):
            expected=0
            for f in (1,2):
                val=1
                for sign in (1,-1):
                    val*=sum((2 if c<3 else -1)*pow(w,sign*(c%3),P)*pow(z,sign*f*j,P) for j,c in enumerate(row))
                value=(78-val if mate else val)%P
                expected=(expected<<32)|value
            assert int(keys(test,rank,1,mate).get()[0])==expected
    control=('0123114454444431441','1352444552523555255')
    vals=[]
    assert compatible(*(tuple(map(int,w)) for w in control))
    for mate,word in enumerate(control):
        row=tuple(map(int,word)); c=Content(tuple(row.count(i) for i in range(6)))
        vals.append(int(keys(c,c.encode(row),1,mate).get()[0]))
    assert vals[0]==vals[1]
    all_types=list(types())
    jobs=[]
    for a,b in itertools.combinations_with_replacement(all_types,2):
        if sum(a[:3])+sum(b[:3])!=12: continue
        if sorted((a,b))>sorted((conjugate_type(a),conjugate_type(b))): continue
        a,b=sorted((a,b),key=lambda c:(size(c),c))
        # One reference tile can stay resident even for the largest contents.
        jobs.append((a,b))
    jobs.sort(key=lambda pair:sum(size(c) for c in pair))
    print('GPU',cp.cuda.runtime.getDeviceProperties(0)['name'],'families',len(jobs),flush=True)
    for a,b in jobs:
        A,B=Content(a),Content(b)
        names=(','.join(map(str,a)),','.join(map(str,b)))
        # Keep the old stripe boundaries in partially completed families.
        prior=[k for k in progress if k[:2]==names]
        cap=max(k[3] for k in prior) if prior else reference_cap
        for i in range(0,A.size,cap):
            ref_count=min(cap,A.size-i)
            stripe=names+(i,ref_count)
            ref=order=None
            start=progress.get(stripe,0)
            matched=novel=0
            for j in range(start,B.size,CHUNK):
                if time.time()>=deadline or (OUT/'STOP').exists():return
                n=min(CHUNK,B.size-j)
                if ref is None:
                    raw=keys(A,i,ref_count,0);order=cp.argsort(raw);ref=raw[order];del raw
                target=keys(B,j,n,1)
                lo=cp.searchsorted(ref,target);hi=cp.searchsorted(ref,target,side='right')
                ids=cp.flatnonzero(lo<hi)
                exact=fresh=0
                for offset,l,h in zip(ids.get(),lo[ids].get(),hi[ids].get()):
                    right=B.decode(j+int(offset))
                    for idx in order[int(l):int(h)].get():
                        left=A.decode(i+int(idx))
                        if not compatible(left,right):continue
                        exact+=1
                        key=task_id(left,right)
                        if key in seen:continue
                        x,y=(tuple(map(int,s)) for s in key.split(':'))
                        result=lift(orient_kernel,x,y)
                        if result:
                            witness.write_text(json.dumps(result))
                            print('WITNESS',result,flush=True);certify(*result);return
                        with done_file.open('a') as out: print(json.dumps(dict(pair=key)),file=out)
                        seen.add(key);fresh+=1
                matched+=exact;novel+=fresh
                if j+n==B.size or j+n-start>=64*CHUNK:
                    with records.open('a') as out:
                        print(json.dumps(dict(job=[*names,i,start],na=ref_count,nb=j+n-start,
                            start=start,stop=j+n,exact=matched,lifts=novel)),file=out)
                    start=j+n;matched=novel=0
            del ref,order
        print('completed',a,b,'sizes',A.size,B.size,'lifted',len(seen),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--until",type=float,required=True,help="absolute Unix timestamp, UTC")
    parser.add_argument("--reference-cap",type=int,default=1<<23)
    args=parser.parse_args()
    run(args.until,args.reference_cap)

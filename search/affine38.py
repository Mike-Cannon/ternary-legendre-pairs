"""Full-content, affine-orbit CUDA search. Checkpoint each completed target tile."""
import argparse
import itertools
import json
import math
import time
from functools import lru_cache
from pathlib import Path

import cupy as cp
import numpy as np
from content38 import OUT, SOURCE, certify, compatible, conjugate_type, lift, profile, subsets, types

CHUNK=1<<20
IDSHIFT=40
PROGRESS=OUT/"affine-coverage.jsonl"


@lru_cache(maxsize=1)
def affine_luts():
    out=np.zeros((18*19,3,128),dtype=np.uint32)
    for u in range(1,19):
        for t in range(19):
            for block in range(3):
                bits=[1<<((u*(7*block+j)+t)%19) for j in range(7)]
                out[(u-1)*19+t,block]=[sum(v for j,v in enumerate(bits) if k>>j&1) for k in range(128)]
    return out


def image(m,lut):
    return lut[...,0,m&127]|lut[...,1,(m>>7)&127]|lut[...,2,m>>14]


@lru_cache(maxsize=40)
def prefixes(k,l):
    lut=affine_luts(); covered=set();first=[];second=[];area=0
    for x in subsets(19,k,False):
        x=int(x)
        if x in covered:continue
        imgs=image(x,lut); orbit=set(map(int,imgs));covered.update(orbit)
        stab=np.flatnonzero(imgs==x)
        free=[i for i in range(19) if not x>>i&1]
        compact=subsets(19-k,l,False);expanded=np.zeros_like(compact)
        for j,pos in enumerate(free):expanded|=((compact>>j)&1)<<pos
        select=np.ones(len(expanded),dtype=bool)
        stabilizers=np.zeros(len(expanded),dtype=np.int32)
        for g in stab:
            transformed=image(expanded,lut[g])
            select &= expanded<=transformed
            stabilizers+=expanded==transformed
        reps=expanded[select]
        # Orbit-stabilizer independently checks that the prefix table has full coverage.
        area+=int(np.sum(342//stabilizers[select]))
        first.extend([x]*len(reps));second.extend(reps)
    assert area==math.comb(19,k)*math.comb(19-k,l)
    return np.array(first,dtype='uint32'),np.array(second,dtype='uint32')


class Family:
    def __init__(self,c):
        self.counts=c
        self.order=sorted((i for i in range(6) if c[i]),key=lambda i:(c[i],i))
        self.d=sum(c[:3])
        k,l=(c[i] for i in self.order[:2])
        self.f,self.s=prefixes(k,l)
        self.parts=[]; n=19-k-l
        for v in self.order[2:-1]:
            self.parts.append(subsets(n,c[v],False));n-=c[v]
        self.size=len(self.f)*math.prod(map(len,self.parts))

    def gpu(self):
        return (cp.asarray(self.f),cp.asarray(self.s),np.int32(len(self.f)),
                cp.asarray(np.concatenate(self.parts) if self.parts else [0],dtype=cp.uint32),
                cp.array(self.order+[-1]*(6-len(self.order)),dtype='i'),
                cp.array([0,0]+list(np.cumsum([0]+[len(p) for p in self.parts[:-1]])),dtype='i'),
                cp.array([1,1]+list(map(len,self.parts)),dtype='i'),np.int32(self.d))

    def decode(self,rank):
        rank,i=divmod(rank,len(self.f));f=int(self.f[i]);s=int(self.s[i])
        row=[self.order[-1]]*19
        for j in range(19):
            if f>>j&1:row[j]=self.order[0]
            if s>>j&1:row[j]=self.order[1]
        free=[j for j in range(19) if not (f|s)>>j&1]
        for c,part in zip(self.order[2:],self.parts):
            rank,i=divmod(rank,len(part));mask=int(part[i])
            for j,pos in enumerate(free):
                if mask>>j&1:row[pos]=c
            free=[v for j,v in enumerate(free) if not mask>>j&1]
        return tuple(row)

    def encode_image(self,row):
        # Used for controls only. Find its chosen first-two-support representative.
        c0,c1=self.order[:2]
        look={(int(x),int(y)):i for i,(x,y) in enumerate(zip(self.f,self.s))}
        for u,t in itertools.product(range(1,19),range(19)):
            v=tuple(row[(j*u+t)%19] for j in range(19))
            masks=[sum(1<<j for j,x in enumerate(v) if x==k) for k in (c0,c1)]
            ix=look.get(tuple(masks))
            if ix is None:continue
            rank=ix;base=len(self.f);free=[j for j in range(19) if v[j] not in (c0,c1)]
            for c,p in zip(self.order[2:],self.parts):
                mask=sum(1<<j for j,k in enumerate(free) if v[k]==c)
                rank+=base*int(np.flatnonzero(p==mask)[0]);base*=len(p)
                free=[k for k in free if v[k]!=c]
            assert v==self.decode(rank)
            return rank
        raise AssertionError('no affine representative')


def make_probe():
    # The trig functions only choose a useful integer test vector; no bound
    # ever depends on their numerical precision.
    v=[round(16*math.sin(2*math.pi*j/19)/math.sqrt(3)*2) for j in range(19)]
    u=[round(16*math.cos(2*math.pi*j/19)+v[j]/2) for j in range(19)]
    real=[];imag=[]
    for s in range(19):
        r=q=0
        for j in range(19):
            a,b=u[j],v[j];c,d=u[(j+s)%19],v[(j+s)%19]
            r+=2*a*c+2*b*d-a*d-b*c;q+=b*c-a*d
        real.append(r);imag.append(q)
    assert max(map(abs,real+imag))*9*(152+3*76)<2**31
    return np.array(real+imag,dtype='i')


def host_key(row,mate):
    prof=profile(row); entries={}
    for s,(r,im) in enumerate(prof[1:],1):
        eq=(r+76)//3;fw=(76-eq+im)//2;rev=76-eq-fw
        for lag,val in ((s,fw),(19-s,rev)):
            entries[lag]=(48-eq)*128+52-val if mate else eq*128+val
    seq=min(tuple(entries[u*pow(2,k,19)%19] for k in range(18)) for u in range(1,19))
    key=0
    for x in seq:key=(key*1000000007+x)%(1<<64)
    return key


@lru_cache(maxsize=65536)
def images(row):
    out=[]
    for u in range(1,19):
        a=''.join(str(row[j*u%19]) for j in range(19))
        b=a[::-1].translate(str.maketrans('012345','021354'))
        out.append(min((s+s)[i:i+19] for s in (a,b) for i in range(19)))
    return out


def taskkey(a,b):
    return min(':'.join(sorted(p)) for p in zip(images(a),images(b)))


def records(path):
    if path.exists():
        with path.open() as stream:
            for line in stream:yield json.loads(line)


def append(path,obj):
    with path.open('a') as f:print(json.dumps(obj,separators=(',',':')),file=f)


def run(until,budget,order):
    OUT.mkdir(exist_ok=True)
    witness=OUT/'witness.json'
    if witness.exists():certify(*json.loads(witness.read_text()));return
    done=OUT/'lifts.jsonl'
    seen={v['pair'] for v in records(done)}
    print('device',cp.cuda.runtime.getDeviceProperties(0)['name'],flush=True)
    families=[Family(c) for c in sorted(types()) if c<=conjugate_type(c)]
    tables={}
    def table(i):
        if i not in tables:tables[i]=families[i].gpu()
        return tables[i]
    probe=cp.asarray(make_probe())
    gen=cp.RawKernel(Path('affine38.cu').read_text(),'affine')
    orientation=cp.RawKernel(SOURCE,'profile')
    def raw(i,start,count,mate):
        keys=cp.empty(count,dtype='uint64');keep=cp.empty(count,dtype='uint8')
        gen(((count+127)//128,),(128,),(np.uint64(start),np.int32(count),*table(i),probe,
                                          np.int32(mate),keys,keep))
        return keys,keep
    # A genuine compatible pair must survive both the PSD and invariant tests.
    validated=[]
    for mate,w in enumerate(('0123114454444431441','1352444552523555255')):
        row=tuple(map(int,w));counts=tuple(row.count(i) for i in range(6))
        if counts>conjugate_type(counts):
            row=tuple((3-x%3)%3+3*(x>=3) for x in reversed(row))
        idx=next(i for i,f in enumerate(families) if f.counts==tuple(row.count(k) for k in range(6)))
        rank=families[idx].encode_image(row)
        key,keep=raw(idx,rank,1,mate)
        assert int(keep.get()[0])==1 and int(key.get()[0])==host_key(row,mate)
        validated.append(int(key.get()[0]))
    assert validated[0]==validated[1]
    print('affine control passed; families',len(families),flush=True)
    covered={}
    for x in records(PROGRESS):covered[tuple(x['job'])]=x['stop']
    for d in order:
        sources=[i for i,f in enumerate(families) if f.d==d]
        targets=[i for i,f in enumerate(families) if f.d==12-d]
        # Each group is bounded in raw ranks, hence also in filtered records.
        groups=[];group=[];space=budget
        for i in sources:
            start=0
            while start<families[i].size:
                n=min(space,families[i].size-start)
                group.append((i,start,n));space-=n;start+=n
                if space==0:groups.append(group);group=[];space=budget
        if group:groups.append(group)
        for g,group in enumerate(groups):
            jobbase=(d,budget,g)
            if all(covered.get(jobbase+(i,),0)==families[i].size for i in targets):continue
            keylist=[];idlist=[]
            for i,start,length in group:
                for j in range(start,start+length,CHUNK):
                    if time.time()>=until:return
                    n=min(CHUNK,start+length-j);keys,keep=raw(i,j,n,0)
                    index=cp.flatnonzero(keep)
                    keylist.append(keys[index]);idlist.append(index.astype(cp.uint64)+np.uint64((i<<IDSHIFT)+j))
            keys=cp.concatenate(keylist);ids=cp.concatenate(idlist)
            del keylist,idlist
            sorted_idx=cp.argsort(keys)
            ref=keys[sorted_idx];refids=ids[sorted_idx];del keys,ids,sorted_idx
            print('index',d,g+1,'/',len(groups),'retained',len(ref),flush=True)
            for i in targets:
                job=jobbase+(i,);start=covered.get(job,0)
                exact=fresh=survive=0
                for j in range(start,families[i].size,CHUNK):
                    if time.time()>=until or (OUT/'STOP-AFFINE').exists():return
                    n=min(CHUNK,families[i].size-j);keys,keep=raw(i,j,n,1)
                    index=cp.flatnonzero(keep);targets_key=keys[index];survive+=len(index)
                    lo=cp.searchsorted(ref,targets_key);hi=cp.searchsorted(ref,targets_key,side='right')
                    hits=cp.flatnonzero(lo<hi)
                    for off,l,h in zip(index[hits].get(),lo[hits].get(),hi[hits].get()):
                        b=families[i].decode(j+int(off))
                        for encoded in refids[int(l):int(h)].get():
                            code=int(encoded);a=families[code>>IDSHIFT].decode(code% (1<<IDSHIFT))
                            for u in range(1,19):
                                aligned=tuple(b[k*u%19] for k in range(19))
                                if not compatible(a,aligned):continue
                                exact+=1
                                task=taskkey(a,aligned)
                                if task in seen:continue
                                x,y=(tuple(map(int,w)) for w in task.split(':'))
                                result=lift(orientation,x,y)
                                if result:
                                    witness.write_text(json.dumps(result))
                                    print('WITNESS',result,flush=True);certify(*result);return
                                append(done,dict(pair=task));seen.add(task);fresh+=1
                    if j+n==families[i].size or j+n-start>=64*CHUNK:
                        append(PROGRESS,dict(job=job,start=start,stop=j+n,retained=survive,exact=exact,lifts=fresh))
                        start=j+n;exact=fresh=survive=0
            del ref,refids
            cp.get_default_memory_pool().free_all_blocks()
        print('completed equal-column split',d,12-d,'total distinct lifts',len(seen),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--until',type=float,required=True)
    p.add_argument('--budget',type=int,default=1<<28)
    p.add_argument('--order',type=int,nargs='+',default=[6,5,4,3,2,1,0])
    opt=p.parse_args()
    run(opt.until,opt.budget,opt.order)

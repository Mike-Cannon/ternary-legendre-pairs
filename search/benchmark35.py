"""Compare complementary compressed profiles and bounded lift joins at length 35."""
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path
from time import perf_counter
import json
import numpy as np
import cupy as cp
from pilot35 import save, verify

POOL = 262144
WINDOW = 1 << 20
SAMPLES = 12


def pool(d, rng):
    h = 35 // d
    contents, profiles = [], []
    alphabet = cp.asarray(np.repeat(np.arange(3), [11,12,12]))
    for _ in range(POOL // 16384):
        order = cp.argsort(rng.random_sample((16384,35)), axis=1)
        words = alphabet[order].reshape(-1,h,d)
        c = cp.stack([(words == r).sum(axis=1) for r in range(3)], axis=2).astype(cp.int16)
        cols = [(c*c).sum(axis=(1,2))]
        for s in range(1,d//2+1):
            shifted = cp.roll(c,-s,axis=1)
            cols.extend(((c*shifted).sum(axis=(1,2)), (c*cp.roll(shifted,1,axis=2)).sum(axis=(1,2))))
        contents.append(c.astype(cp.uint8).get())
        profiles.append(cp.stack(cols,axis=1).astype(cp.int16).get())
    return np.concatenate(contents), np.concatenate(profiles)


def keys(a):
    return np.ascontiguousarray(a).view(np.dtype((np.void,a.shape[1]*a.itemsize))).ravel()


@lru_cache(None)
def choices(counts):
    return [w for w in product(range(3),repeat=sum(counts))
            if tuple(w.count(i) for i in range(3)) == counts]


def prepare(columns, reduce_rotations=False):
    d = len(columns)
    options = [choices(tuple(map(int,col))) for col in columns]
    if reduce_rotations:
        j=next(j for j,opt in enumerate(options) if len(opt)>1)
        options[j]=[w for w in options[j] if w==min(w[k:]+w[:k] for k in range(len(w)))]
    masks, offsets = [], []
    for j,words in enumerate(options):
        offsets.append(len(masks))
        for w in words:
            masks.append([sum(1<<(j+d*k) for k,v in enumerate(w) if v==r) for r in (0,1)])
    sizes = [len(x) for x in options]
    return (options, prod(sizes), cp.asarray(masks,dtype=cp.uint64),
            cp.asarray(offsets,dtype=cp.int32),cp.asarray(sizes,dtype=cp.int32))


def decode(options,rank):
    w = [0]*35
    for j,opt in enumerate(options):
        rank,i = divmod(rank,len(opt))
        w[j::len(options)] = opt[i]
    return w


KERNEL = cp.RawKernel(r'''
extern "C" __global__ void fingerprint(const unsigned long long *m, const int *off,
 const int *size, int d, unsigned long long base, int n, int comp, unsigned long long *out) {
    int id=blockIdx.x*blockDim.x+threadIdx.x;
    if(id>=n) return;
    unsigned long long rank=base+id,a=0,b=0,mask=(1ull<<35)-1;
    for(int j=0;j<d;j++) {
        int p=off[j]+rank%size[j];rank/=size[j];a|=m[2*p];b|=m[2*p+1];
    }
    unsigned long long c=mask^(a|b), hash=0;
    for(int s=1;s<=17;s++) {
        unsigned long long x=(a>>s)|(a<<(35-s)), y=(b>>s)|(b<<(35-s)), z=(c>>s)|(c<<(35-s));
        int eq=__popcll((a&x)|(b&y)|(c&z));
        int fw=__popcll((b&x)|(c&y)|(a&z));
        hash=hash*1000003ull+(comp?22-eq:eq);
        hash=hash*1000003ull+(comp?24-fw:fw);
    }
    out[id]=hash;
}''','fingerprint')


def cpu_hash(w, complement):
    h=0
    for s in range(1,18):
        diffs=[(w[j]-w[(j+s)%35])%3 for j in range(35)]
        for r,t in ((0,22),(1,24)):
            c=diffs.count(r)
            h=(h*1000003+(t-c if complement else c))%2**64
    return h


def lift(ca,cb,rng):
    wall_start=perf_counter()
    data=[prepare(c) for c in (ca,cb)]
    starts=[]; times=[]; hashes=[]
    for side,(opts,total,m,off,sizes) in enumerate(data):
        n=min(total,WINDOW)
        start=int(rng.integers(total-n+1))
        starts.append(start)
        out=cp.empty(n,dtype=cp.uint64)
        cp.cuda.Stream.null.synchronize()
        t=perf_counter()
        KERNEL(((n+255)//256,),(256,),(m,off,sizes,np.int32(len(opts)),np.uint64(start),
              np.int32(n),np.int32(side),out))
        cp.cuda.Stream.null.synchronize()
        times.append(perf_counter()-t)
        for i in (0,n//2,n-1):
            assert int(out[i])==cpu_hash(decode(opts,start+i),side)
        hashes.append(out)
    a,b=hashes
    t=perf_counter()
    order=cp.argsort(a); indexed=a[order]
    left=cp.searchsorted(indexed,b); right=cp.searchsorted(indexed,b,side='right')
    hits=cp.flatnonzero(right>left).get()
    times.append(perf_counter()-t)
    for i in hits:
        y=decode(data[1][0],starts[1]+int(i))
        for j in order[int(left[i]):int(right[i])].get():
            x=decode(data[0][0],starts[0]+int(j))
            if verify(x,y):
                save(x,y)
                return True
    return dict(full=[x[1] for x in data],tested=[len(a),len(b)],seconds=times,
                wall_seconds=perf_counter()-wall_start)


def lift_counts(c,h):
    facts=np.array([factorial(k) for k in range(h+1)],dtype=np.int64)
    return (factorial(h)//facts[c].prod(axis=2)).prod(axis=1)


def exhaust(pair):
    begin=perf_counter()
    sides=[prepare(pair[key],True) for key in ('a','b')]
    def batch(side,start,n):
        options,total,m,off,sizes=sides[side]
        out=cp.empty(n,dtype=cp.uint64)
        KERNEL(((n+255)//256,),(256,),(m,off,sizes,np.int32(len(options)),np.uint64(start),
              np.int32(n),np.int32(side),out))
        return out
    def chunks(n):
        for start in range(0,n,WINDOW):
            yield start,min(WINDOW,n-start)
    na,nb=[side[1] for side in sides]
    raw=cp.empty(na,dtype=cp.uint64)
    for start,n in chunks(na):
        raw[start:start+n]=batch(0,start,n)
    indexed=cp.sort(raw)
    matches=0
    for start,n in chunks(nb):
        b=batch(1,start,n)
        pos=cp.minimum(cp.searchsorted(indexed,b),na-1)
        for i in cp.flatnonzero(indexed[pos]==b).get():
            y=decode(sides[1][0],start+int(i))
            for j in cp.flatnonzero(raw==b[i]).get():
                matches+=1
                x=decode(sides[0][0],int(j))
                if verify(x,y):
                    save(x,y)
                    return dict(witness=True,seconds=perf_counter()-begin)
    return dict(representatives=[na,nb],fingerprint_matches=matches,witness=False,seconds=perf_counter()-begin)


def benchmark(d):
    h=35//d
    rng=cp.random.RandomState(3500+d)
    sample_rng=np.random.default_rng(3500+d)
    t=perf_counter()
    a,pa=pool(d,rng); b,pb=pool(d,rng)
    target=np.array([70+22*(h-1)]+[22*h,24*h]*(d//2),dtype=np.int16)
    ak,bk=keys(pa),keys(target-pb)
    order=np.argsort(ak); indexed=ak[order]
    left=np.searchsorted(indexed,bk); right=np.searchsorted(indexed,bk,side='right')
    cumulative=np.cumsum(right-left)
    count=int(cumulative[-1])
    result=dict(columns=d,height=h,pool_per_side=POOL,compatible=count,generation_join_seconds=perf_counter()-t,lifts=[])
    print({k:v for k,v in result.items() if k!='lifts'},flush=True)
    if count:
        ac,bc=lift_counts(a,h),lift_counts(b,h)
        # Order each equal-profile group by lift cost. Only the cheapest A
        # in each group can minimize total cost for a fixed B.
        cheapest=np.lexsort((ac,ak))
        js=np.flatnonzero(right>left)
        costs=bc[js]+ac[cheapest[left[js]]]
        j=js[costs.argmin()]; i=cheapest[left[j]]
        assert np.array_equal(pa[i]+pb[j],target)
        result['cheapest']=dict(full=[int(ac[i]),int(bc[j])],a=a[i].tolist(),b=b[j].tolist())
    for k in sample_rng.choice(count,min(count,SAMPLES),replace=False):
        j=int(np.searchsorted(cumulative,k,side='right'))
        i=order[left[j]+k-(cumulative[j-1] if j else 0)]
        assert np.array_equal(pa[i]+pb[j],target)
        measured=lift(a[i],b[j],sample_rng)
        if measured is True:
            result['witness']=True
            break
        result['lifts'].append(measured)
    return result


if __name__=='__main__':
    print(cp.cuda.runtime.getDeviceProperties(0)['name'],flush=True)
    KERNEL.compile()
    results=[]
    for d in (5,7):
        results.append(benchmark(d))
        Path('compression35-results.json').write_text(json.dumps(results,indent=2))
        if results[-1].get('witness'):
            break
    if len(results)==2 and not any(r.get('witness') for r in results):
        results[-1]['exhaustive']=exhaust(results[-1]['cheapest'])
        print(results[-1]['exhaustive'],flush=True)
        Path('compression35-results.json').write_text(json.dumps(results,indent=2))

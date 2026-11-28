// Enumerate mixed-radix ranks of 19 columns with prescribed multiplicities.
// The single translation representative for the first symbol's support is
// imposed by the host's mask table. Every other column position is free.
typedef unsigned long long U64;
constexpr unsigned P=1824000001;
__device__ unsigned deposit(unsigned x,unsigned free){
    unsigned out=0;
    while(x){unsigned low=free&-free;if(x&1)out|=low;x>>=1;free^=low;}
    return out;
}
__device__ unsigned subtotal(const unsigned* sums,unsigned mask){
    return (sums[mask&127]+(U64)sums[128+((mask>>7)&127)]+sums[256+(mask>>14)])%P;
}
extern "C" __global__ void generate(U64 start,int count,const unsigned* table,
    const int* order,const int* offsets,const int* radices,const unsigned* sums,
    int mate,U64* keys){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count)return;
    U64 rank=start+i;
    unsigned masks[6]={}, free=(1u<<19)-1;
    for(int j=0;j<5 && order[j+1]>=0;++j){
        unsigned digit=rank%radices[j];rank/=radices[j];
        unsigned m=table[offsets[j]+digit];
        if(j) m=deposit(m,free);
        masks[order[j]]=m;free^=m;
    }
    int last=0;while(last<5 && order[last+1]>=0)++last;
    masks[order[last]]=free;
    U64 key=0;
    for(int f=0;f<2;++f){
        unsigned values[2];
        for(int sign=0;sign<2;++sign){
            U64 accum=0;
            for(int c=0;c<6;++c) if(masks[c])
                accum+=subtotal(sums+(((2*f+sign)*6+c)*384),masks[c]);
            values[sign]=accum%P;
        }
        unsigned power=((U64)values[0]*values[1])%P;
        unsigned value=mate?(P+78-power)%P:power;
        key=(key<<32)|value;
    }
    keys[i]=key;
}

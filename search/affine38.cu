// Profile and rigorous positive-semidefinite sieve for the fixed-content search.
typedef unsigned long long U64;
constexpr unsigned FULL=(1u<<19)-1;
__device__ unsigned rotate19(unsigned m,int s){return ((m>>s)|(m<<(19-s)))&FULL;}
__device__ unsigned deposit(unsigned x,unsigned free){
    unsigned out=0;
    while(x){unsigned bit=free&-free;if(x&1)out|=bit;x>>=1;free^=bit;}
    return out;
}
extern "C" __global__ void affine(U64 start,int count,const unsigned* first,
    const unsigned* second,int prefixes,const unsigned* table,const int* order,
    const int* offsets,const int* radices,int d,const int* probe,int mate,
    U64* keys,unsigned char* keep) {
    int idx=blockIdx.x*blockDim.x+threadIdx.x;
    if(idx>=count)return;
    U64 rank=start+idx;
    int digit=rank%prefixes;rank/=prefixes;
    unsigned m[6]={};
    m[order[0]]=first[digit];m[order[1]]=second[digit];
    unsigned free=FULL^(first[digit]|second[digit]);
    int j=2;
    for(;j<5 && order[j+1]>=0;++j){
        unsigned part=table[offsets[j]+rank%radices[j]];rank/=radices[j];
        m[order[j]]=deposit(part,free);free^=m[order[j]];
    }
    if(j<6 && order[j]>=0)m[order[j]]=free;
    unsigned present[3],twice[3];
    for(int c=0;c<3;++c){twice[c]=m[c];present[c]=m[c]|m[3+(c+1)%3]|m[3+(c+2)%3];}
    int r[9],v[9],numbers[19];
    for(int s=1;s<=9;++s){
        int eq=0,fw=0;
        for(int c=0;c<3;++c){
            unsigned p=rotate19(present[c],s),t=rotate19(twice[c],s);
            int b=(c+1)%3;
            eq+=__popc(p&present[c])+__popc(p&twice[c])+__popc(t&present[c])+__popc(t&twice[c]);
            fw+=__popc(p&present[b])+__popc(p&twice[b])+__popc(t&present[b])+__popc(t&twice[b]);
        }
        int rev=76-fw-eq;
        if(eq>48 || fw>52 || rev>52){keep[idx]=0;return;}
        r[s-1]=3*eq-76;v[s-1]=fw-rev;
        numbers[s]=mate?(48-eq)*128+52-fw:eq*128+fw;
        numbers[19-s]=mate?(48-eq)*128+52-rev:eq*128+rev;
    }
    // G_A + G_B = 78I - 4J, hence x* G_A x <= 78 x* x for any probe.
    // All entries, including the probe autocorrelations, are exact integers.
    for(int k=1;k<=18;++k) {
        int total=0;
        for(int s=1;s<=9;++s){
            int h=(s*k)%19;
            total+=r[s-1]*probe[h]+3*v[s-1]*probe[19+h];
        }
        if(total>(78-19-3*d)*probe[0]){keep[idx]=0;return;}
    }
    // Multiplication by 2 is a cyclic generator of the 18 nonzero lags.
    // The lexicographically least rotation is the same for all decimations.
    int a[36],s=1;
    for(int k=0;k<18;++k){a[k]=a[18+k]=numbers[s];s=s*2%19;}
    int x=0,y=1,k=0;
    while(x<18 && y<18 && k<18){
        if(a[x+k]==a[y+k]){++k;continue;}
        if(a[x+k]>a[y+k]){x+=k+1;if(x==y)++x;}
        else{y+=k+1;if(x==y)++y;}
        k=0;
    }
    int offset=x<y?x:y;
    U64 key=0;
    for(int t=0;t<18;++t)key=key*1000000007ULL+(unsigned)a[offset+t];
    keys[idx]=key;keep[idx]=1;
}

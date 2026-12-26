// pg3.cpp: one pass over primes for Erdos #218 (rises/ties/falls), #233 (squared gaps), #238 (runs of large gaps), #141 (CPAP-k).
// Usage: ./pg3 CHUNK K0 K1 OUTDIR   chunk k covers [k*CHUNK,(k+1)*CHUNK); existing chunk files are skipped.
#include <primesieve.hpp>
#include <immintrin.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <string>
#include <cstring>
#include <algorithm>
#include <vector>
#include <sys/stat.h>
#include <unistd.h>
typedef uint64_t u64;
static const int ND=16; static const int Ds[ND]={2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100};
static const int NSUB=1000, HMAX=2048;
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage: pg3 CHUNK K0 K1 OUTDIR\n");return 1;}
  u64 CH=strtoull(argv[1],0,10); long K0=atol(argv[2]),K1=atol(argv[3]); std::string od=argv[4];
  mkdir(od.c_str(),0755);
  #pragma omp parallel for schedule(dynamic,1)
  for(long k=K0;k<K1;k++){
    char fn[512],tmp[512],fn2[512],fn3[512]; snprintf(fn,512,"%s/c%06ld.txt",od.c_str(),k); snprintf(tmp,512,"%s/c%06ld.tmp",od.c_str(),k);
    snprintf(fn2,512,"%s/t%06ld.txt",od.c_str(),k); snprintf(fn3,512,"%s/w%06ld.txt",od.c_str(),k);
    struct stat st; if(stat(fn,&st)==0 || access((od+"/STOP").c_str(),F_OK)==0) continue;
    u64 a=k*CH,b=a+CH,sub=CH/NSUB;
    std::vector<u64> scnt(NSUB,0),ss2(NSUB,0),th(HMAX,0);
    static const int BUF=8192;
    std::vector<u64> Pv(BUF+2048+8,0); u64*P=Pv.data()+2; 
    std::vector<uint32_t> Gv(BUF+2048+80,0); uint32_t*g=Gv.data()+8;
    std::vector<uint32_t> hv(4*HMAX,0); uint32_t*h=hv.data();
    std::vector<std::pair<u64,u64>> rec[ND],six;
    u64 cur[ND],best[ND],pre[ND],sp[ND],bad[ND]; bool seen[ND];
    u64 G=0,E=0,L=0,maxh=0,maxp=0,win[12]={0},prv[12]={0};
    std::vector<u64> firstP,lastP;
    primesieve::iterator it(a,b);
    u64 cnt=0; int n=0; bool done=false; int s=0; u64 send=a+sub; u64 lastp=0;
    while(!done){
      // fill buffer
      while(n<BUF){
        it.generate_next_primes();
        size_t m=it.size_; const u64*src=it.primes_;
        if(src[m-1]>=b){ while(m && src[m-1]>=b) m--; done=true; }
        memcpy(P+n,src,m*8); n+=m; if(done) break;
      }
      int use= done? n : (n&~63);
      if(!use) break;
      // gaps
      for(int i=0;i<use;i++) g[i]=(uint32_t)(P[i]-P[i-1]);
      if(cnt==0){ g[0]=0; firstP.assign(P,P+(use<12?use:12)); for(int d=0;d<ND;d++){cur[d]=0;best[d]=0;pre[d]=0;sp[d]=P[0];bad[d]=0;seen[d]=false;} }
      // histogram of gaps
      { int i=(cnt==0)?1:0; for(;i+4<=use;i+=4){ h[g[i]&(HMAX-1)]++; h[HMAX+(g[i+1]&(HMAX-1))]++; h[2*HMAX+(g[i+2]&(HMAX-1))]++; h[3*HMAX+(g[i+3]&(HMAX-1))]++; } for(;i<use;i++) h[g[i]&(HMAX-1)]++; }
      // sub-blocks
      { int i=0; while(i<use){ while(P[i]>=send){s++;send+=sub;} int j;
            if(P[use-1]<send) j=use; else j=std::lower_bound(P+i,P+use,send)-P;
            u64 q=0; for(int t=i;t<j;t++) q+=(u64)g[t]*g[t]; scnt[s]+=j-i; ss2[s]+=q; i=j; } }
      // words of 64
      for(int w=0;w<use;w+=64){
        int len=use-w<64?use-w:64; u64 valid= len==64?~0ULL:((1ULL<<len)-1);
        u64 idx=cnt+w;
        __m512i x0=_mm512_loadu_si512(g+w),x1=_mm512_loadu_si512(g+w+16),x2=_mm512_loadu_si512(g+w+32),x3=_mm512_loadu_si512(g+w+48);
        #define M4(OP,A0,A1,A2,A3,B0,B1,B2,B3) ((u64)OP(A0,B0)|((u64)OP(A1,B1)<<16)|((u64)OP(A2,B2)<<32)|((u64)OP(A3,B3)<<48))
        __m512i y0=_mm512_loadu_si512(g+w-1),y1=_mm512_loadu_si512(g+w+15),y2=_mm512_loadu_si512(g+w+31),y3=_mm512_loadu_si512(g+w+47);
        u64 cmpv=valid; if(idx==0) cmpv&=~3ULL; else if(idx==1) cmpv&=~1ULL;
        u64 gt=M4(_mm512_cmpgt_epu32_mask,x0,x1,x2,x3,y0,y1,y2,y3)&cmpv;
        u64 e1=M4(_mm512_cmpeq_epu32_mask,x0,x1,x2,x3,y0,y1,y2,y3)&cmpv;
        u64 ne=__builtin_popcountll(e1), ng=__builtin_popcountll(gt);
        G+=ng; E+=ne; L+=__builtin_popcountll(cmpv)-ng-ne;
        { u64 e[12]; e[1]=e1; win[3]+=ne;
          for(int j=2;j<=9;j++){ e[j]=e[j-1]&((e[j-1]<<1)|(prv[j-1]>>63)); if(j<=9) win[j+2]+=__builtin_popcountll(e[j]); }
          for(int j=1;j<=9;j++) prv[j]=e[j];
          for(u64 t=e[4];t;t&=t-1){int i=w+__builtin_ctzll(t); six.push_back({P[i]-5ULL*g[i],g[i]});}
          for(u64 t=e1;t;t&=t-1){int i=w+__builtin_ctzll(t); u64 v=g[i]; th[v<HMAX?v:HMAX-1]++; if(v>maxh){maxh=v;maxp=P[i]-2*v;}} }
        u64 dv=valid; if(idx==0) dv&=~1ULL;
        for(int d=0;d<ND;d++){
          __m512i D=_mm512_set1_epi32(Ds[d]);
          #define GT(A,B) _mm512_cmpgt_epu32_mask(A,B)
          u64 ones=M4(GT,x0,x1,x2,x3,D,D,D,D);
          u64 z=~ones&dv;
          if(!z){ cur[d]+= __builtin_popcountll(dv) + (idx==0); continue; }
          bad[d]+=__builtin_popcountll(z);
          int t0=__builtin_ctzll(z); int tl=63-__builtin_clzll(z);
          u64 l0=cur[d]+t0;
          if(!seen[d]){seen[d]=true;pre[d]=l0;} else if(l0>best[d]){best[d]=l0; rec[d].push_back({sp[d],l0});}
          u64 rest=z&(z-1);
          if(rest){
            bool scan=best[d]<4;
            if(!scan && best[d]<63){ u64 y=ones; int have=1, need=(int)best[d]; while(have<need){int sh=have<need-have?have:need-have; y&=y>>sh; have+=sh;} scan=y!=0; }
            if(scan){ int prevz=t0; for(u64 t=rest;t;t&=t-1){int q=__builtin_ctzll(t); u64 l=q-prevz; if(l>best[d]){best[d]=l; rec[d].push_back({P[w+prevz],l});} prevz=q;} }
          }
          cur[d]=len-tl; sp[d]=P[w+tl];
        }
      }
      cnt+=use; lastp=P[use-1];
      lastP.insert(lastP.end(),P+(use<12?0:use-12),P+use); if(lastP.size()>12) lastP.erase(lastP.begin(),lastP.end()-12);
      P[-2]=P[use-2]; P[-1]=P[use-1];
      for(int j=1;j<=8;j++) g[-j]=g[use-j];
      memmove(P,P+use,(n-use)*8); n-=use;
    }
    u64 first=firstP[0],f2=firstP[1],q2=lastP[lastP.size()-2];
    FILE*f=fopen((std::string(fn2)+".tmp").c_str(),"w");
    fprintf(f,"K %ld %lu %lu %lu %lu %lu %lu %lu\n",k,a,b,cnt,first,f2,q2,lastp);
    fprintf(f,"C %lu %lu %lu %lu %lu\n",G,E,L,maxh,maxp);
    for(int j=0;j<HMAX;j++) if(th[j]) fprintf(f,"T %d %lu\n",j,th[j]);
    fprintf(f,"E\n"); fclose(f); rename((std::string(fn2)+".tmp").c_str(),fn2);
    f=fopen((std::string(fn3)+".tmp").c_str(),"w");
    fprintf(f,"K %ld %lu %lu %lu\nF",k,a,b,cnt); for(u64 v:firstP) fprintf(f," %lu",v); fprintf(f,"\nL"); for(u64 v:lastP) fprintf(f," %lu",v); fprintf(f,"\n");
    for(int j=3;j<12;j++) if(win[j]) fprintf(f,"W %d %lu\n",j,win[j]);
    for(auto&x:six) fprintf(f,"X %lu %lu\n",x.first,x.second);
    fprintf(f,"E\n"); fclose(f); rename((std::string(fn3)+".tmp").c_str(),fn3);
    f=fopen(tmp,"w");
    fprintf(f,"K %ld %lu %lu %lu %lu %lu\n",k,a,b,cnt,first,lastp);
    for(int j=0;j<NSUB;j++) fprintf(f,"S %d %lu %lu\n",j,scnt[j],ss2[j]);
    for(int j=0;j<HMAX;j++){u64 v=(u64)h[j]+h[HMAX+j]+h[2*HMAX+j]+h[3*HMAX+j]; if(v) fprintf(f,"H %d %lu\n",j,v);}
    for(int d=0;d<ND;d++){
      u64 suf=cur[d]+0;
      fprintf(f,"F %d %d %lu %lu %lu %lu %zu\n",Ds[d],(int)seen[d],seen[d]?pre[d]:0,suf,sp[d],bad[d],rec[d].size());
      for(auto&r:rec[d]) fprintf(f,"R %d %lu %lu\n",Ds[d],r.first,r.second);
    }
    fprintf(f,"E\n"); fclose(f); rename(tmp,fn);
  }
}

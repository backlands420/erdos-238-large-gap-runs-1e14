// independent mod-30 segmented sieve; emits c######.txt and t######.txt for chunks given on the command line
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
typedef uint64_t u64; typedef uint8_t u8;
static const u64 CH=10000000000ULL; static const int RES[8]={1,7,11,13,17,19,23,29};
static const int Ds[16]={2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100};
static std::vector<uint32_t> base;
struct Acc{
  u64 a,cnt=0,p1=0,p0=0,f1=0,f2=0,pg=0,G=0,E=0,L=0,maxh=0,maxp=0;
  u64 scnt[1000]={0},ss2[1000]={0},H[2048]={0},T[2048]={0};
  u64 st[16],sp[16],pre[16]={0},best[16]={0},bad[16]={0}; bool seen[16]={0};
  std::vector<std::pair<u64,u64>> rec[16]; int lo[2048];
  Acc(u64 a_):a(a_){ for(int g=0;g<2048;g++){int i=0; while(i<16&&Ds[i]<g) i++; lo[g]=i;} }
  inline void add(u64 p){
    u64 s=(p-a)/(CH/1000); scnt[s]++;
    if(cnt==0){ f1=p; for(int d=0;d<16;d++){st[d]=0; sp[d]=p;} }
    else{
      u64 g=p-p1; if(g>=2048){fprintf(stderr,"gap overflow\n");exit(2);}
      ss2[s]+=g*g; H[g]++;
      if(cnt==1) f2=p;
      else{ if(g>pg) G++; else if(g<pg) L++; else{ E++; T[g]++; if(g>maxh){maxh=g;maxp=p0;} } }
      for(int d=lo[g];d<16;d++){
        u64 len=cnt-st[d]; bad[d]++;
        if(!seen[d]){seen[d]=true;pre[d]=len;} else if(len>best[d]){best[d]=len; rec[d].push_back({sp[d],len});}
        st[d]=cnt; sp[d]=p;
      }
      pg=g;
    }
    p0=p1; p1=p; cnt++;
  }
};
static void run(long k,const char*od){
  u64 a=k*CH,b=a+CH;
  Acc*A=new Acc(a);
  const u64 SEG=1<<20; // bytes, 30 numbers each
  u64 lowbyte=a/30, endbyte=(b+29)/30;
  int inv[30]; for(int i=0;i<8;i++) inv[RES[i]]=i;
  size_t np=base.size();
  std::vector<uint32_t> off(np*8); std::vector<u8> msk(np*8);
  u64 lowv=lowbyte*30; size_t used=0;
  u64 top=endbyte*30;
  for(size_t i=0;i<np;i++){
    u64 p=base[i]; if(p*p>=top) break; used=i+1;
    u64 mmin=std::max<u64>(p,(lowv+p-1)/p);
    for(int j=0;j<8;j++){
      u64 m=mmin-(mmin%30)+RES[j]; if(m<mmin) m+=30;
      u64 v=p*m; u64 byte=v/30-lowbyte;   // fits: < p*31/30+SEG
      off[i*8+j]=(uint32_t)byte; msk[i*8+j]=(u8)~(1u<<inv[v%30]);
    }
  }
  std::vector<u64> buf(SEG/8+2);
  u8*s=(u8*)buf.data();
  if(k==0){ A->add(2); A->add(3); A->add(5); }
  for(u64 lb=lowbyte;lb<endbyte;lb+=SEG){
    u64 n=std::min(SEG,endbyte-lb);
    memset(s,0xff,n); memset(s+n,0,16);
    if(lb==0) s[0]&=(u8)~1; // 1 is not prime
    for(size_t i=0;i<used;i++){
      uint32_t p=base[i]; uint32_t*o=&off[i*8]; const u8*mk=&msk[i*8];
      for(int j=0;j<8;j++){ u64 x=o[j]; u8 m=mk[j]; for(;x<n;x+=p) s[x]&=m; o[j]=(uint32_t)(x-n); }
    }
    for(u64 w=0;w*8<n;w++){
      u64 bits=buf[w];
      while(bits){ int t=__builtin_ctzll(bits); bits&=bits-1;
        u64 v=(lb+w*8+(t>>3))*30+RES[t&7];
        if(v<a) continue; if(v>=b) break;
        A->add(v); }
    }
  }
  char fn[512]; snprintf(fn,512,"%s/c%06ld.txt",od,k); FILE*f=fopen(fn,"w");
  fprintf(f,"K %ld %lu %lu %lu %lu %lu\n",k,a,b,A->cnt,A->f1,A->p1);
  for(int j=0;j<1000;j++) fprintf(f,"S %d %lu %lu\n",j,A->scnt[j],A->ss2[j]);
  for(int j=0;j<2048;j++) if(A->H[j]) fprintf(f,"H %d %lu\n",j,A->H[j]);
  for(int d=0;d<16;d++){
    fprintf(f,"F %d %d %lu %lu %lu %lu %zu\n",Ds[d],(int)A->seen[d],A->pre[d],A->cnt-A->st[d],A->sp[d],A->bad[d],A->rec[d].size());
    for(auto&r:A->rec[d]) fprintf(f,"R %d %lu %lu\n",Ds[d],r.first,r.second);
  }
  fprintf(f,"E\n"); fclose(f);
  snprintf(fn,512,"%s/t%06ld.txt",od,k); f=fopen(fn,"w");
  fprintf(f,"K %ld %lu %lu %lu %lu %lu %lu %lu\n",k,a,b,A->cnt,A->f1,A->f2,A->p0,A->p1);
  fprintf(f,"C %lu %lu %lu %lu %lu\n",A->G,A->E,A->L,A->maxh,A->maxp);
  for(int j=0;j<2048;j++) if(A->T[j]) fprintf(f,"T %d %lu\n",j,A->T[j]);
  fprintf(f,"E\n"); fclose(f);
  fprintf(stderr,"done %ld\n",k); delete A;
}
int main(int argc,char**argv){
  const int M=10100000; std::vector<bool> c(M,0);
  for(int i=2;i<M;i++) if(!c[i]){ if(i>=7) base.push_back(i); for(long j=(long)i*i;j<M;j+=i) c[j]=1; }
  std::vector<long> ks; for(int i=2;i<argc;i++) ks.push_back(atol(argv[i]));
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t i=0;i<ks.size();i++) run(ks[i],argv[1]);
}

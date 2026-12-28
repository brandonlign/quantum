// Randomized local search (simulated annealing with restarts) for pure [[17,5,5]] codes
// invariant under the order-three map s described below.
// s cycles qubits in {0,1,2},...,{12,13,14} and replaces X by Z, Z by Y, Y by X on qubits 15, 16.
// Bits 0..16 hold X and bits 17..33 hold Z.
// Usage: search17 seed [max_candidates]
// Stops at the first code found.  Each restart runs L steps at temperature T.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <chrono>
#include <random>
typedef uint64_t u64;
static const int N=17; static const u64 M=(1ull<<N)-1, V=(1ull<<34)-1, T1=0x1249, T3=0x4924, TR=0x7fff;
static inline u64 rot(u64 x){ return ((x<<1)&TR&~T1)|((x&T3)>>2); }
static inline u64 s(u64 v){ u64 x=v&M,z=v>>N,X=x>>15,Z=z>>15; return (rot(x&TR)|(Z<<15))|((rot(z&TR)|((X^Z)<<15))<<N); }
static inline int br(u64 u,u64 v){ return __builtin_parityll(((u&M)&(v>>N))^((u>>N)&(v&M))); }
// pairs of errors of weight at most two that share a syndrome (stops once above lim)
static int cost(const u64*R,int lim){
  static uint32_t st[4096]; static uint16_t ct[4096]; static uint32_t t=0; ++t;
  int S[17][3],c=0; for(int i=0;i<N;i++){int x=0,z=0; for(int j=0;j<12;j++){x|=(int)((R[j]>>(i+N))&1)<<j; z|=(int)((R[j]>>i)&1)<<j;} S[i][0]=x;S[i][1]=z;S[i][2]=x^z;}
  auto hit=[&](int y){ if(st[y]!=t){st[y]=t;ct[y]=0;} c+=ct[y]++; };
  hit(0); for(int i=0;i<N;i++)for(int p=0;p<3;p++)hit(S[i][p]);
  for(int i=1;i<N;i++){ for(int j=0;j<i;j++)for(int p=0;p<3;p++)for(int q=0;q<3;q++)hit(S[i][p]^S[j][q]); if(c>lim)return c; }
  return c; }
int main(int argc,char**v){
  u64 seed=argc>1?strtoull(v[1],0,10):1, maxn=argc>2?strtoull(v[2],0,10):50000000; const double T=6; const u64 L=1000000;
  std::mt19937_64 g(seed); auto t0=std::chrono::steady_clock::now();
  auto sec=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();};
  u64 n=0,rs=0; int hits=0,best=1<<30;
  while(!hits && n<maxn){
    int a=2*(g()%3), b=(12-a)/2; rs++; u64 R[12]; // R[0..2b) = pairs w,s(w); R[2b..12) = fixed words
    // simple invariant starting code of type (a,b), then a long random walk
    { u64 C[34]; int m=34,r=0; for(int i=0;i<34;i++)C[i]=1ull<<i;
      auto draw=[&]{u64 k=g(),w=0; for(int i=0;i<m;i++) w^=C[i]&-((k>>i)&1); return w;};
      auto dep=[&](u64 u){ u64 B[13]; int k=0; for(int i=0;i<r;i++)B[k++]=R[i]; B[k++]=u; for(int i=0;i<k;i++){ if(!B[i])return true; u64 h=B[i]&-B[i]; for(int j=i+1;j<k;j++) if(B[j]&h)B[j]^=B[i]; } return false; };
      auto add=[&](u64 u){ int p=-1; for(int i=0;i<m;i++) if(br(C[i],u)){ if(p<0)p=i; else C[i]^=C[p]; } C[p]=C[--m]; R[r++]=u; };
      for(int i=0;i<b;){ u64 w=draw(); w^=s(w); if(br(w,s(w))||dep(w))continue; u64 w2=s(w); add(w); add(w2); i++; }
      for(int i=0;i<a;){ u64 w=draw(); w^=s(w)^s(s(w)); if(dep(w))continue; add(w); i++; } }
    int c=cost(R,1<<30);
    for(u64 k=0;k<L && n<maxn;k++){
      u64 Q[12]; for(int i=0;i<12;i++)Q[i]=R[i]; u64 w=g()&V;
      if(a && (int)(g()%6)<a/2){ // replace one fixed word
        w^=s(w)^s(s(w)); int p=-1; for(int i=2*b;i<12;i++) if(br(Q[i],w)){ if(p<0)p=i; else Q[i]^=Q[p]; } if(p<0)continue; Q[p]=w;
      } else { // replace one pair
        w^=s(w); u64 w2=s(w); if(!w||br(w,w2))continue; int p=-1,h[3]; u64 e[3];
        for(int i=0;i<2*b;i+=2){ int x=br(Q[i],w)|br(Q[i],w2)<<1; if(!x)continue;
          if(p<0){ p=i; e[0]=Q[i];e[1]=Q[i+1];e[2]=e[0]^e[1]; for(int q=0;q<3;q++)h[q]=br(e[q],w)|br(e[q],w2)<<1; }
          else for(int q=0;q<3;q++) if(h[q]==x){ Q[i]^=e[q]; Q[i+1]=s(Q[i]); break; } }
        if(p<0)continue; Q[p]=w;Q[p+1]=w2; }
      double u=((g()>>11)+1)*0x1p-53; int lim=c+(int)floor(-T*log(u)); int d=cost(Q,lim); n++;
      if(d<=lim){ c=d; for(int i=0;i<12;i++)R[i]=Q[i]; if(c<best)best=c;
        if(!c){ hits++; printf("HIT cand=%llu restart=%llu a=%d t=%.2f :",(unsigned long long)n,(unsigned long long)rs,a,sec()); for(int j=0;j<12;j++)printf(" %llu",(unsigned long long)R[j]); puts(""); fflush(stdout); break; } }
    } }
  printf("DONE seed=%llu T=%g L=%llu candidates=%llu restarts=%llu hits=%d best=%d seconds=%.2f\n",(unsigned long long)seed,T,(unsigned long long)L,(unsigned long long)n,(unsigned long long)rs,hits,best,sec());
}

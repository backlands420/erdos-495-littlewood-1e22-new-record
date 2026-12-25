/* Erdos #495 for (sqrt2, sqrt3), n up to ~1e24 (unsigned 128-bit n).
   Lists candidates n in (n0, N] with A_2(n)*A_3(n) < c*n, A_d(n)=|d n^2 - m_d(n)^2|, m_d nearest integer to n sqrt d.
   One of A_2, A_3 is <= K = floor(sqrt(cN))+1. For d in {2,3}: every z = x + y sqrt d (x,y>0) with |x^2-dy^2| = a <= K
   is z0 * eps^k with z0 in the window [sqrt a, eps sqrt a) (eps = 3+2sqrt2 resp. 2+sqrt3, norm +1), k >= 0, as long as z >= sqrt a.
   Seeds: all (x,y), y <= Y=(eps+1)sqrt(K)/(2 sqrt d), with |x^2-dy^2| <= K and z in a slightly widened window (dups removed later).
   Along the orbit a = |x^2-dy^2| is invariant. For the other radicand e, ||n sqrt e|| is computed as the fractional part of
   n * frac(sqrt e) with frac(sqrt e) stored to 192 bits (error < n*2^-192 + 2^-64). Filter: ||n sqrt e|| < c(1+1e-6)/(2 sqrt(e) a)
   (A_e(n) ~ 2 n sqrt(e) ||n sqrt e||). Candidates are printed as "n d x a" and checked exactly afterwards (check495c.py).
   Also requires x to be the nearest integer to y sqrt d, i.e. x + y sqrt d > 2a. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef unsigned __int128 u128; typedef __int128 i128; typedef uint64_t u64;
/* frac(sqrt2), frac(sqrt3) as 3 limbs of 64 bits, most significant first (filled in main from a decimal-free exact routine) */
static u64 FR[4][3];
static void fracsqrt(int e, u64 out[3]){ /* floor(sqrt(e) * 2^192) - floor(sqrt e)*2^192 via bitwise integer sqrt of e*2^384 */
  /* compute bit by bit: r = floor(sqrt(e) * 2^192); r has 194 bits. Use 4 limbs big int arithmetic (simple, runs once). */
  u64 r[4]={0,0,0,0}; /* little endian limbs, r < 2^256 */
  /* test bit from high to low: (r | bit)^2 <= e*2^384 */
  for(int b=193;b>=0;b--){ u64 t[4]; memcpy(t,r,sizeof t); t[b/64]|=1ULL<<(b%64);
    /* square t (4 limbs) -> 8 limbs */
    u64 sq[8]={0}; for(int i=0;i<4;i++){ u128 carry=0; for(int j=0;j<4;j++){ u128 cur=(u128)t[i]*t[j]+sq[i+j]+carry; sq[i+j]=(u64)cur; carry=cur>>64; } int k=i+4; while(carry){ u128 cur=(u128)sq[k]+carry; sq[k]=(u64)cur; carry=cur>>64; k++; } }
    /* e*2^384 = limb 6 holds e */
    u64 tg[8]={0,0,0,0,0,0,(u64)e,0}; int le=1; for(int k=7;k>=0;k--){ if(sq[k]!=tg[k]){ le = sq[k]<tg[k]; break; } }
    if(le) memcpy(r,t,sizeof r); }
  out[0]=r[2]; out[1]=r[1]; out[2]=r[0]; /* drop integer part (r[3] low bits = floor sqrt e) */ }
/* top 64 bits of frac(n * F) where F = 0.F0F1F2 (192 bits), n < 2^128 */
static inline u64 fracmul(u128 n, const u64 F[3]){
  u64 nl=(u64)n, nh=(u64)(n>>64);
  /* fraction bits of n*F: position weights: F0 at 2^-64, F1 at 2^-128, F2 at 2^-192. Keep sum mod 1 to 64 bits (+ carries from below). */
  u128 p0l=(u128)nl*F[0], p0h=(u128)nh*F[0];      /* nl*F0 * 2^-64: low 64 bits of p0l are fraction; nh*F0: entirely integer (weight 2^0) */
  u128 p1l=(u128)nl*F[1], p1h=(u128)nh*F[1];      /* weight 2^-128 and 2^-64 */
  u128 p2l=(u128)nl*F[2], p2h=(u128)nh*F[2];      /* weight 2^-192 and 2^-128 */
  (void)p0h;
  /* accumulate in units of 2^-128 (two-limb fraction: hi limb = 2^-64 .. 2^-1 bits? ) -> build 128-bit fraction acc = frac * 2^128 */
  u128 acc = ((u128)(u64)p0l)<<64;                 /* nl*F0*2^-64: fraction part = low 64 bits, shifted */
  acc += p1l;                                      /* nl*F1*2^-128: all 128 bits are fraction */
  acc += ((u128)(u64)p1h)<<64;                     /* nh*F1*2^-64: low 64 bits fraction */
  acc += p2h;                                      /* nh*F2*2^-128 */
  acc += (p2l>>64);                                /* nl*F2*2^-192 -> high 64 bits at 2^-128 */
  return (u64)(acc>>64);
}
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: e495c N n0 c\n");return 1;}
  long double Nl=strtold(argv[1],0), n0l=strtold(argv[2],0), c=strtold(argv[3],0);
  u128 N=(u128)Nl, n0=(u128)n0l; /* N given as e.g. 1e22: exact for powers of ten up to 1e27 in long double? check printed */
  fracsqrt(2,FR[2]); fracsqrt(3,FR[3]);
  u64 K=(u64)floorl(sqrtl(c*Nl))+1;
  fprintf(stderr,"N=%.0Lf n0=%.0Lf K=%llu Fs2=%016llx Fs3=%016llx\n",(long double)N,(long double)n0,(unsigned long long)K,(unsigned long long)FR[2][0],(unsigned long long)FR[3][0]);
  unsigned long long seeds=0,points=0,cands=0;
  for(int d=2; d<=3; d++){
    int e=5-d; long double sd=sqrtl((long double)d), se=sqrtl((long double)e), eps = d==2? 3+2*sqrtl(2.0L) : 2+sqrtl(3.0L);
    long double thrc = c*(1+1e-6L)/(2*se) * 18446744073709551616.0L; /* threshold in units of 2^-64, divided by a later */
    u64 Y=(u64)((eps+1)*sqrtl((long double)K)/(2*sd))+2;
    #pragma omp parallel for schedule(dynamic,16) reduction(+:seeds,points,cands)
    for(u64 y=1; y<=Y; y++){
      u128 dy2=(u128)d*y*y; u64 xlo = dy2>K? (u64)sqrtl((long double)(dy2-K)) : 1; if(xlo<1) xlo=1; if(xlo>2) xlo-=2; else xlo=1;
      u64 xhi=(u64)sqrtl((long double)(dy2+K))+2;
      for(u64 x=xlo; x<=xhi; x++){
        u128 x2=(u128)x*x; u64 a; if(x2>=dy2){ u128 t=x2-dy2; if(t>K) continue; a=(u64)t; } else { u128 t=dy2-x2; if(t>K) continue; a=(u64)t; }
        if(a==0) continue;
        long double z = x + y*sd, sa=sqrtl((long double)a);
        if(z < sa*(1-1e-12L) || z >= eps*sa*(1+1e-12L)) continue;
        seeds++;
        long double thr = thrc/(long double)a; u64 T = thr >= 18446744073709551615.0L ? ~0ULL : (u64)thr + 2;
        u128 X=x, Yv=y;
        for(int it=0; it<300 && Yv<=N; it++){
          if(Yv>n0){
            points++;
            /* nearest-integer condition: X + Yv sqrt d > 2a */
            int near = 1;
            if(Yv <= 2*(u128)a){ i128 r = (i128)2*a - (i128)X; if(r>0){ u128 lhs=(u128)d*Yv*Yv, rhs=(u128)r*r; near = lhs > rhs; } }
            if(near){
              u64 f = fracmul(Yv, FR[e]); u64 dist = f < (1ULL<<63) ? f : (u64)(0-f);
              if(dist < T){ cands++;
                #pragma omp critical
                { char buf[64]; int k=63; buf[k]=0; u128 q=Yv; do{buf[--k]='0'+(int)(q%10); q/=10;}while(q);
                  char bx[64]; int kx=63; bx[kx]=0; q=X; do{bx[--kx]='0'+(int)(q%10); q/=10;}while(q);
                  printf("%s %d %s %llu\n", buf+k, d, bx+kx, (unsigned long long)a); }
              }
            }
          }
          u128 nx, ny; if(d==2){ nx=3*X+4*Yv; ny=2*X+3*Yv; } else { nx=2*X+3*Yv; ny=X+2*Yv; }
          X=nx; Yv=ny;
        }
      }
    }
  }
  fprintf(stderr,"seeds %llu points %llu candidates %llu\n",seeds,points,cands);
  return 0;
}

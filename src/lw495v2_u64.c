/* Erdos #495 (Littlewood) for (sqrt2, sqrt3): list every n in [n0, N] with A2(n)*A3(n) < c*n,
   where A_d(n) = |d n^2 - m_d(n)^2|, m_d(n) nearest integer to n*sqrt(d).
   Since min(A2,A3) <= sqrt(c N), every such n has A_d(n) <= K := floor(sqrt(c N)) for d=2 or d=3.
   All n with |x^2 - d n^2| <= K come from orbits of base solutions (x, y), |x| arbitrary, 0 <= y <= sqrt(K),
   under the unit eps_d (3+2sqrt2, 2+sqrt3): (Nagell's bound on fundamental solutions is below sqrt(K)).
   Output lines: n m2 A2 m3 A3 (duplicates possible; dedupe afterwards). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef __int128 i128; typedef unsigned long long ull;
static ull isqrt128(unsigned __int128 v){ ull r=(ull)sqrtl((long double)v); while((unsigned __int128)r*r>v) r--; while((unsigned __int128)(r+1)*(r+1)<=v) r++; return r;}
// nearest integer m to n*sqrt(d): r=isqrt(d n^2); m=r+1 iff 4 d n^2 > (2r+1)^2
static void near(ull n,int d,ull*m,ull*A){ unsigned __int128 s=(unsigned __int128)d*n*n; ull r=isqrt128(s);
  ull mm=(s>(unsigned __int128)r*r+r)?r+1:r; *m=mm; /* (2r+1)^2<4s <=> r^2+r<s, no overflow */
  unsigned __int128 q=(unsigned __int128)mm*mm; *A=(ull)(s>q? s-q : q-s); }
int main(int argc,char**argv){
  ull N=strtoull(argv[1],0,10), n0=strtoull(argv[2],0,10); long double c=strtold(argv[3],0);
  ull K=(ull)floorl(sqrtl(c*(long double)N))+1; fprintf(stderr,"N=%llu K=%llu\n",N,K);
  ull cnt=0,checked=0;
  for(int d=2;d<=3;d++){
    ull ymax=(ull)sqrtl((long double)K)+1;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:cnt,checked)
    for(ull y=0;y<=ymax;y++){
      // x with |x^2 - d y^2| <= K, x>=0 ; negatives handled by sign below
      unsigned __int128 dy2=(unsigned __int128)d*y*y;
      ull xlo = dy2>K? isqrt128(dy2-K):0; ull xhi=isqrt128(dy2+K)+1;
      for(ull x0=xlo;x0<=xhi;x0++){ i128 nr=(i128)x0*x0-(i128)dy2; if(nr>(i128)K||nr<-(i128)K) continue;
        for(int sg=1;sg>=-1;sg-=2){ if(sg<0&&x0==0) continue;
          i128 x=sg*(i128)x0, yy=y;
          for(int it=0;it<200;it++){
            if(yy>0 && (ull)yy>=n0 && (ull)yy<=N && x>0){ ull n=(ull)yy; checked++;
              ull Ad=(ull)(nr<0?-nr:nr); /* norm is invariant along the orbit (unit of norm +1) */ int ok=1;
              if(n<=K){ ull mm,AA; near(n,d,&mm,&AA); ok=(mm==(ull)x); }
              if(ok){ ull mo,Ao; near(n,5-d,&mo,&Ao);
                long double lhs=(long double)Ad*Ao; if(lhs < c*(long double)n){
                  if(d==2) printf("%llu %llu %llu %llu %llu\n",n,(ull)x,Ad,mo,Ao); else printf("%llu %llu %llu %llu %llu\n",n,mo,Ao,(ull)x,Ad); cnt++; } } }
            if(yy>(i128)N) break;
            i128 nx,ny; if(d==2){nx=3*x+4*yy; ny=2*x+3*yy;} else {nx=2*x+3*yy; ny=x+2*yy;}
            if(ny<0){nx=-nx;ny=-ny;} x=nx; yy=ny; if(yy>(i128)N && x>0) break; }
        } } } }
  fprintf(stderr,"checked %llu survivors %llu\n",checked,cnt); return 0; }

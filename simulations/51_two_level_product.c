/* Study 51: is the find probability of a nested feature the product of the level probabilities?
   Build: gcc -O3 -march=native -o two_level simulations/51_two_level_product.c -lm
   Run:   ./two_level 10000 101 250 > results/two_level_product.txt   (campaigns, seed, candidates per expected site)
   Output: campaigns, grains found, inclusions hit by the finest level, both, mean sites per box;
   stored as results/two_level_product.csv (seed 101, 10 000 campaigns). */
/* Worked two-level case of the planning procedure (paper, Section 3.7), in micrometres.
   Grain radius 20, inclusion radius 2, probe 0.5 -> dilated 20.5 and 2.5.
   Nested Poisson-disk design: coarsest minimum distance 20.5/0.75, finest 2.5/0.75, 6 steps between (ratio ~1.42).
   Each level is dart-thrown on top of all coarser sites (nested), K candidates per expected site.
   Search as in the appendix with q = 1: every site of every finer level inside a found grain is measured.
   Inclusion found  <=> grain hit by a coarsest-level site AND some site of the finest level (which holds all coarser sites) within 2.5. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U(void){uint64_t a=s[0],b=s[1],r=a+b;b^=a;s[0]=rotl(a,55)^b^(b<<14);s[1]=rotl(b,36);return (r>>11)*0x1.0p-53;}
#define MAXP 400000
static double px[MAXP],py[MAXP]; static int lev[MAXP]; static int np;
static int *head,*nxt; static int G; static double cs, Lb;
static inline double pd(double a,double b){double d=a-b; if(d>Lb/2)d-=Lb; else if(d<-Lb/2)d+=Lb; return d;}
static void build(double r){ G=(int)floor(Lb/r); if(G<1)G=1; cs=Lb/G; free(head); head=malloc(sizeof(int)*G*G); for(int i=0;i<G*G;i++)head[i]=-1;
  for(int i=0;i<np;i++){int cx=(int)(px[i]/cs)%G, cy=(int)(py[i]/cs)%G; int c=cy*G+cx; nxt[i]=head[c]; head[c]=i;} }
static int ok(double x,double y,double r){int cx=(int)(x/cs)%G, cy=(int)(y/cs)%G; double r2=r*r;
  for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){int c=((cy+dy+G)%G)*G+((cx+dx+G)%G);
    for(int j=head[c];j>=0;j=nxt[j]){double a=pd(x,px[j]),b=pd(y,py[j]); if(a*a+b*b<r2) return 0;}} return 1;}
static void insert(double x,double y,int l){int cx=(int)(x/cs)%G, cy=(int)(y/cs)%G; int c=cy*G+cx; px[np]=x;py[np]=y;lev[np]=l;nxt[np]=head[c];head[c]=np;np++;}
int main(int argc,char**argv){
  int R=atoi(argv[1]); unsigned long long seed=strtoull(argv[2],0,10); double K=atof(argv[3]);
  double d_g=20.5, d_i=2.5, r0=d_g/0.75, rf=d_i/0.75; int NL=7; double rad[7];
  for(int l=0;l<NL;l++) rad[l]=r0*pow(rf/r0,(double)l/(NL-1));
  Lb=6*r0; nxt=malloc(sizeof(int)*MAXP); head=NULL; s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=seed^0xD1B54A32D192ED03ULL;
  long ng=0,ni=0,nb=0; double nfine=0;
  for(int rep=0;rep<R;rep++){
    np=0;
    for(int l=0;l<NL;l++){ build(rad[l]); long cand=(long)(K*Lb*Lb*0.684/(rad[l]*rad[l]));
      for(long c=0;c<cand;c++){double x=U()*Lb,y=U()*Lb; if(ok(x,y,rad[l])) insert(x,y,l);} }
    nfine+=np;
    double gx=U()*Lb, gy=U()*Lb; double t=2*M_PI*U(), rr=18.0*sqrt(U()); double ix=fmod(gx+rr*cos(t)+Lb,Lb), iy=fmod(gy+rr*sin(t)+Lb,Lb);
    int hg=0, hi=0;
    for(int j=0;j<np;j++){ double a=pd(gx,px[j]),b=pd(gy,py[j]); if(lev[j]==0 && a*a+b*b<=d_g*d_g) hg=1;
                           a=pd(ix,px[j]); b=pd(iy,py[j]); if(a*a+b*b<=d_i*d_i) hi=1; }
    ng+=hg; ni+=hi; nb+=(hg&&hi);
  }
  printf("%d %ld %ld %ld %.1f\n",R,ng,ni,nb,nfine/R);
  return 0;}

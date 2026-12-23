/* Merge tree of a function on a six-dimensional lattice, called by script 54.
   Settings above the floor are visited from high to low and joined to visited neighbours (one step in one or two
   coordinates) by union-find. A peak is kept if its height exceeds the level at which it joins a higher peak by at
   least prom. For each kept peak: its position, height, and the level at which it joins the highest peak's component. */
#include <stdlib.h>
#include <stdint.h>
static void sort_down(const float *f, int32_t *a, int32_t m){            /* radix sort of positive floats, high to low */
  int32_t *b=malloc(4L*m); const uint32_t *w=(const uint32_t*)f;
  for(int s=0;s<33;s+=11){ int64_t c[2049]={0}; for(int32_t i=0;i<m;i++) c[(2047-((w[a[i]]>>s)&2047))+1]++;
    for(int i=0;i<2048;i++) c[i+1]+=c[i];
    for(int32_t i=0;i<m;i++) b[c[2047-((w[a[i]]>>s)&2047)]++]=a[i];
    int32_t *t=a; a=b; b=t; }
  for(int32_t i=0;i<m;i++) b[i]=a[i];                                   /* three passes leave the result in the other buffer */
  free(a); }
static int32_t find(int32_t *p, int32_t i){ while(p[i]!=i){ p[i]=p[p[i]]; i=p[i]; } return i; }
int merge_tree(const float *f, const int32_t *n, float floor_, float prom, int maxp, int32_t *pos, float *height, float *join, float *highest_saddle){
  int64_t N=1, st[6]; for(int k=5;k>=0;k--){ st[k]=N; N*=n[k]; }
  int32_t m=0; for(int64_t i=0;i<N;i++) m+=f[i]>=floor_;
  int32_t *ord=malloc(4L*m), *id=malloc(4L*N), *par=malloc(4L*m), *top=malloc(4L*m); m=0;
  for(int64_t i=0;i<N;i++){ id[i]=-1; if(f[i]>=floor_) ord[m++]=(int32_t)i; }
  sort_down(f,ord,m);
  int np=0; *highest_saddle=0;
  for(int32_t r=0;r<m;r++){
    int32_t i=ord[r]; int c[6]; int64_t q=i; for(int k=0;k<6;k++){ c[k]=q/st[k]; q%=st[k]; }
    par[r]=r; top[r]=r; id[i]=r; int32_t u=r;
    for(int a=0;a<6;a++) for(int sa=-1;sa<=1;sa+=2){ int ca=c[a]+sa; if(ca<0||ca>=n[a]) continue; int64_t ja=i+sa*st[a];
      for(int b=a;b<6;b++) for(int sb=-1;sb<=1;sb+=2){ int64_t j=ja; if(b==a){ if(sb>0) continue; } else { int cb=c[b]+sb; if(cb<0||cb>=n[b]) continue; j+=sb*st[b]; }
        if(id[j]<0) continue;
        int32_t v=find(par,id[j]);
        if(v==u) continue;
        int32_t hi=top[u]<top[v]?u:v, lo=hi==u?v:u;                  /* smaller rank is higher */
        float h=f[ord[top[lo]]], s=f[i];
        if(h-s>=prom && np<maxp){ pos[np]=ord[top[lo]]; height[np]=h; join[np]=s; np++;
          if(top[hi]==0 && s>*highest_saddle) *highest_saddle=s; }
        par[lo]=hi; u=hi; } } }
  for(int32_t r=0;r<m && np<maxp;r++) if(par[r]==r && r==top[r]){ pos[np]=ord[r]; height[np]=f[ord[r]]; join[np]=0; np++; }
  free(ord); free(id); free(par); free(top); return np; }

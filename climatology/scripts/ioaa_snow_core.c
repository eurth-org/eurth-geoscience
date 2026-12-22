/* IOAA Plate 8a: snowpack by degree days, 5-day steps, ensemble of years; equilibrium line by bisection. */
#include <math.h>
#include <stdlib.h>
#define NS 73
static const float MID[12] = {15.5f,45.f,74.5f,105.f,135.5f,166.f,196.5f,227.5f,258.f,288.5f,319.f,349.5f};
static inline float Phi(float z){ return 0.5f*erfcf(-z*0.70710678f); }
static inline float phi(float z){ return 0.39894228f*expf(-0.5f*z*z); }
static inline float melt(float T, float s){ float z=T/s; return s*phi(z)+T*Phi(z); }  /* E[max(T,0)] */
static inline float tday(const float *m, float d){
    int k=0; while(k<12 && MID[k]<d) k++;
    int a=(k+11)%12, b=k%12; float da=MID[a], db=MID[b];
    if(k==0){ da-=365.f; } if(k==12){ db+=365.f; }
    float w=(d-da)/(db-da); return m[a]*(1-w)+m[b]*w;
}
/* review H1: the degree-day factor is smaller in cold periods (low sun, cold content and refreezing of the pack):
   30 % of its value at -8 C, all of it from +8 C */
static inline float ddfk(float T){ float f=0.3f+0.7f*(T+8.f)/16.f; return f<0.3f?0.3f:(f>1.f?1.f:f); }
static inline int mon(float d){ int k=0; while(k<11 && d>=MID[k]+15.2f) k++; return k; }
/* T,P: [n][12]; sd: daily sd; sy: interannual sd; cv: precip cv; zt,zp: member quantiles */
void run(int n, const float *T, const float *P, const float *sd, const float *sy, const float *cv,
         int nm, const float *zt, const float *zp, float ddf, float swe_cover,
         float *pjan, float *pjul, float *days, float *maxd, float *perm){
    #pragma omp parallel for schedule(dynamic,256)
    for(int i=0;i<n;i++){
        const float *t=T+12*i, *p=P+12*i; float s=sd[i];
        float sl=sqrtf(logf(1+cv[i]*cv[i]));
        float aj=0,al=0,ad=0,am=0,ap=0;
        for(int m=0;m<nm;m++){
            float dt=zt[m]*sy[i], pm=expf(sl*zp[m]-0.5f*sl*sl);
            float swe=0, mx=0; int cj=0,cl=0,cd=0; float start=0;
            /* start after the warmest month */
            int w=0; for(int k=1;k<12;k++) if(t[k]>t[w]) w=k; start=MID[w]+15.f;
            float swe_y1=0;
            for(int y=0;y<2;y++){
                if(y==1) swe_y1=swe;
                for(int k=0;k<NS;k++){
                    float d=fmodf(start+5.f*k+2.5f,365.f);
                    float Td=tday(t,d)+dt; int mo=mon(d);
                    float pr=p[mo]/30.4f*5.f*pm;
                    swe+=pr*Phi((1.0f-Td)/s);
                    swe-=5.f*ddf*ddfk(Td)*melt(Td,s); if(swe<0) swe=0; if(swe>20000) swe=20000;
                    if(y==1){ if(swe>mx) mx=swe; if(swe>=swe_cover){ cd+=5; if(mo==0) cj++; if(mo==6) cl++; } }
                }
            }
            int pe = (swe>=swe_cover && cd>=365 && swe>=swe_y1*0.999f && swe>50);
            aj+= cj*5.f/31.f; al+= cl*5.f/31.f; ad+=cd; am+=mx; ap+=pe;
        }
        pjan[i]=fminf(aj/nm,1); pjul[i]=fminf(al/nm,1); days[i]=fminf(ad/nm,365); maxd[i]=am/nm; perm[i]=ap/(float)nm;
    }
}
/* equilibrium line: height offset dz (m) where the annual balance on an ice surface is zero */
void ela(int n, const float *T, const float *P, const float *sd, float ddf, float lapse, float pgrad, float *dz){
    #pragma omp parallel for schedule(dynamic,512)
    for(int i=0;i<n;i++){
        const float *t=T+12*i,*p=P+12*i; float s=sd[i];
        float lo=-6000, hi=9000;
        for(int it=0;it<28;it++){
            float h=0.5f*(lo+hi), B=0, f=fmaxf(0.3f, 1+pgrad*fmaxf(h,0)*1e-3f);
            for(int k=0;k<12;k++){ float Tk=t[k]-lapse*h; B+=p[k]*f*Phi((1.0f-Tk)/s) - 30.4f*ddf*ddfk(Tk)*melt(Tk,s); }
            if(B>0) hi=h; else lo=h;
        }
        dz[i]=0.5f*(lo+hi);
    }
}

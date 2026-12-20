/* IOAA Plate 15: linear shallow-water tides on a C grid (spherical), one constituent at a time.
   eta[j][i] cell centre; u[j][i] east face (i+1/2); v[j][i] north face (j+1/2). Periodic in longitude.
   Forcing: equilibrium tide (Love numbers 1+k-h), self-attraction and loading as 0.9 g grad(eta),
   bottom friction r/H (linear), weak uniform damping (internal-tide loss). */
#include <math.h>
#include <stdlib.h>
#include <string.h>
void solve(int ny, int nx, const float *latc, const float *H, const unsigned char *wet,
           double amp, double omega, int species, double dt, int nsteps, int nanal,
           double rfric, double damp, float *ampl, float *phase, float *umax){
    const double R = 6.371e6, g = 9.81, Om = 7.292e-5, sal = 0.9;
    double dl = 2*M_PI/nx, dp = M_PI/ny;
    size_t N = (size_t)ny*nx;
    double *eta = calloc(N, 8), *u = calloc(N, 8), *v = calloc(N, 8);
    double *ac = calloc(N, 8), *as_ = calloc(N, 8), *uc = calloc(N, 8), *us = calloc(N, 8), *vc = calloc(N, 8), *vs = calloc(N, 8);
    double *coslat = malloc(ny*8), *coslv = malloc(ny*8), *f = malloc(ny*8), *fv = malloc(ny*8);
    for (int j=0;j<ny;j++){ double p = latc[j]*M_PI/180; coslat[j]=cos(p); f[j]=2*Om*sin(p);
        double pv = p + dp/2; coslv[j]=cos(pv); fv[j]=2*Om*sin(pv); }
    double *lonc = malloc(nx*8); for(int i=0;i<nx;i++) lonc[i] = -M_PI + (i+0.5)*dl;
    for (int n=0; n<nsteps; n++){
        double t = n*dt;
        /* momentum */
        #pragma omp parallel for schedule(static)
        for (int j=0;j<ny;j++){
            double p = latc[j]*M_PI/180;
            for (int i=0;i<nx;i++){
                size_t k = (size_t)j*nx+i, ke = (size_t)j*nx+(i+1)%nx;
                /* u at east face between k and ke */
                if (wet[k] && wet[ke]){
                    double le = lonc[i] + dl/2;
                    double eq_e, eq_w;
                    if (species==2){ eq_e = amp*cos(p)*cos(p)*cos(omega*t + 2*(lonc[(i+1)%nx])); eq_w = amp*cos(p)*cos(p)*cos(omega*t + 2*lonc[i]); }
                    else { eq_e = amp*sin(2*p)*cos(omega*t + lonc[(i+1)%nx]); eq_w = amp*sin(2*p)*cos(omega*t + lonc[i]); }
                    double dx = R*coslat[j]*dl;
                    double gx = -g*((sal*eta[ke]-eq_e) - (sal*eta[k]-eq_w))/dx;
                    /* v averaged to u point */
                    int jm = j>0? j-1: j;
                    double vb = 0.25*(v[k]+v[ke]+v[(size_t)jm*nx+i]+v[(size_t)jm*nx+(i+1)%nx]);
                    double Hu = 0.5*(H[k]+H[ke]);
                    u[k] = (u[k] + dt*(gx + f[j]*vb)) / (1 + dt*(rfric/Hu + damp));
                } else u[k] = 0;
            }
        }
        #pragma omp parallel for schedule(static)
        for (int j=0;j<ny-1;j++){
            double pn = latc[j+1]*M_PI/180, p0 = latc[j]*M_PI/180;
            for (int i=0;i<nx;i++){
                size_t k = (size_t)j*nx+i, kn = (size_t)(j+1)*nx+i;
                if (wet[k] && wet[kn]){
                    double eq_n, eq_s;
                    if (species==2){ eq_n = amp*cos(pn)*cos(pn)*cos(omega*t + 2*lonc[i]); eq_s = amp*cos(p0)*cos(p0)*cos(omega*t + 2*lonc[i]); }
                    else { eq_n = amp*sin(2*pn)*cos(omega*t + lonc[i]); eq_s = amp*sin(2*p0)*cos(omega*t + lonc[i]); }
                    double dy = R*dp;
                    double gy = -g*((sal*eta[kn]-eq_n) - (sal*eta[k]-eq_s))/dy;
                    int im = (i-1+nx)%nx;
                    double ub = 0.25*(u[k]+u[kn]+u[(size_t)j*nx+im]+u[(size_t)(j+1)*nx+im]);
                    double Hv = 0.5*(H[k]+H[kn]);
                    v[k] = (v[k] + dt*(gy - fv[j]*ub)) / (1 + dt*(rfric/Hv + damp));
                } else v[k] = 0;
            }
        }
        /* continuity */
        #pragma omp parallel for schedule(static)
        for (int j=0;j<ny;j++){
            for (int i=0;i<nx;i++){
                size_t k = (size_t)j*nx+i; if(!wet[k]) continue;
                int im = (i-1+nx)%nx; size_t kw = (size_t)j*nx+im;
                double Hk = H[k];
                double Fe = 0.5*(Hk + H[(size_t)j*nx+(i+1)%nx])*u[k], Fw = 0.5*(Hk + H[kw])*u[kw];
                double Fn = 0, Fs = 0;
                if (j<ny-1) Fn = 0.5*(Hk + H[(size_t)(j+1)*nx+i])*v[k]*coslv[j];
                if (j>0)    Fs = 0.5*(Hk + H[(size_t)(j-1)*nx+i])*v[(size_t)(j-1)*nx+i]*coslv[j-1];
                double div = (Fe - Fw)/(R*coslat[j]*dl) + (Fn - Fs)/(R*coslat[j]*dp);
                eta[k] -= dt*div;
            }
        }
        if (n >= nsteps - nanal){
            double c = cos(omega*t), s = sin(omega*t);
            #pragma omp parallel for schedule(static)
            for (size_t k=0;k<N;k++){ ac[k]+=eta[k]*c; as_[k]+=eta[k]*s; uc[k]+=u[k]*c; us[k]+=u[k]*s; vc[k]+=v[k]*c; vs[k]+=v[k]*s; }
        }
    }
    for (size_t k=0;k<N;k++){
        double a = 2.0/nanal;
        double A = a*ac[k], B = a*as_[k];
        ampl[k] = (float)sqrt(A*A+B*B); phase[k] = (float)(atan2(B, A)*180/M_PI);
        double ua = a*sqrt(uc[k]*uc[k]+us[k]*us[k]), va = a*sqrt(vc[k]*vc[k]+vs[k]*vs[k]);
        umax[k] = (float)sqrt(ua*ua+va*va);
    }
    free(eta);free(u);free(v);free(ac);free(as_);free(uc);free(us);free(vc);free(vs);free(coslat);free(coslv);free(f);free(fv);free(lonc);
}

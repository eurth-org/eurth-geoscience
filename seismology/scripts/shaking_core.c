/* Probabilistic seismic hazard core of SIM 2026-17a.
   For every site: annual rate of exceeding each ground-motion level, summed over all
   gridded sources within RMAX km (Cornell-McGuire integration with a precomputed table
   of exceedance probabilities by source class, magnitude bin and distance bin).
   build: gcc -O3 -march=native -fopenmp shaking_core.c -o shaking_core -lm
   usage: shaking_core sources.bin table.bin sites.bin out.bin                         */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NC 5
#define NM 23
#define NIM 3
#define NL 25
#define NR 121
#define RSTEP 5.0
#define RMAX 600.0
#define RE 6371.0
static void *rd(const char *f, long *n, size_t sz) {
    FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); }
    fseek(fp, 0, SEEK_END); long b = ftell(fp); fseek(fp, 0, SEEK_SET);
    void *p = malloc(b); if (fread(p, 1, b, fp) != (size_t)b) exit(2); fclose(fp); *n = b / sz; return p;
}
int main(int argc, char **argv) {
    long ns, nt, nsite;
    /* sources: float lat, lon, cls, rate[NM] */
    float *S = rd(argv[1], &ns, sizeof(float)); ns /= (3 + NM);
    float *T = rd(argv[2], &nt, sizeof(float));             /* [NC][NIM][NM][NR][NL] */
    float *P = rd(argv[3], &nsite, sizeof(float)); nsite /= 2; /* lat, lon */
    double *sx = malloc(ns * sizeof(double)), *sy = malloc(ns * sizeof(double)), *sz = malloc(ns * sizeof(double));
    double *slat = malloc(ns * sizeof(double));
    for (long i = 0; i < ns; i++) {
        double la = S[i * (3 + NM)] * M_PI / 180, lo = S[i * (3 + NM) + 1] * M_PI / 180;
        sx[i] = cos(la) * cos(lo); sy[i] = cos(la) * sin(lo); sz[i] = sin(la); slat[i] = S[i * (3 + NM)];
    }
    /* sources are sorted by latitude: index the first source of each 0.25 degree band */
    int NB = 720; long *first = malloc((NB + 1) * sizeof(long));
    { long k = 0; for (int b = 0; b <= NB; b++) { double l0 = -90 + b * 0.25; while (k < ns && slat[k] < l0) k++; first[b] = k; } }
    float *OUT = calloc(nsite * NIM * NL, sizeof(float));
    double dlat = RMAX / RE * 180 / M_PI;
    #pragma omp parallel
    {
        double *hist = malloc(NC * NM * NR * sizeof(double));
        unsigned char *used = malloc(NC * NR);
        #pragma omp for schedule(dynamic, 64)
        for (long s = 0; s < nsite; s++) {
            double la = P[2 * s], lo = P[2 * s + 1];
            double px = cos(la * M_PI / 180) * cos(lo * M_PI / 180), py = cos(la * M_PI / 180) * sin(lo * M_PI / 180), pz = sin(la * M_PI / 180);
            memset(hist, 0, NC * NM * NR * sizeof(double)); memset(used, 0, NC * NR);
            int b0 = (int)floor((la - dlat + 90) / 0.25), b1 = (int)floor((la + dlat + 90) / 0.25) + 1;
            if (b0 < 0) b0 = 0; if (b1 > NB) b1 = NB;
            double cmin = cos(RMAX / RE);
            for (long i = first[b0]; i < first[b1]; i++) {
                double c = px * sx[i] + py * sy[i] + pz * sz[i];
                if (c < cmin) continue;
                if (c > 1) c = 1;
                double d = RE * acos(c); int rb = (int)(d / RSTEP + 0.5); if (rb >= NR) continue;
                int cl = (int)S[i * (3 + NM) + 2]; const float *r = S + i * (3 + NM) + 3;
                double *h = hist + ((long)cl * NM) * NR + rb;
                for (int m = 0; m < NM; m++) if (r[m] > 0) h[(long)m * NR] += r[m];
                used[cl * NR + rb] = 1;
            }
            float *o = OUT + s * NIM * NL;
            for (int cl = 0; cl < NC; cl++) for (int rb = 0; rb < NR; rb++) {
                if (!used[cl * NR + rb]) continue;
                for (int m = 0; m < NM; m++) {
                    double w = hist[((long)cl * NM + m) * NR + rb]; if (w <= 0) continue;
                    for (int im = 0; im < NIM; im++) {
                        const float *t = T + ((((long)cl * NIM + im) * NM + m) * NR + rb) * NL;
                        float *oo = o + im * NL;
                        for (int l = 0; l < NL; l++) oo[l] += (float)(w * t[l]);
                    }
                }
            }
        }
        free(hist); free(used);
    }
    FILE *fo = fopen(argv[4], "wb"); fwrite(OUT, sizeof(float), nsite * NIM * NL, fo); fclose(fo);
    return 0;
}

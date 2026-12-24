/* IOAA Climate Atlas of Eurth, Plate 20: daily Canadian Fire Weather Index (Van Wagner, 1987) over a stochastic
   daily weather series built from the monthly normals of one cell. Compiled by ioaa_fire_model.py.
   in:  T[12] mean temperature C, Td[12] dew point C, P[12] precipitation mm, U[12] wind m/s at 10 m, lat
   out: fwi[12] mean noon FWI, dsr[12] mean daily severity rating, d21 days/yr FWI >= 21.3, d38 days/yr FWI >= 38 */
#include <math.h>
#include <stdint.h>
static __thread uint64_t S = 88172645463325252ULL;
static inline double rnd(void) { S ^= S << 13; S ^= S >> 7; S ^= S << 17; return ((S >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline double gauss(void) { double u = rnd(), v = rnd(); return sqrt(-2 * log(u)) * cos(6.283185307179586 * v); }
static inline double es(double t) { return 6.112 * exp(17.67 * t / (t + 243.5)); }
static const double LEN[12] = {6.5, 7.5, 9, 12.8, 13.9, 13.9, 12.4, 10.9, 9.4, 8, 7, 6};
static const double LE2[12] = {7.9, 8.4, 8.9, 9.5, 9.9, 10.2, 10.1, 9.7, 9.1, 8.6, 8.1, 7.8};
static const double LE3[12] = {10.1, 9.6, 9.1, 8.5, 8.1, 7.8, 7.9, 8.3, 8.9, 9.4, 9.9, 10.2};
static const double LE4[12] = {11.5, 10.5, 9.2, 7.9, 6.8, 6.2, 6.5, 7.4, 8.7, 10, 11.2, 11.8};
static const double LFN[12] = {-1.6, -1.6, -1.6, 0.9, 3.8, 5.8, 6.4, 5, 2.4, 0.4, -1.6, -1.6};
static const double LFS[12] = {6.4, 5, 2.4, 0.4, -1.6, -1.6, -1.6, -1.6, -1.6, 0.9, 3.8, 5.8};
static const int MD[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};

void run(int n, const float *T, const float *Td, const float *P, const float *U, const float *lat, int years, unsigned seed,
         const unsigned *cs, float *fwi, float *dsr, float *d21, float *d38) {
    for (int c = 0; c < n; c++) {
        /* third review W8: each cell has its own stream, seeded by its place on the grid, so a change elsewhere does not
           redraw its weather */
        S = 88172645463325252ULL ^ ((uint64_t)(cs[c] + 1) * 0x9E3779B97F4A7C15ULL) ^ ((uint64_t)seed << 32); if (!S) S = 1;
        for (int k = 0; k < 8; k++) rnd();
        double ffmc = 85, dmc = 6, dc = 15, tn = 0; int wetprev = 0, coldn = 0;
        double la = lat[c];
        const double *le = la >= 30 ? LEN : la >= 10 ? LE2 : la > -10 ? 0 : la > -30 ? LE3 : LE4;
        const double *lf = la > 20 ? LFN : la < -20 ? LFS : 0;
        double sf[12] = {0}, sd[12] = {0}; double c21 = 0, c38 = 0;
        for (int y = 0; y < years + 1; y++)
            for (int m = 0; m < 12; m++) {
                double t = T[c * 12 + m], td = Td[c * 12 + m], p = P[c * 12 + m], u = U[c * 12 + m];
                if (p < 0) p = 0;
                double inten = 3 + 0.02 * p, nw = p / inten; if (nw > 26) nw = 26;
                double pw = nw / 30.4, p11 = 0.35 + 0.5 * pw; if (p11 > 0.9) p11 = 0.9;
                double p01 = pw * (1 - p11) / (1 - pw + 1e-9); if (p01 > 1) p01 = 1;
                double amt = nw > 0 ? p / nw : 0;
                double dtr = 7 + 9 * fmax(0, fmin(1, 1 - p / 120));
                double cw = u * 3.6 * 1.15 / 0.8862;   /* Weibull k = 2 scale, km/h at noon */
                for (int d = 0; d < MD[m]; d++) {
                    tn = 0.7 * tn + 0.714 * 3.0 * gauss();
                    int wet = rnd() < (wetprev ? p11 : p01); wetprev = wet;
                    double rain = wet ? -amt * log(rnd()) : 0;
                    double tt = t + tn + dtr / 2 - (wet ? 3 : 0);
                    double h = 100 * es(td + 0.5 * tn) / es(tt); if (wet) h += 20; if (h > 100) h = 100; if (h < 5) h = 5;
                    double w = cw * sqrt(-log(rnd()));
                    double f = 0;
                    if (t + tn < 0) { if (++coldn >= 7) { ffmc = 85; dmc = 6; dc = 15; } }   /* a week of frost (snow, frozen ground): codes start again (review L4) */
                    else { coldn = 0;
                        /* FFMC */
                        double mo = 147.2 * (101 - ffmc) / (59.5 + ffmc);
                        if (rain > 0.5) {
                            double rf = rain - 0.5;
                            double dm = 42.5 * rf * exp(-100 / (251 - mo)) * (1 - exp(-6.93 / rf));
                            if (mo > 150) dm += 0.0015 * (mo - 150) * (mo - 150) * sqrt(rf);
                            mo += dm; if (mo > 250) mo = 250;
                        }
                        double ed = 0.942 * pow(h, 0.679) + 11 * exp((h - 100) / 10) + 0.18 * (21.1 - tt) * (1 - exp(-0.115 * h));
                        double mm = mo;
                        if (mo > ed) {
                            double ko = 0.424 * (1 - pow(h / 100, 1.7)) + 0.0694 * sqrt(w) * (1 - pow(h / 100, 8));
                            double kd = ko * 0.581 * exp(0.0365 * tt); mm = ed + (mo - ed) * pow(10, -kd);
                        } else {
                            double ew = 0.618 * pow(h, 0.753) + 10 * exp((h - 100) / 10) + 0.18 * (21.1 - tt) * (1 - exp(-0.115 * h));
                            if (mo < ew) {
                                double k1 = 0.424 * (1 - pow((100 - h) / 100, 1.7)) + 0.0694 * sqrt(w) * (1 - pow((100 - h) / 100, 8));
                                double kw = k1 * 0.581 * exp(0.0365 * tt); mm = ew - (ew - mo) * pow(10, -kw);
                            }
                        }
                        ffmc = 59.5 * (250 - mm) / (147.2 + mm); if (ffmc > 101) ffmc = 101; if (ffmc < 0) ffmc = 0;
                        /* DMC */
                        double t1 = tt < -1.1 ? -1.1 : tt;
                        double L = le ? le[m] : 9.0;
                        double rk = 1.894 * (t1 + 1.1) * (100 - h) * L * 1e-4;
                        double pr = dmc;
                        if (rain > 1.5) {
                            double re = 0.92 * rain - 1.27, moo = 20 + exp(5.6348 - dmc / 43.43);
                            double b = dmc <= 33 ? 100 / (0.5 + 0.3 * dmc) : dmc <= 65 ? 14 - 1.3 * log(dmc) : 6.2 * log(dmc) - 17.2;
                            double mr = moo + 1000 * re / (48.77 + b * re);
                            pr = 244.72 - 43.43 * log(mr - 20); if (pr < 0) pr = 0;
                        }
                        dmc = pr + rk; if (dmc < 0) dmc = 0;
                        /* DC */
                        double t2 = tt < -2.8 ? -2.8 : tt;
                        double pe = (0.36 * (t2 + 2.8) + (lf ? lf[m] : 1.4)) / 2; if (pe < 0) pe = 0;
                        double dr = dc;
                        if (rain > 2.8) {
                            double rd = 0.83 * rain - 1.27, qo = 800 * exp(-dc / 400), qr = qo + 3.937 * rd;
                            dr = 400 * log(800 / qr); if (dr < 0) dr = 0;
                        }
                        dc = dr + pe;
                        /* ISI, BUI, FWI */
                        double fm = 147.2 * (101 - ffmc) / (59.5 + ffmc);
                        double sff = 19.115 * exp(-0.1386 * fm) * (1 + pow(fm, 5.31) / 4.93e7);
                        double isi = sff * exp(0.05039 * w);
                        double bui = dmc <= 0.4 * dc ? 0.8 * dmc * dc / (dmc + 0.4 * dc + 1e-9)
                                                     : dmc - (1 - 0.8 * dc / (dmc + 0.4 * dc)) * (0.92 + pow(0.0114 * dmc, 1.7));
                        if (bui < 0) bui = 0;
                        double bb = bui <= 80 ? 0.1 * isi * (0.626 * pow(bui, 0.809) + 2) : 0.1 * isi * (1000 / (25 + 108.64 * exp(-0.023 * bui)));
                        f = bb <= 1 ? bb : exp(2.72 * pow(0.434 * log(bb), 0.647));
                    }
                    if (y > 0) {
                        sf[m] += f; sd[m] += 0.0272 * pow(f, 1.77);
                        if (f >= 21.3) c21 += 1;
                        if (f >= 38) c38 += 1;
                    }
                }
            }
        for (int m = 0; m < 12; m++) { fwi[c * 12 + m] = sf[m] / (years * MD[m]); dsr[c * 12 + m] = sd[m] / (years * MD[m]); }
        d21[c] = c21 / years; d38[c] = c38 / years;
    }
}

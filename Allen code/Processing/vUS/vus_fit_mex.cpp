// vus_fit_mex: fit the vUS g1 model to many voxels on the CPU (single-Gaussian or RCA-xy PSF, or the
// combined-parameter model).
// Call it through fitVusMex.m, which checks and prepares the inputs. Build with build_vus_fit_mex.m.
//
// Each voxel runs its own box-constrained Levenberg-Marquardt loop with the same rules as batchLM.m,
// and the model formulas are those of vUS_3D_quad_batchModel.m / vUS_3D_quad_RCA_xy_batchModel.m /
// vUS_3D_combined_batchModel.m.
// Threads run voxels in parallel and AVX-512 evaluates 16 quadrature nodes at once. The threads are
// std::thread, joined before the call returns. Do not switch to OpenMP: its worker threads outlive the
// call, and unloading the MEX ("clear mex", or quitting MATLAB) then crashes MATLAB.
//
// The lags are uniform, tau = n*dt, so for one node with value f the model factors can be advanced from
// lag n to lag n+1 by multiplication instead of calling exp/sincos at every lag:
//   phase    exp(i*w*n),             w = 2*k0*vz*f*dt:   next = current * exp(i*w)
//   Gaussian g(n) = exp(-b*n^2),     b = M*f^2*dt^2/4:   g(n+1) = g(n)*h(n),  h(n) = exp(-b*(2n+1))
//                                                        h(n+1) = h(n)*exp(-2b)
// They are recomputed from scratch every RESTART lags so single-precision round-off cannot build up.
// The model is evaluated in single precision; J'J, J'r, the cost and the solve are in double.
//
// [x, cost, iters, conv, ssAll] = vus_fit_mex(model, x0, dataRe, dataIm, lb, ub, xscale, last, t1i, dt, k0, sigma, s, w, opts)
//   model: 1 = single Gaussian, X = [v_tgp v_zgp F DC k a];  2 = RCA, X = [v_xgp v_ygp v_zgp F DC k a];
//          3 = combined, X = [C v_zgp F DC] (no quadrature: sigma, s, w are ignored)
//   x0, lb, ub: [nv x nP] double, physical units;  dataRe/Im: [nv x nT] single;  last: [nv x 1] double
//   opts = [maxIter tol lam0 stepCap nThreads]
//   cost: sum of squared residuals over the fit window (lags t1i..last)
//   ssAll: (optional) sum of squared residuals of the returned x over all lags t1i..nT, for R2 / AIC
#include "mex.h"
#include <immintrin.h>
#include <atomic>
#include <thread>
#include <cmath>
#include <intrin.h>
#include <xmmintrin.h>
#include <pmmintrin.h>
#include <vector>
#include <limits>
#include <algorithm>

#define RESTART 24
#define MAXV 4   // up to 64 nodes

struct Prob {
    int model, nP, nV, L, n0; double dt, k0, sn, sw, sa; const float *s, *w;
};
struct Acc { double JtJ[7][7]; double g[7]; double cost; };

static inline __m512 V(float x) { return _mm512_set1_ps(x); }
static inline __m512 mul(__m512 a, __m512 b) { return _mm512_mul_ps(a, b); }
static inline __m512 add(__m512 a, __m512 b) { return _mm512_add_ps(a, b); }
static inline __m512 sub(__m512 a, __m512 b) { return _mm512_sub_ps(a, b); }
static inline __m512 fma(__m512 a, __m512 b, __m512 c) { return _mm512_fmadd_ps(a, b, c); }
static inline float hsum(__m512 a) { return _mm512_reduce_add_ps(a); }

// Residual, cost, J'J and J'r (scaled parameters) at physical parameters X
template <int MODEL, bool KA>
static void evalVox(const Prob& P, const double* X, const float* dre, const float* dim,
                    const int* fr, int nf, const double* xs, Acc& A)
{
    const int RCA = (MODEL == 2);
    const int NT = RCA ? 3 : 1;                       // number of Gaussian terms
    const int iF = RCA ? 3 : 2, iDC = iF + 1, ik = iF + 2, ia = iF + 3;
    double vx = X[0], vy = RCA ? X[1] : 0.0, vz = X[RCA ? 2 : 1];
    double F = X[iF], DC = X[iDC], k = X[ik], a = std::max(X[ia], 1e-37);
    const double sn = P.sn, sw = P.sw, sa = P.sa, S = sn*sn + sw*sw;
    double c = 2*sn*sw/S, w1 = 1/(2*(1+c)), w23 = c/(1+c);
    double Mz = vz*vz/(sa*sa), Mt[3];
    if (RCA) { Mt[0] = vx*vx/(sn*sn) + vy*vy/(sw*sw); Mt[1] = vx*vx/(sw*sw) + vy*vy/(sn*sn); Mt[2] = 2*(vx*vx + vy*vy)/S; }
    else     { Mt[0] = vx*vx/(sn*sn); }

    const double ak = std::pow(a, k), D = k + 2 - 2*ak, fmax = (k+2)/D, la = std::log(a);
    __m512 f[MAXV], f2[MAXV], wq[MAXV], fk[MAXV], fa[MAXV];
    for (int v = 0; v < P.nV; ++v) {
        __m512 s = _mm512_loadu_ps(P.s + 16*v); wq[v] = _mm512_loadu_ps(P.w + 16*v);
        __m512 ls = _mm512_log_ps(s);
        __m512 sk = _mm512_exp_ps(mul(V((float)(k/2)), ls));
        __m512 u = mul(V((float)ak), sk);
        f[v] = mul(V((float)fmax), sub(V(1.f), u)); f2[v] = mul(f[v], f[v]);
        if (KA) {
            fa[v] = mul(V((float)(k*(k+2)*std::pow(a, k-1)/(D*D))), sub(V(2.f), mul(V((float)(k+2)), sk)));
            __m512 t1 = mul(V((float)(2*ak*((k+2)*la - 1)/(D*D))), sub(V(1.f), u));
            __m512 t2 = mul(mul(V((float)fmax), u), fma(V(0.5f), ls, V((float)la)));
            fk[v] = sub(t1, t2);
        }
    }

    __m512 g[3][MAXV], h[3][MAXV], e2[3][MAXV], cr[MAXV], ci[MAXV], rr[MAXV], ri[MAXV];
    const double dt = P.dt;
    auto init = [&](int n) {
        for (int v = 0; v < P.nV; ++v) {
            __m512 cf = mul(f2[v], V((float)(dt*dt/4)));               // qq = n^2 * cf
            for (int j = 0; j < NT; ++j) {
                __m512 cj = mul(cf, V((float)(Mz + Mt[j])));
                g[j][v]  = _mm512_exp_ps(mul(cj, V(-(float)n*n)));
                h[j][v]  = _mm512_exp_ps(mul(cj, V(-(float)(2*n+1))));
                e2[j][v] = _mm512_exp_ps(mul(cj, V(-2.f)));
            }
            __m512 ph = mul(f[v], V((float)(2*P.k0*vz*dt)));
            ri[v] = _mm512_sincos_ps(&rr[v], ph);
            ci[v] = _mm512_sincos_ps(&cr[v], mul(ph, V((float)n)));
        }
    };

    for (int i = 0; i < nf; ++i) { A.g[i] = 0; for (int j = 0; j < nf; ++j) A.JtJ[i][j] = 0; }
    A.cost = 0;

    for (int l = 0; l < P.L; ++l) {
        int n = P.n0 + l;
        if (l % RESTART == 0) init(n);
        __m512 z = _mm512_setzero_ps();
        __m512 G0r=z,G0i=z,G1r=z,G1i=z,G2r=z,G2i=z,Xr=z,Xi=z,Yr=z,Yi=z;
        __m512 K0r=z,K0i=z,K1r=z,K1i=z,Kwr=z,Kwi=z,Q0r=z,Q0i=z,Q1r=z,Q1i=z,Qwr=z,Qwi=z;
        for (int v = 0; v < P.nV; ++v) {
            __m512 M, Bx, By, Mw;
            if (RCA) {
                __m512 p1 = mul(V((float)w1), g[0][v]), p4 = mul(V((float)w1), g[1][v]), p23 = mul(V((float)w23), g[2][v]);
                M  = add(add(p1, p4), p23);
                Bx = fma(p1, V((float)(1/(sn*sn))), fma(p4, V((float)(1/(sw*sw))), mul(p23, V((float)(2/S)))));
                By = fma(p1, V((float)(1/(sw*sw))), fma(p4, V((float)(1/(sn*sn))), mul(p23, V((float)(2/S)))));
                if (KA) Mw = fma(p1, V((float)Mt[0]), fma(p4, V((float)Mt[1]), mul(p23, V((float)Mt[2]))));
            } else {
                M = g[0][v]; Bx = M; By = z;
                if (KA) Mw = mul(M, V((float)Mt[0]));
            }
            __m512 wc = mul(wq[v], cr[v]), ws = mul(wq[v], ci[v]);
            __m512 ar = mul(M, wc), ai = mul(M, ws);
            G0r = add(G0r, ar); G0i = add(G0i, ai);
            G1r = fma(ar, f[v], G1r); G1i = fma(ai, f[v], G1i);
            G2r = fma(ar, f2[v], G2r); G2i = fma(ai, f2[v], G2i);
            __m512 xr = mul(Bx, mul(wc, f2[v])), xi = mul(Bx, mul(ws, f2[v]));
            Xr = add(Xr, xr); Xi = add(Xi, xi);
            if (RCA) { Yr = fma(By, mul(wc, f2[v]), Yr); Yi = fma(By, mul(ws, f2[v]), Yi); }
            if (KA) {
                __m512 wr_ = mul(Mw, wc), wi_ = mul(Mw, ws);
                __m512 fkf = mul(fk[v], f[v]), faf = mul(fa[v], f[v]);
                K0r = fma(ar, fk[v], K0r); K0i = fma(ai, fk[v], K0i);
                K1r = fma(ar, fkf, K1r);   K1i = fma(ai, fkf, K1i);
                Kwr = fma(wr_, fkf, Kwr);  Kwi = fma(wi_, fkf, Kwi);
                Q0r = fma(ar, fa[v], Q0r); Q0i = fma(ai, fa[v], Q0i);
                Q1r = fma(ar, faf, Q1r);   Q1i = fma(ai, faf, Q1i);
                Qwr = fma(wr_, faf, Qwr);  Qwi = fma(wi_, faf, Qwi);
            }
            // advance to lag n+1
            for (int j = 0; j < NT; ++j) { g[j][v] = mul(g[j][v], h[j][v]); h[j][v] = mul(h[j][v], e2[j][v]); }
            __m512 nr = _mm512_fmsub_ps(cr[v], rr[v], mul(ci[v], ri[v]));
            ci[v] = fma(cr[v], ri[v], mul(ci[v], rr[v])); cr[v] = nr;
        }
        const double t = n*dt, t2 = t*t;
        double g0r = hsum(G0r), g0i = hsum(G0i);
        double r_re = DC + F*g0r - dre[l], r_im = F*g0i - dim[l];
        A.cost += r_re*r_re + r_im*r_im;

        double Jr[7] = {0}, Ji[7] = {0};
        const double g1r = hsum(G1r), g1i = hsum(G1i), g2r = hsum(G2r), g2i = hsum(G2i);
        if (RCA) {
            double kx = -F*t2*vx/2, ky = -F*t2*vy/2;
            Jr[0] = kx*hsum(Xr); Ji[0] = kx*hsum(Xi);
            Jr[1] = ky*hsum(Yr); Ji[1] = ky*hsum(Yi);
        } else {
            double kx = -F*t2*vx/(2*sn*sn);
            Jr[0] = kx*hsum(Xr); Ji[0] = kx*hsum(Xi);
        }
        const int iz = RCA ? 2 : 1;
        double m = t2*vz/(2*sa*sa), pk = 2*P.k0*t;
        Jr[iz] = F*(-m*g2r - pk*g1i); Ji[iz] = F*(-m*g2i + pk*g1r);
        Jr[iF] = g0r; Ji[iF] = g0i; Jr[iDC] = 1; Ji[iDC] = 0;
        if (KA) {
            const double pz = 2*P.k0*vz*t;
            Jr[ik] = F*(-(Mz/2)*t2*hsum(K1r) - pz*hsum(K0i) - (t2/2)*hsum(Kwr));
            Ji[ik] = F*(-(Mz/2)*t2*hsum(K1i) + pz*hsum(K0r) - (t2/2)*hsum(Kwi));
            Jr[ia] = F*(-(Mz/2)*t2*hsum(Q1r) - pz*hsum(Q0i) - (t2/2)*hsum(Qwr));
            Ji[ia] = F*(-(Mz/2)*t2*hsum(Q1i) + pz*hsum(Q0r) - (t2/2)*hsum(Qwi));
        }
        double jr[7], ji[7];
        for (int p = 0; p < nf; ++p) {
            jr[p] = Jr[fr[p]]*xs[fr[p]]; ji[p] = Ji[fr[p]]*xs[fr[p]];
            if (!std::isfinite(jr[p])) jr[p] = 0;   // as fitBatchedLM: no information, not a failure
            if (!std::isfinite(ji[p])) ji[p] = 0;
        }
        for (int p = 0; p < nf; ++p) {
            A.g[p] += jr[p]*r_re + ji[p]*r_im;
            for (int q = 0; q <= p; ++q) A.JtJ[p][q] += jr[p]*jr[q] + ji[p]*ji[q];
        }
    }
}

// Combined-parameter model: Y = DC + F*exp(-C*tau^2 + i*2*k0*v_zgp*tau). One term, no quadrature, so it is
// evaluated in double, with the same lag-to-lag multiplication as above (no re-start needed in double).
template <>
void evalVox<3,false>(const Prob& P, const double* X, const float* dre, const float* dim,
                      const int* fr, int nf, const double* xs, Acc& A)
{
    const double C = X[0], vz = X[1], F = X[2], DC = X[3], dt = P.dt, n0 = P.n0;
    const double b = C*dt*dt, om = 2*P.k0*vz*dt;
    double g = std::exp(-b*n0*n0), h = std::exp(-b*(2*n0 + 1));
    const double e2 = std::exp(-2*b), rr = std::cos(om), ri = std::sin(om);
    double cr = std::cos(om*n0), ci = std::sin(om*n0);

    for (int i = 0; i < nf; ++i) { A.g[i] = 0; for (int j = 0; j < nf; ++j) A.JtJ[i][j] = 0; }
    A.cost = 0;

    for (int l = 0; l < P.L; ++l) {
        const double t = (P.n0 + l)*dt, er = g*cr, ei = g*ci, pk = 2*P.k0*t;
        const double r_re = DC + F*er - dre[l], r_im = F*ei - dim[l];
        A.cost += r_re*r_re + r_im*r_im;
        const double Jr[4] = { -F*er*t*t, -F*ei*pk, er, 1.0 };
        const double Ji[4] = { -F*ei*t*t,  F*er*pk, ei, 0.0 };
        double jr[4], ji[4];
        for (int p = 0; p < nf; ++p) {
            jr[p] = Jr[fr[p]]*xs[fr[p]]; ji[p] = Ji[fr[p]]*xs[fr[p]];
            if (!std::isfinite(jr[p])) jr[p] = 0;
            if (!std::isfinite(ji[p])) ji[p] = 0;
        }
        for (int p = 0; p < nf; ++p) {
            A.g[p] += jr[p]*r_re + ji[p]*r_im;
            for (int q = 0; q <= p; ++q) A.JtJ[p][q] += jr[p]*jr[q] + ji[p]*ji[q];
        }
        g *= h; h *= e2;
        const double next = cr*rr - ci*ri;
        ci = cr*ri + ci*rr; cr = next;
    }
}

// Cholesky solve of an SPD system of size n (in place); returns false if not positive definite
static bool chol(double M[7][7], double* b, int n) {
    for (int i = 0; i < n; ++i) for (int j = 0; j <= i; ++j) {
        double s = M[i][j]; for (int k = 0; k < j; ++k) s -= M[i][k]*M[j][k];
        if (i == j) { if (!(s > 0)) return false; M[i][i] = std::sqrt(s); } else M[i][j] = s/M[j][j];
    }
    for (int i = 0; i < n; ++i) { for (int k = 0; k < i; ++k) b[i] -= M[i][k]*b[k]; b[i] /= M[i][i]; }
    for (int i = n-1; i >= 0; --i) { for (int k = i+1; k < n; ++k) b[i] -= M[k][i]*b[k]; b[i] /= M[i][i]; }
    return true;
}

template <int MODEL, bool KA>
static void fitVox(const Prob& P, double* X /*scaled*/, const double* LB, const double* UB, const double* xs,
                   const float* dre, const float* dim, const int* fr, int nf,
                   int maxIter, double tol, double lam0, double cap, double& cost, int& iters, bool& conv)
{
    const int nP = P.nP; double phys[7]; Acc A, B;
    for (int p = 0; p < nP; ++p) phys[p] = X[p]*xs[p];
    evalVox<MODEL,KA>(P, phys, dre, dim, fr, nf, xs, A);
    iters = 0; conv = false; cost = A.cost;
    if (!std::isfinite(cost)) { cost = std::numeric_limits<double>::quiet_NaN(); return; }
    double lam = lam0;
    for (int it = 1; it <= maxIter; ++it) {
        double M[7][7], d[7], dJ[7], mx = 1e-12; bool isFree[7];
        for (int p = 0; p < nf; ++p) { dJ[p] = std::max(A.JtJ[p][p], 1e-12); mx = std::max(mx, dJ[p]); }
        for (int p = 0; p < nf; ++p) { int i = fr[p]; isFree[p] = !((X[i] <= LB[i] && A.g[p] > 0) || (X[i] >= UB[i] && A.g[p] < 0)); }
        for (int p = 0; p < nf; ++p) {
            for (int q = 0; q <= p; ++q) M[p][q] = (isFree[p] && isFree[q]) ? A.JtJ[p][q] : 0.0;
            M[p][p] = isFree[p] ? A.JtJ[p][p] + lam*dJ[p] + 1e-10*mx : 1.0;
            d[p] = isFree[p] ? -A.g[p] : 0.0;
        }
        if (!chol(M, d, nf)) {            // not positive definite: damp harder and try again
            iters = it; lam *= 4; if (lam > 1e12) return; continue;
        }
        double Xn[7], stp = 0;
        for (int i = 0; i < nP; ++i) Xn[i] = X[i];
        for (int p = 0; p < nf; ++p) {
            int i = fr[p]; double s = std::max(std::min(d[p], cap), -cap);
            Xn[i] = std::min(std::max(X[i] + s, LB[i]), UB[i]);
            stp = std::max(stp, std::fabs(Xn[i] - X[i]));
        }
        for (int i = 0; i < nP; ++i) phys[i] = Xn[i]*xs[i];
        evalVox<MODEL,KA>(P, phys, dre, dim, fr, nf, xs, B);
        bool acc = B.cost < cost;
        double rel = (cost - B.cost)/std::max(cost, 1e-300);
        if (acc) { for (int i = 0; i < nP; ++i) X[i] = Xn[i]; A = B; cost = B.cost; }
        lam = std::min(std::max(acc ? lam/3 : lam*4, 1e-12), 1e12);
        iters = it;
        if ((acc && (rel <= tol || stp <= 10*tol)) || (!acc && (stp <= 10*tol || lam >= 1e10))) { conv = true; return; }
    }
}

static bool haveAvx512() {
    int r[4];
    __cpuid(r, 1);
    if (!(r[2] & (1 << 27))) return false;                       // OSXSAVE
    if ((_xgetbv(0) & 0xE6) != 0xE6) return false;               // OS saves the AVX-512 registers
    __cpuidex(r, 7, 0);
    return (r[1] & (1 << 16)) && (r[1] & (1 << 17));             // AVX-512F and DQ
}

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[])
{
    if (!haveAvx512()) mexErrMsgIdAndTxt("vus_fit_mex:cpu", "vus_fit_mex needs a CPU with AVX-512.");
    if (nrhs != 15) mexErrMsgIdAndTxt("vus_fit_mex:nargin", "expected 15 inputs; call through fitVusMex.m");
    for (int i = 0; i < 15; ++i) {
        bool wantSingle = (i == 2 || i == 3 || i == 12 || i == 13);
        if (wantSingle ? !mxIsSingle(prhs[i]) : !mxIsDouble(prhs[i])) mexErrMsgIdAndTxt("vus_fit_mex:type", "input %d has the wrong class", i + 1);
    }
    Prob P; P.model = (int)mxGetScalar(prhs[0]); P.nP = P.model == 3 ? 4 : (P.model == 2 ? 7 : 6);
    const int nv = (int)mxGetM(prhs[1]), nT = (int)mxGetN(prhs[2]);
    const double *x0 = mxGetDoubles(prhs[1]), *lb = mxGetDoubles(prhs[4]), *ub = mxGetDoubles(prhs[5]), *xs = mxGetDoubles(prhs[6]), *last = mxGetDoubles(prhs[7]);
    const float *Dr = mxGetSingles(prhs[2]), *Di = mxGetSingles(prhs[3]);
    const int t1i = (int)mxGetScalar(prhs[8]);
    {
        auto sized = [&](int i, size_t m, size_t n) { return mxGetM(prhs[i]) == m && mxGetN(prhs[i]) == n; };
        bool ok = (P.model >= 1 && P.model <= 3) && (int)mxGetN(prhs[1]) == P.nP && sized(2, nv, nT) && sized(3, nv, nT)
               && sized(4, nv, P.nP) && sized(5, nv, P.nP) && mxGetNumberOfElements(prhs[6]) == (size_t)P.nP
               && mxGetNumberOfElements(prhs[7]) == (size_t)nv && mxGetNumberOfElements(prhs[11]) == 3
               && mxGetNumberOfElements(prhs[13]) == mxGetNumberOfElements(prhs[12])
               && mxGetNumberOfElements(prhs[14]) == 5 && t1i >= 1 && t1i <= nT;
        if (!ok) mexErrMsgIdAndTxt("vus_fit_mex:size", "inconsistent input sizes; call through fitVusMex.m");
    }
    P.dt = mxGetScalar(prhs[9]); P.k0 = mxGetScalar(prhs[10]);
    const double* sg = mxGetDoubles(prhs[11]);
    P.sn = sg[0]; P.sw = sg[1]; P.sa = sg[2];
    if (P.model == 1) { P.sw = sg[0]; }
    const int N = (int)mxGetNumberOfElements(prhs[12]);
    if (P.model != 3 && (N < 16 || N % 16 || N > 16*MAXV)) mexErrMsgIdAndTxt("vus_fit_mex:nodes", "number of quadrature nodes must be 16, 32, 48 or 64");
    P.nV = P.model == 3 ? 0 : N/16;
    P.s = P.model == 3 ? nullptr : mxGetSingles(prhs[12]); P.w = P.model == 3 ? nullptr : mxGetSingles(prhs[13]); P.n0 = t1i - 1;
    const double* o = mxGetDoubles(prhs[14]);
    const int maxIter = (int)o[0]; const double tol = o[1], lam0 = o[2], cap = o[3]; const int nth = (int)o[4];

    plhs[0] = mxCreateDoubleMatrix(nv, P.nP, mxREAL); plhs[1] = mxCreateDoubleMatrix(nv, 1, mxREAL);
    plhs[2] = mxCreateDoubleMatrix(nv, 1, mxREAL);    plhs[3] = mxCreateDoubleMatrix(nv, 1, mxREAL);
    const bool wantAll = nlhs > 4;
    double* sso = nullptr;
    if (wantAll) { plhs[4] = mxCreateDoubleMatrix(nv, 1, mxREAL); sso = mxGetDoubles(plhs[4]); }
    const double nan = mxGetNaN();
    double *xo = mxGetDoubles(plhs[0]), *co = mxGetDoubles(plhs[1]), *io = mxGetDoubles(plhs[2]), *vo = mxGetDoubles(plhs[3]);

    // Voxels are handed out in small blocks, so threads that draw short fits simply take more of them
    const int nThr = std::max(1, std::min(nth, nv)), BLOCK = 32;
    std::atomic<int> nextVox(0);
    std::vector<float> buf((size_t)2*nT*nThr);               // per-thread copy of one voxel's data
    auto worker = [&](int tid) {
        // fully decayed Gaussians would otherwise become denormals, which are very slow
        _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
        _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
        float *dr = buf.data() + (size_t)2*nT*tid, *di = dr + nT;
        for (int v0 = nextVox.fetch_add(BLOCK); v0 < nv; v0 = nextVox.fetch_add(BLOCK)) {
            for (int vi = v0; vi < std::min(v0 + BLOCK, nv); ++vi) {
                Prob Q = P;
                int lst = std::min((int)last[vi], nT);
                Q.L = lst - t1i + 1;
                double X[7], LB[7], UB[7]; int fr[7], nf = 0;
                for (int i = 0; i < Q.nP; ++i) {
                    double l = lb[vi + (size_t)i*nv], u = ub[vi + (size_t)i*nv];
                    LB[i] = l/xs[i]; UB[i] = u/xs[i];
                    double x = x0[vi + (size_t)i*nv]/xs[i], d = std::min(1e-3*(UB[i]-LB[i]), 1e-3);
                    X[i] = std::min(std::max(x, LB[i] + d), UB[i] - d);
                    if (UB[i] > LB[i]) fr[nf++] = i;
                }
                double cost = nan; int it = 0; bool conv = false;
                const int nAll = nT - t1i + 1, nCopy = wantAll ? nAll : std::max(Q.L, 0);
                for (int l = 0; l < nCopy; ++l) { size_t j = vi + (size_t)(t1i - 1 + l)*nv; dr[l] = Dr[j]; di[l] = Di[j]; }
                if (Q.L > 0 && Q.model == 3) {
                    fitVox<3,false>(Q, X, LB, UB, xs, dr, di, fr, nf, maxIter, tol, lam0, cap, cost, it, conv);
                } else if (Q.L > 0) {
                    const int ik = Q.nP - 2, ia = Q.nP - 1;
                    const bool ka = UB[ik] > LB[ik] || UB[ia] > LB[ia];
                    if (Q.model == 1) {
                        if (ka) fitVox<1,true >(Q, X, LB, UB, xs, dr, di, fr, nf, maxIter, tol, lam0, cap, cost, it, conv);
                        else    fitVox<1,false>(Q, X, LB, UB, xs, dr, di, fr, nf, maxIter, tol, lam0, cap, cost, it, conv);
                    } else {
                        if (ka) fitVox<2,true >(Q, X, LB, UB, xs, dr, di, fr, nf, maxIter, tol, lam0, cap, cost, it, conv);
                        else    fitVox<2,false>(Q, X, LB, UB, xs, dr, di, fr, nf, maxIter, tol, lam0, cap, cost, it, conv);
                    }
                }
                const bool fitted = !std::isnan(cost);                // empty window or non-finite start: keep x0
                for (int i = 0; i < Q.nP; ++i) xo[vi + (size_t)i*nv] = fitted ? X[i]*xs[i] : x0[vi + (size_t)i*nv];
                co[vi] = cost; io[vi] = it; vo[vi] = conv;
                if (wantAll) {                                        // residual of the returned x over all lags
                    double phys[7]; Acc R;
                    for (int i = 0; i < Q.nP; ++i) phys[i] = xo[vi + (size_t)i*nv];
                    Q.L = nAll;
                    if (Q.model == 1)      evalVox<1,false>(Q, phys, dr, di, fr, 0, xs, R);
                    else if (Q.model == 2) evalVox<2,false>(Q, phys, dr, di, fr, 0, xs, R);
                    else                   evalVox<3,false>(Q, phys, dr, di, fr, 0, xs, R);
                    sso[vi] = R.cost;
                }
            }
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < nThr; ++t) pool.emplace_back(worker, t);
    for (auto& t : pool) t.join();
}

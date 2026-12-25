package sa.evolution.speciation;

/**
 * The normaliser of the fossilized birth-death density with the origin integrated out: with the
 * origin T given the (improper) uniform prior on (0, infinity), and the process conditioned on
 * leaving exactly n samples with at least one sample at the present,
 * <pre>
 *   Z_n = &#8747;_0^&#8734; P_T(n samples, at least one at the present) dT .
 * </pre>
 * Its generating function is (PhyloLean, CODEPhylo/phylolean#39: tsum_fbdTaxaNorm)
 * <pre>
 *   &#931;_n z^n Z_n = (1 / lambda) log((1 + c2_0(z)) / (1 + c2(z))),
 * </pre>
 * c2(z) being c2 at (lambda, mu + r psi z, psi (1 - z), rho (1 - z)) and c2_0(z) the same with rho in
 * place of rho (1 - z). With Q(z) = c1(z)^2 = (a + b z)^2 + 4 lambda psi (1 - z), a = lambda - mu - psi,
 * b = psi (1 - r), N(z) = a - 2 lambda rho + (b + 2 lambda rho) z and N0(z) = a - 2 lambda rho + b z,
 * 1 + c2 = (sqrt Q - N) / sqrt Q, so the right side is (1 / lambda) log(d0 / d), d = sqrt Q - N,
 * d0 = sqrt Q - N0, and
 * <pre>
 *   Z_n = [z^(n-1)] (d0'/d0 - d'/d) / (lambda n).
 * </pre>
 * The roots of Q are real and positive (the smaller, zb, is beyond 1), so sqrt Q is analytic on the
 * unit disc and its coefficients follow from Q s' = Q' s / 2 by a three-term recurrence, which is
 * stable (the wanted solution dominates).
 * <p>
 * <b>The algorithm, O(n).</b> Since (sqrt Q - N)(sqrt Q + N) = Q - N^2 = 4 lambda (1 - z) L1(z) and
 * Q - N0^2 = 4 lambda L0(z), with L0 and L1 linear, d'/d = (Q'/2 - N N' + N s' - N' s) / (Q - N^2):
 * a series computed in O(n), divided by linear factors. A root of a factor is either a zero of d (a
 * singularity of d'/d) or a zero of sqrt Q + N, where the numerator vanishes too. Dividing by the
 * factor of such a spurious root inside the radius of convergence with the forward recurrence is
 * unstable (the error grows like |root|^-k), so that division runs backward, from a few dozen terms
 * beyond n, where it is stable. Each series is computed in z = R w, R its own radius of convergence, so
 * that its coefficients are of polynomial size in n and neither overflow nor underflow.
 * <p>
 * <b>Accuracy.</b> Multiplying by sqrt Q + N, of size lambda |L| / S (S = lambda + mu + psi), the
 * O(n) form computes a term to about kappa n EPS of its size, kappa = S^2 / (4 lambda |L|), and the
 * difference of the two terms loses another factor of up to S / (lambda rho) (d0 - d = 2 lambda rho z).
 * When this bound exceeds TARGET of the result, everything is recomputed in double-double arithmetic
 * (about 32 digits), the subtraction included, which costs about ten times as much. At mu = 0,
 * rho = 1, r = 0, Q - N0^2 vanishes identically: then d0 = 2 sqrt Q and d0'/d0 = Q' / (2 Q) exactly.
 * Direct series division of d (O(n^2); d(0) = c1 (1 + c2) is well away from zero) remains only as a
 * last resort, for rates closer to that corner than double-double can resolve.
 */
public final class ExtantSampleCountNormaliser {

    private ExtantSampleCountNormaliser() {
    }

    static final double EPS = Math.ulp(1.0);
    static final double DD_EPS = EPS * EPS;
    /** The relative accuracy required of Z_n. */
    static final double TARGET = 1e-12;
    /** -log(EPS) with a margin, and its double-double counterpart: terms beyond n for a backward division. */
    static final double LOG_INV_EPS = 37.0;
    static final double LOG_INV_DD_EPS = 74.0;

    /** Which arithmetic computed the last result (for tests and diagnostics): 0 double, 1 double-double, 2 O(n^2). */
    static int lastPath;

    /**
     * log Z_n.
     *
     * @param n      the number of samples, at least 1
     * @param lambda birth rate, positive
     * @param mu     death rate, nonnegative
     * @param psi    sampling rate, nonnegative
     * @param rho    sampling probability at the present, in (0, 1]
     * @param r      removal probability on sampling, in [0, 1]
     * @return log Z_n, or negative infinity if it is zero or cannot be computed
     */
    public static double logZ(int n, double lambda, double mu, double psi, double rho, double r) {
        return logZ(n, lambda, mu, psi, rho, r, 0);
    }

    /** As logZ; path 1 forces double-double arithmetic, path 2 the O(n^2) division (for tests). */
    static double logZ(int n, double lambda, double mu, double psi, double rho, double r, int path) {
        if (n < 1 || !(lambda > 0) || !(rho > 0 && rho <= 1) || !(mu >= 0) || !(psi >= 0) || !(r >= 0 && r <= 1)) {
            return Double.NEGATIVE_INFINITY;
        }
        Setup p = new Setup(n, lambda, mu, psi, rho, r);
        double zt;
        if (path == 0) {
            double hD = p.logDerD();
            double h0 = p.logDer0();
            zt = h0 * p.w0 - hD * p.wD;
            double bound = EPS * n * (p.kD * p.wD * Math.max(1, Math.abs(hD)) + p.k0 * p.w0 * Math.max(1, Math.abs(h0)));
            if (Double.isFinite(zt) && bound <= TARGET * Math.abs(zt)) {
                lastPath = 0;
                return p.finish(zt);
            }
        }
        if (path <= 1) {
            DD[] h = p.logDerDD();
            DD z = h[1].mul(p.weightDD(p.r0)).sub(h[0].mul(p.weightDD(p.rD)));
            double bound = DD_EPS * n * (p.kD * p.wD * Math.max(1, Math.abs(h[0].hi))
                    + p.k0 * p.w0 * Math.max(1, Math.abs(h[1].hi)));
            zt = z.hi;
            if (path == 1 || Double.isFinite(zt) && bound <= TARGET * Math.abs(zt)) {
                lastPath = 1;
                return p.finish(zt);
            }
        }
        lastPath = 2;
        zt = p.logDerQuadratic(p.n0, p.r0) * p.w0 - p.logDerQuadratic(p.nd, p.rD) * p.wD;
        return p.finish(zt);
    }

    /** The coefficients of the problem, the radii, the weights and the conditioning of the two terms. */
    private static final class Setup {
        final int n;
        final double lambda, mu, psi, rho, r;
        final double a, b, q0, q1, q2, zb, c, e0, nd, n0;
        final double[][] facD, fac0;
        final double rD, r0, rMin, wD, w0, kD, k0;
        /** mu = 0, rho = 1, r = 0: Q - N0^2 = 0 and d0 = 2 sqrt Q */
        final boolean corner;

        Setup(int n, double lambda, double mu, double psi, double rho, double r) {
            this.n = n;
            this.lambda = lambda;
            this.mu = mu;
            this.psi = psi;
            this.rho = rho;
            this.r = r;
            a = lambda - mu - psi;
            b = psi * (1 - r);
            q0 = a * a + 4 * lambda * psi;
            q1 = 2 * a * b - 4 * lambda * psi;
            q2 = b * b;
            zb = smallerRoot(q0, q1, q2);
            c = a - 2 * lambda * rho;
            e0 = rho * a - lambda * rho * rho + psi;
            // d: N = c + nd z, Q - N^2 = 4 lambda (1 - z) L1;  d0: N0 = c + n0 z, Q - N0^2 = 4 lambda L0
            nd = b + 2 * lambda * rho;
            n0 = b;
            corner = mu == 0 && rho == 1 && r == 0;
            facD = new double[][]{{1, -1}, {e0, rho * b + lambda * rho * rho}};
            fac0 = corner ? new double[0][] : new double[][]{{e0, rho * b - psi}};
            rD = radius(c, nd, facD, zb);
            r0 = radius(c, n0, fac0, zb);
            // Z_n lambda n = h0 r0^-n - hD rD^-n = rMin^-n (h0 w0 - hD wD)
            rMin = Math.min(rD, r0);
            wD = Math.pow(rMin / rD, n);
            w0 = Math.pow(rMin / r0, n);
            double s = lambda + mu + psi;
            double sizeD = Math.max(Math.abs(e0), Math.abs(facD[1][1]) * rD);
            double size0 = corner ? 0 : Math.max(Math.abs(e0), Math.abs(fac0[0][1]) * r0);
            kD = s * s / (4 * lambda * sizeD);
            k0 = corner ? 1 : size0 == 0 ? Double.POSITIVE_INFINITY : s * s / (4 * lambda * size0);
        }

        /** (rMin / R)^n in double-double, by repeated squaring. */
        DD weightDD(double R) {
            if (R == rMin) {
                return DD.of(1);
            }
            DD x = DD.of(rMin).div(DD.of(R)), y = DD.of(1);
            for (int e = n; e > 0; e >>= 1) {
                if ((e & 1) == 1) {
                    y = y.mul(x);
                }
                x = x.mul(x);
            }
            return y;
        }

        double finish(double zt) {
            if (!(zt > 0)) {
                return Double.NEGATIVE_INFINITY;
            }
            return Math.log(zt / (lambda * n)) - n * Math.log(rMin);
        }

        double logDerD() {
            return logDerLinear(nd, facD, rD);
        }

        double logDer0() {
            return corner ? logDerCorner() : logDerLinear(n0, fac0, r0);
        }

        /** The number of terms beyond n for a backward division by each factor (0: forward). */
        int[] plan(double n1, double[][] factors, double R, double logInvEps) {
            int[] back = new int[factors.length];
            for (int i = 0; i < factors.length; i++) {
                double al = factors[i][0], be = factors[i][1];
                if (be == 0) {
                    continue;
                }
                double z = -al / be;
                boolean genuine = Math.abs(z) < zb && c + n1 * z > 0;
                if (!genuine && Math.abs(z) < R) {
                    int m = z == 0 ? 1 : (int) Math.ceil(logInvEps / Math.log(R / Math.abs(z)));
                    back[i] = m <= 10 * n ? m : 0;
                }
            }
            return back;
        }

        /**
         * [w^(n-1)] (d/dw) log d, d = sqrt Q - (c + n1 z), z = R w, in O(n): the series
         * (Q'/2 - N N' + N s' - N' s) / (4 lambda) divided by the linear factors of (Q - N^2) / (4 lambda).
         */
        double logDerLinear(double n1, double[][] factors, double R) {
            int[] back = plan(n1, factors, R, LOG_INV_EPS);
            int K = n + 2;
            for (int m : back) {
                K += m;
            }
            double Q1 = q1 * R, Q2 = q2 * R * R;
            double[] s = sqrtSeries(q0, Q1, Q2, K);
            double m1 = n1 * R;
            double[] u = new double[K + 1];
            double scale = 1 / (4 * lambda);
            for (int k = 0; k <= K; k++) {
                u[k] = (c * (k + 1) * s[k + 1] + m1 * (k - 1) * s[k]) * scale;
            }
            u[0] += (Q1 / 2 - c * m1) * scale;
            u[1] += (Q2 - m1 * m1) * scale;
            int length = K + 1;
            double[] h = new double[K + 1];
            for (int i = 0; i < factors.length; i++) {
                double al = factors[i][0], be = factors[i][1] * R;
                if (back[i] == 0) {
                    h[0] = u[0] / al;
                    for (int k = 1; k < length; k++) {
                        h[k] = (u[k] - be * h[k - 1]) / al;
                    }
                } else {
                    h[length - 1] = 0;
                    for (int k = length - 1; k > 0; k--) {
                        h[k - 1] = (u[k] - al * h[k]) / be;
                    }
                    length -= back[i];
                }
                double[] t = u;
                u = h;
                h = t;
            }
            return u[n - 1];
        }

        /** At the corner, d0'/d0 = Q' / (2 Q): forward division by Q, whose roots are at least r0 = zb. */
        double logDerCorner() {
            double Q1 = q1 * r0, Q2 = q2 * r0 * r0;
            double[] h = new double[n];
            for (int k = 0; k < n; k++) {
                double num = k == 0 ? Q1 / 2 : k == 1 ? Q2 : 0;
                num -= (k >= 1 ? Q1 * h[k - 1] : 0) + (k >= 2 ? Q2 * h[k - 2] : 0);
                h[k] = num / q0;
            }
            return h[n - 1];
        }

        /** Both coefficients, {d, d0}, in double-double arithmetic. */
        DD[] logDerDD() {
            DD lam = DD.of(lambda), rh = DD.of(rho);
            DD aa = DD.of(lambda).sub(DD.of(mu)).sub(DD.of(psi));
            DD bb = DD.of(psi).mul(DD.of(1).sub(DD.of(r)));
            DD lp4 = lam.mul(DD.of(psi)).mul(4);
            DD Q0 = aa.mul(aa).add(lp4);
            DD Q1 = aa.mul(bb).mul(2).sub(lp4);
            DD Q2 = bb.mul(bb);
            DD cc = aa.sub(lam.mul(rh).mul(2));
            DD lr2 = lam.mul(rh).mul(rh);
            DD ee = rh.mul(aa).sub(lr2).add(DD.of(psi));
            DD nD = bb.add(lam.mul(rh).mul(2));
            DD[][] fD = {{DD.of(1), DD.of(-1)}, {ee, rh.mul(bb).add(lr2)}};
            DD hD = logDerLinearDD(Q0, Q1, Q2, cc, nD, fD, nd, facD, rD, lam);
            DD h0;
            if (corner) {
                h0 = logDerCornerDD(Q0, Q1, Q2);
            } else {
                DD[][] f0 = {{ee, rh.mul(bb).sub(DD.of(psi))}};
                h0 = logDerLinearDD(Q0, Q1, Q2, cc, bb, f0, n0, fac0, r0, lam);
            }
            return new DD[]{hD, h0};
        }

        DD logDerLinearDD(DD Q0, DD Q1u, DD Q2u, DD cc, DD n1, DD[][] factors, double n1d, double[][] fd,
                          double R, DD lam) {
            int[] back = plan(n1d, fd, R, LOG_INV_DD_EPS);
            int K = n + 2;
            for (int m : back) {
                K += m;
            }
            DD RR = DD.of(R);
            DD Q1 = Q1u.mul(RR), Q2 = Q2u.mul(RR).mul(RR);
            DD[] s = sqrtSeriesDD(Q0, Q1, Q2, K);
            DD m1 = n1.mul(RR);
            DD scale = DD.of(1).div(lam.mul(4));
            DD[] u = new DD[K + 1];
            for (int k = 0; k <= K; k++) {
                u[k] = cc.mul(s[k + 1]).mul(k + 1).add(m1.mul(s[k]).mul(k - 1)).mul(scale);
            }
            u[0] = u[0].add(Q1.mul(0.5).sub(cc.mul(m1)).mul(scale));
            u[1] = u[1].add(Q2.sub(m1.mul(m1)).mul(scale));
            int length = K + 1;
            for (int i = 0; i < factors.length; i++) {
                DD al = factors[i][0], be = factors[i][1].mul(RR);
                DD[] h = new DD[length];
                if (back[i] == 0) {
                    h[0] = u[0].div(al);
                    for (int k = 1; k < length; k++) {
                        h[k] = u[k].sub(be.mul(h[k - 1])).div(al);
                    }
                } else {
                    h[length - 1] = DD.of(0);
                    for (int k = length - 1; k > 0; k--) {
                        h[k - 1] = u[k].sub(al.mul(h[k])).div(be);
                    }
                    length -= back[i];
                }
                u = h;
            }
            return u[n - 1];
        }

        DD logDerCornerDD(DD Q0, DD Q1u, DD Q2u) {
            DD RR = DD.of(r0);
            DD Q1 = Q1u.mul(RR), Q2 = Q2u.mul(RR).mul(RR);
            DD[] h = new DD[n];
            for (int k = 0; k < n; k++) {
                DD num = k == 0 ? Q1.mul(0.5) : k == 1 ? Q2 : DD.of(0);
                if (k >= 1) {
                    num = num.sub(Q1.mul(h[k - 1]));
                }
                if (k >= 2) {
                    num = num.sub(Q2.mul(h[k - 2]));
                }
                h[k] = num.div(Q0);
            }
            return h[n - 1];
        }

        /** The coefficient of d (n1 = nd) or d0 (n1 = n0) by direct series division, O(n^2). */
        double logDerQuadratic(double n1, double R) {
            double[] d = sqrtSeries(q0, q1 * R, q2 * R * R, n);
            d[0] -= c;
            d[1] -= n1 * R;
            double[] h = new double[n];
            double inv = 1 / d[0];
            for (int k = 0; k < n; k++) {
                double acc = (k + 1) * d[k + 1];
                for (int j = 0; j < k; j++) {
                    acc -= h[j] * d[k - j];
                }
                h[k] = acc * inv;
            }
            return h[n - 1];
        }
    }

    /** The smaller root of q0 + q1 z + q2 z^2 (real and positive for valid rates), or infinity. */
    static double smallerRoot(double q0, double q1, double q2) {
        if (q2 == 0) {
            return q1 < 0 ? -q0 / q1 : Double.POSITIVE_INFINITY;
        }
        double disc = Math.max(q1 * q1 - 4 * q2 * q0, 0);
        return 2 * q0 / (-q1 + Math.sqrt(disc));
    }

    /** The radius of convergence of d'/d: zb, or a nearer zero of d = sqrt Q - (c + n1 z). */
    private static double radius(double c, double n1, double[][] factors, double zb) {
        double R = zb;
        for (double[] f : factors) {
            if (f[1] != 0) {
                double z = -f[0] / f[1];
                if (Math.abs(z) < zb && c + n1 * z > 0 && z != 0) {
                    R = Math.min(R, Math.abs(z));
                }
            }
        }
        return Double.isFinite(R) ? R : 1.0;
    }

    /** sqrt(q0 + q1 w + q2 w^2) to w^(K+1). */
    private static double[] sqrtSeries(double q0, double q1, double q2, int K) {
        double[] s = new double[K + 2];
        s[0] = Math.sqrt(q0);
        s[1] = q1 * s[0] / (2 * q0);
        for (int m = 1; m <= K; m++) {
            s[m + 1] = -(q1 * (m - 0.5) * s[m] + q2 * (m - 2) * s[m - 1]) / (q0 * (m + 1));
        }
        return s;
    }

    private static DD[] sqrtSeriesDD(DD q0, DD q1, DD q2, int K) {
        DD[] s = new DD[K + 2];
        s[0] = q0.sqrt();
        s[1] = q1.mul(s[0]).div(q0.mul(2));
        for (int m = 1; m <= K; m++) {
            DD t = q1.mul(s[m]).mul(m - 0.5).add(q2.mul(s[m - 1]).mul(m - 2));
            s[m + 1] = t.div(q0.mul(m + 1)).neg();
        }
        return s;
    }

    /** A double-double number hi + lo, |lo| <= ulp(hi) / 2 (Dekker; Hida, Li and Bailey). */
    record DD(double hi, double lo) {

        static DD of(double x) {
            return new DD(x, 0);
        }

        private static DD quickTwoSum(double a, double b) {
            double s = a + b;
            return new DD(s, b - (s - a));
        }

        DD add(DD y) {
            double s = hi + y.hi;
            double bb = s - hi;
            double e = (hi - (s - bb)) + (y.hi - bb) + lo + y.lo;
            return quickTwoSum(s, e);
        }

        DD neg() {
            return new DD(-hi, -lo);
        }

        DD sub(DD y) {
            return add(y.neg());
        }

        DD mul(DD y) {
            double p = hi * y.hi;
            double e = Math.fma(hi, y.hi, -p) + (hi * y.lo + lo * y.hi);
            return quickTwoSum(p, e);
        }

        DD mul(double y) {
            double p = hi * y;
            double e = Math.fma(hi, y, -p) + lo * y;
            return quickTwoSum(p, e);
        }

        DD div(DD y) {
            double q1 = hi / y.hi;
            DD r = sub(y.mul(q1));
            double q2 = r.hi / y.hi;
            r = r.sub(y.mul(q2));
            double q3 = r.hi / y.hi;
            return quickTwoSum(q1, q2).add(of(q3));
        }

        DD sqrt() {
            if (hi <= 0) {
                return of(0);
            }
            double x = Math.sqrt(hi);
            DD r = sub(of(x).mul(x));
            return quickTwoSum(x, r.hi / (2 * x));
        }
    }
}

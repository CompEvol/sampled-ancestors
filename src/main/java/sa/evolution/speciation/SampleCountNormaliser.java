package sa.evolution.speciation;

/**
 * The probability that a birth-death-sampling process started by a bifurcation at time R before
 * the present leaves exactly n samples, with at least one sample on each side of the root:
 * <pre>
 *   Z_n(R) = [z^n] (G(z, R) - p0(R))^2,    G(z, R) = p0(R; lambda, mu + r psi z, psi (1 - z), rho (1 - z)),
 * </pre>
 * where p0(t; lambda, mu, psi, rho) is the probability that a lineage at time t leaves no sample,
 * and G(., R) is the probability generating function of the number of samples left by one lineage
 * at time R. Dividing the tree density conditioned on the root age and on a sample on each side
 * by Z_n / (1 - p0(R))^2 conditions it on the number of samples as well.
 * <p>
 * Z_n is the Cauchy integral (1/2 pi i) &#8750; (G(z) - p0)^2 z^{-n-1} dz over a circle of radius
 * rad, evaluated by the trapezoidal rule at M points (which is exact up to aliasing, the terms
 * Z_{n+jM} rad^{jM}), on nested grids so that doubling M reuses every point, and using the
 * conjugate symmetry of the integrand to evaluate only half of them. The radius is the saddle point
 * of (G(rad) - p0)^2 / rad^n on the real axis, so that the rounding error is small relative to Z_n
 * even when Z_n is very small (many samples and a young root, or few samples and an old one). M is
 * doubled until two estimates agree.
 * <p>
 * For n >= POLE_MIN_N that cost grows with n (the integrand peaks near the pole z_c of G, with a width
 * of about 1/n), so instead the dominant pole is subtracted. G is meromorphic (its poles are the zeros
 * of the entire function B), its nearest singularity is the real pole z_c (Pringsheim), and near it
 * f = A / (z_c - z)^2 + C / (z_c - z) + (analytic), which contributes exactly
 * A (n + 1) z_c^{-n-2} + C z_c^{-n-1}. A and C come from a small circle around z_c, and the remainder
 * from a circle just beyond z_c, after a winding-number check that no other pole lies inside it.
 * Neither depends on n, so the cost is constant (about 0.03 ms). If the check fails, the saddle
 * point is used.
 * <p>
 * The generating function, the coefficient formula and the law it normalises are proved in
 * PhyloLean (CODEPhylo/phylolean: hasSum_bdsrRoot_count_closed, hasSum_fbdNorm, fbdLaw).
 */
public final class SampleCountNormaliser {

    private SampleCountNormaliser() {
    }

    /** Smallest radius searched: below it G - p0 loses relative precision to cancellation. */
    static final double MIN_RADIUS = 0.05;
    /** Largest log radius searched above 1. */
    static final double MAX_LOG_RADIUS = 6.0;
    static final double TOLERANCE = 1e-10;
    static final int MAX_POINTS = 1 << 20;

    /**
     * log Z_n(R).
     *
     * @param n      the number of samples, at least 2
     * @param lambda birth rate, positive
     * @param mu     death rate, nonnegative
     * @param psi    sampling rate, positive
     * @param rho    sampling probability at the present, in [0, 1]
     * @param r      removal probability on sampling, in [0, 1]
     * @param R      the root age, positive
     * @return log Z_n(R), or negative infinity if it cannot be computed
     */
    public static double logZ(int n, double lambda, double mu, double psi, double rho, double r, double R) {
        return logZ(n, lambda, mu, psi, rho, r, R, true);
    }

    /** As logZ; with usePole false the pole method is skipped, as when its check fails (for tests). */
    static double logZ(int n, double lambda, double mu, double psi, double rho, double r, double R,
                       boolean usePole) {
        if (n < 2 || !(R > 0) || !(lambda > 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        final double p0 = p0(lambda, mu, psi, rho, R, 0.0, 0.0, r)[0];

        // large n: subtract the dominant pole (constant cost in n); if it cannot be done safely, or for
        // small n, the contour integral at the saddle point below
        double[] pole = poleLogRadius(lambda, mu, psi, rho, r, R, p0);
        if (usePole && n >= POLE_MIN_N && pole[1] > 0) {
            double lz = logZByPole(n, lambda, mu, psi, rho, r, R, p0, Math.exp(pole[0]));
            if (!Double.isNaN(lz)) {
                return lz;
            }
        }

        // the saddle point on the real axis: x = log(rad) minimises h(x) = log f(e^x) - n x, which is
        // convex where the power series f = (G - p0)^2 (nonnegative coefficients) converges
        final double x = saddleLogRadius(n, lambda, mu, psi, rho, r, R, p0);
        double xr = x;
        // the point z = rad on the real axis is on the grid: at rad = 1 the closed form is 0/0 when
        // lambda = mu + r psi, so move off 1 (any radius gives the same integral)
        if (Math.abs(xr) < 1e-9) {
            xr = -1e-6;
        }
        final double rad = Math.exp(xr);

        // trapezoidal sums on nested grids theta_k = 2 pi k / M: doubling M only adds the odd points
        int M = 64;
        double sum = gridSum(lambda, mu, psi, rho, r, R, p0, n, rad, M, false);
        double e1 = sum / M;
        double e2;
        while (true) {
            sum += gridSum(lambda, mu, psi, rho, r, R, p0, n, rad, 2 * M, true);
            M *= 2;
            e2 = sum / M;
            if (Math.abs(e2 - e1) <= TOLERANCE * Math.abs(e2) || M >= MAX_POINTS) {
                break;
            }
            e1 = e2;
        }
        final double x0 = xr;
        if (!(e2 > 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        return Math.log(e2) - n * x0;
    }

    /**
     * The log of the contour radius: the minimiser of h(x) = log f(e^x) - n x over
     * [log MIN_RADIUS, x_pole), where x_pole is the first singularity of f on the positive real axis.
     * f is a power series with nonnegative coefficients there, so h is convex and tends to +infinity
     * at the singularity: the minimiser is unique and found by golden-section search.
     */
    static double saddleLogRadius(int n, double lambda, double mu, double psi, double rho, double r, double R,
                                  double p0) {
        double a = Math.log(MIN_RADIUS);
        double b = poleLogRadius(lambda, mu, psi, rho, r, R, p0)[0];
        final double g = (Math.sqrt(5) - 1) / 2;
        for (int i = 0; i < 300 && b - a > 1e-12; i++) {
            double c = b - g * (b - a);
            double d = a + g * (b - a);
            if (h(lambda, mu, psi, rho, r, R, p0, n, c) < h(lambda, mu, psi, rho, r, R, p0, n, d)) {
                b = d;
            } else {
                a = c;
            }
        }
        return (a + b) / 2;
    }

    /**
     * The first singularity of f on the positive real axis, a pole z_c of G (which is also the radius
     * of convergence of its Taylor series, by Pringsheim's theorem): {log of the largest radius found
     * below it, 1 if a pole was found below e^MAX_LOG_RADIUS, 0 otherwise}. Found by stepping out and
     * bisecting on the sign of G - p0, which is positive and increasing below the pole and changes
     * sign across it.
     */
    static double[] poleLogRadius(double lambda, double mu, double psi, double rho, double r, double R,
                                  double p0) {
        // the upper end: the first singularity of f on the positive real axis (a pole of G, where
        // h -> +infinity), found by stepping out and then bisecting; capped at MAX_LOG_RADIUS
        double lo = 0.0;
        double flo = gReal(lambda, mu, psi, rho, r, R, p0, 0.0);
        double hi = Double.NaN;
        while (lo < MAX_LOG_RADIUS) {
            double x = lo + 0.05;
            if (valid(lambda, mu, psi, rho, r, R, p0, x, flo)) {
                lo = x;
                flo = gReal(lambda, mu, psi, rho, r, R, p0, x);
            } else {
                hi = x;
                break;
            }
        }
        if (!Double.isNaN(hi)) {
            for (int i = 0; i < 60; i++) {
                double mid = (lo + hi) / 2;
                if (valid(lambda, mu, psi, rho, r, R, p0, mid, flo)) {
                    lo = mid;
                    flo = gReal(lambda, mu, psi, rho, r, R, p0, mid);
                } else {
                    hi = mid;
                }
            }
        }
        return new double[]{lo, Double.isNaN(hi) ? 0 : 1};
    }

    /**
     * G - p0 at radius e^x is finite, real, positive and larger than gPrev. Inside the disc of
     * convergence G - p0 = sum_{i >= 1} q_i z^i is positive and increasing on the positive real axis;
     * past a simple pole it changes sign, which is how the pole is detected (its square does not).
     */
    private static boolean valid(double lambda, double mu, double psi, double rho, double r, double R,
                                 double p0, double x, double gPrev) {
        double[] G = p0(lambda, mu, psi, rho, R, Math.exp(x), 0.0, r);
        double g = G[0] - p0;
        return Double.isFinite(g) && Math.abs(G[1]) <= 1e-12 * Math.abs(g) && g > gPrev;
    }

    private static double gReal(double lambda, double mu, double psi, double rho, double r, double R,
                                double p0, double x) {
        return p0(lambda, mu, psi, rho, R, Math.exp(x), 0.0, r)[0] - p0;
    }

    /**
     * The sum over k of Re(f(z_k) e^{-i n theta_k}), z_k = rad e^{i theta_k}, theta_k = 2 pi k / M, over all
     * k (oddOnly = false) or the odd k only (the points that doubling a grid of M / 2 adds). Since
     * f(conj z) = conj f(z), the terms at k and M - k are equal, so only half are evaluated.
     */
    static double gridSum(double lambda, double mu, double psi, double rho, double r, double R,
                          double p0, int n, double rad, int M, boolean oddOnly) {
        double sum = 0.0;
        int step = oddOnly ? 2 : 1;
        for (int k = oddOnly ? 1 : 0; k <= M / 2; k += step) {
            double theta = 2 * Math.PI * k / M;
            double[] v = f(lambda, mu, psi, rho, r, R, p0, rad * Math.cos(theta), rad * Math.sin(theta));
            double phase = n * theta;
            double term = v[0] * Math.cos(phase) + v[1] * Math.sin(phase);
            // k = 0 and k = M / 2 are their own conjugates
            sum += (k == 0 || k == M / 2) ? term : 2 * term;
        }
        return sum;
    }

    /** Below this n the saddle-point method is used: it is cheap there. */
    static final int POLE_MIN_N = 40;
    /** Points of the small and the large circle of the pole method (doubled until they agree). */
    static final int POLE_POINTS = 64;
    static final int POLE_MAX_POINTS = 1 << 12;

    /**
     * log Z_n with the dominant pole subtracted. Near z_c, f = (G - p0)^2 = A / (z_c - z)^2 + C / (z_c - z)
     * + (analytic), so [z^n] f = A (n + 1) z_c^{-n-2} + C z_c^{-n-1} + [z^n] (remainder), the remainder
     * analytic in |z| < |z_2|, z_2 the next pole. A and C are contour integrals on a small circle around
     * z_c; the remainder's coefficient is a contour integral on |z| = z_c (1 + delta / 2), after
     * checking, by the winding number of B on |z| = z_c (1 + delta), that z_c is the only pole there.
     * The cost does not grow with n. Returns NaN if the check fails for every delta tried.
     */
    static double logZByPole(int n, double lambda, double mu, double psi, double rho, double r, double R,
                             double p0, double zc) {
        for (double delta = 0.5; delta >= 1.0 / 64; delta /= 2) {
            int count = zerosInside(lambda, mu, psi, rho, r, R, zc * (1 + delta));
            if (count != 1) {
                continue;
            }
            // principal part: A = (1/2 pi i) oint f (z - z_c) dz, C = -(1/2 pi i) oint f dz, on |z - z_c| = eps
            double eps = zc * delta / 4;
            double[] AC = principalPart(lambda, mu, psi, rho, r, R, p0, zc, eps);
            if (AC == null) {
                continue;
            }
            double A = AC[0], C = AC[1];
            // remainder on |z| = rho2: (1/M) sum rem(z_k) e^{-i n theta_k} rho2^{-n}; scaled by z_c^n
            double rho2 = zc * (1 + delta / 2);
            double logScale = n * Math.log(zc / rho2);  // log (z_c / rho2)^n, very negative for large n
            double rem = 0;
            if (logScale > -745) {
                int M = POLE_POINTS;
                double sum = remainderGridSum(lambda, mu, psi, rho, r, R, p0, zc, A, C, n, rho2, M, false);
                double e1 = sum / M, e2;
                while (true) {
                    sum += remainderGridSum(lambda, mu, psi, rho, r, R, p0, zc, A, C, n, rho2, 2 * M, true);
                    M *= 2;
                    e2 = sum / M;
                    if (Math.abs(e2 - e1) <= 1e-12 * (Math.abs(e2) + Math.abs(A) + Math.abs(C)) || M >= POLE_MAX_POINTS) {
                        break;
                    }
                    e1 = e2;
                }
                rem = e2 * Math.exp(logScale);
            }
            // Z_n z_c^n = A (n + 1) / z_c^2 + C / z_c + rem
            double scaled = A * (n + 1) / (zc * zc) + C / zc + rem;
            if (!(scaled > 0)) {
                return Double.NaN;
            }
            return Math.log(scaled) - n * Math.log(zc);
        }
        return Double.NaN;
    }

    /** {A, C} by the trapezoidal rule on |z - z_c| = eps, doubled until two estimates agree; null if not. */
    private static double[] principalPart(double lambda, double mu, double psi, double rho, double r, double R,
                                          double p0, double zc, double eps) {
        double[] prev = null;
        for (int M = 32; M <= 1024; M *= 2) {
            double Ar = 0, Cr = 0;
            for (int k = 0; k < M; k++) {
                double theta = 2 * Math.PI * (k + 0.5) / M;
                double wr = eps * Math.cos(theta), wi = eps * Math.sin(theta);   // z - z_c
                double[] v = f(lambda, mu, psi, rho, r, R, p0, zc + wr, wi);
                // (1/2 pi i) oint g dz = (1/M) sum g(z_k) (z_k - z_c)
                double[] gw = mul(v[0], v[1], wr, wi);          // f (z - z_c)
                double[] gww = mul(gw[0], gw[1], wr, wi);       // f (z - z_c)^2
                Ar += gww[0];
                Cr -= gw[0];
            }
            double[] cur = {Ar / M, Cr / M};
            if (prev != null && Math.abs(cur[0] - prev[0]) <= 1e-12 * Math.abs(cur[0])
                    && Math.abs(cur[1] - prev[1]) <= 1e-12 * (Math.abs(cur[1]) + Math.abs(cur[0]) / eps)) {
                return cur;
            }
            prev = cur;
        }
        return null;
    }

    /** As gridSum, for the remainder f - A / (z_c - z)^2 - C / (z_c - z). */
    private static double remainderGridSum(double lambda, double mu, double psi, double rho, double r, double R,
                                           double p0, double zc, double A, double C, int n, double rad, int M,
                                           boolean oddOnly) {
        double sum = 0.0;
        int step = oddOnly ? 2 : 1;
        for (int k = oddOnly ? 1 : 0; k <= M / 2; k += step) {
            double theta = 2 * Math.PI * k / M;
            double zr = rad * Math.cos(theta), zi = rad * Math.sin(theta);
            double[] v = f(lambda, mu, psi, rho, r, R, p0, zr, zi);
            double[] w = {zc - zr, -zi};                              // z_c - z
            double[] inv = div(1, 0, w[0], w[1]);                     // 1 / (z_c - z)
            double[] inv2 = mul(inv[0], inv[1], inv[0], inv[1]);
            double remr = v[0] - A * inv2[0] - C * inv[0];
            double remi = v[1] - A * inv2[1] - C * inv[1];
            double phase = n * theta;
            double term = remr * Math.cos(phase) + remi * Math.sin(phase);
            sum += (k == 0 || k == M / 2) ? term : 2 * term;
        }
        return sum;
    }

    /**
     * The number of zeros of the entire function B inside |z| = rad: its winding number on the circle,
     * sampled finely enough that no step of its argument exceeds pi / 2. -1 if B vanishes on the circle
     * or the sampling cannot resolve it.
     */
    static int zerosInside(double lambda, double mu, double psi, double rho, double r, double R, double rad) {
        for (int M = 256; M <= 1 << 14; M *= 2) {
            double total = 0;
            boolean ok = true;
            double[] b0 = B(lambda, mu, psi, rho, R, rad, 0.0, r);
            double prevArg = Math.atan2(b0[1], b0[0]);
            for (int k = 1; k <= M && ok; k++) {
                double theta = 2 * Math.PI * k / M;
                double[] b = B(lambda, mu, psi, rho, R, rad * Math.cos(theta), rad * Math.sin(theta), r);
                if (!(Double.isFinite(b[0]) && Double.isFinite(b[1])) || (b[0] == 0 && b[1] == 0)) {
                    return -1;
                }
                double arg = Math.atan2(b[1], b[0]);
                double d = arg - prevArg;
                while (d > Math.PI) d -= 2 * Math.PI;
                while (d < -Math.PI) d += 2 * Math.PI;
                if (Math.abs(d) > Math.PI / 2) {
                    ok = false;
                }
                total += d;
                prevArg = arg;
            }
            if (ok) {
                return (int) Math.round(total / (2 * Math.PI));
            }
        }
        return -1;
    }

    /** Z_n rad^n by the trapezoidal rule at M points (for tests). */
    static double scaledCoefficient(double lambda, double mu, double psi, double rho, double r, double R,
                                    double p0, int n, double rad, int M) {
        return gridSum(lambda, mu, psi, rho, r, R, p0, n, rad, M, false) / M;
    }

    private static double h(double lambda, double mu, double psi, double rho, double r, double R,
                            double p0, int n, double x) {
        double[] v = f(lambda, mu, psi, rho, r, R, p0, Math.exp(x), 0.0);
        return v[0] > 0 && Double.isFinite(v[0]) ? Math.log(v[0]) - n * x : Double.POSITIVE_INFINITY;
    }

    /** (G(z) - p0)^2 at z = zr + i zi, as {re, im}. */
    static double[] f(double lambda, double mu, double psi, double rho, double r, double R,
                      double p0, double zr, double zi) {
        double[] G = p0(lambda, mu, psi, rho, R, zr, zi, r);
        double dr = G[0] - p0;
        double di = G[1];
        return new double[]{dr * dr - di * di, 2 * dr * di};
    }

    /**
     * The closed form p0(t; lambda, mu + r psi z, psi (1 - z), rho (1 - z)) at complex z = zr + i zi
     * as {re, im}:
     * <pre>
     *   c1 = sqrt((lambda - mu' - psi')^2 + 4 lambda psi'),  c2 = -(lambda - mu' - 2 lambda rho' - psi') / c1,
     *   B = e^{-c1 t / 2} (1 - c2) + e^{c1 t / 2} (1 + c2),  B' = c1 / 2 (e^{c1 t / 2} (1 + c2) - e^{-c1 t / 2} (1 - c2)),
     *   p0 = (lambda + mu' + psi' - 2 B' / B) / (2 lambda).
     * </pre>
     * The value does not depend on the branch of the square root. At z = 0 it is the usual p0(t), the
     * probability of no sample, which does not depend on r.
     */
    static double[] p0(double lambda, double mu, double psi, double rho, double t,
                       double zr, double zi, double r) {
        double[] v = closedForm(lambda, mu, psi, rho, t, zr, zi, r);
        return new double[]{v[0], v[1]};
    }

    /**
     * B(z) = e^{-c1 t / 2} (1 - c2) + e^{c1 t / 2} (1 + c2) = 2 cosh(c1 t / 2) + 2 (c1 c2) sinh(c1 t / 2) / c1,
     * at the substituted parameters, as {re, im}: an entire function of z (even in c1, and c1^2 and
     * c1 c2 are polynomials in z), whose zeros are the poles of G.
     */
    static double[] B(double lambda, double mu, double psi, double rho, double t,
                      double zr, double zi, double r) {
        double[] v = closedForm(lambda, mu, psi, rho, t, zr, zi, r);
        return new double[]{v[2], v[3]};
    }

    /** {Re p0, Im p0, Re B, Im B} at z = zr + i zi. */
    private static double[] closedForm(double lambda, double mu, double psi, double rho, double t,
                                       double zr, double zi, double r) {
        // mu' = mu + r psi z, psi' = psi (1 - z), rho' = rho (1 - z)
        double mur = mu + r * psi * zr, mui = r * psi * zi;
        double psr = psi * (1 - zr), psi_i = -psi * zi;
        double rhr = rho * (1 - zr), rhi = -rho * zi;
        // s = lambda - mu' - psi'
        double sr = lambda - mur - psr, si = -mui - psi_i;
        // c1^2 = s^2 + 4 lambda psi'
        double c1sr = sr * sr - si * si + 4 * lambda * psr;
        double c1si = 2 * sr * si + 4 * lambda * psi_i;
        double[] c1 = sqrt(c1sr, c1si);
        // c2 = -(lambda - mu' - 2 lambda rho' - psi') / c1
        double nr = -(lambda - mur - 2 * lambda * rhr - psr);
        double ni = -(-mui - 2 * lambda * rhi - psi_i);
        double[] c2 = div(nr, ni, c1[0], c1[1]);
        // e^{-c1 t / 2}, e^{c1 t / 2}
        double[] em = exp(-c1[0] * t / 2, -c1[1] * t / 2);
        double[] ep = exp(c1[0] * t / 2, c1[1] * t / 2);
        double[] om = {1 - c2[0], -c2[1]};
        double[] op = {1 + c2[0], c2[1]};
        double[] a1 = mul(em[0], em[1], om[0], om[1]);
        double[] a2 = mul(ep[0], ep[1], op[0], op[1]);
        double Br = a1[0] + a2[0], Bi = a1[1] + a2[1];
        double[] d = {a2[0] - a1[0], a2[1] - a1[1]};
        double[] dB = mul(c1[0] / 2, c1[1] / 2, d[0], d[1]);
        double[] q = div(dB[0], dB[1], Br, Bi);
        double pr = (lambda + mur + psr - 2 * q[0]) / (2 * lambda);
        double pi = (mui + psi_i - 2 * q[1]) / (2 * lambda);
        return new double[]{pr, pi, Br, Bi};
    }

    private static double[] mul(double ar, double ai, double br, double bi) {
        return new double[]{ar * br - ai * bi, ar * bi + ai * br};
    }

    private static double[] div(double ar, double ai, double br, double bi) {
        double den = br * br + bi * bi;
        return new double[]{(ar * br + ai * bi) / den, (ai * br - ar * bi) / den};
    }

    private static double[] exp(double ar, double ai) {
        double m = Math.exp(ar);
        return new double[]{m * Math.cos(ai), m * Math.sin(ai)};
    }

    /** The principal square root. */
    private static double[] sqrt(double ar, double ai) {
        double m = Math.hypot(ar, ai);
        double re = Math.sqrt((m + ar) / 2);
        double im = Math.copySign(Math.sqrt(Math.max(0, (m - ar) / 2)), ai);
        return new double[]{re, im};
    }
}

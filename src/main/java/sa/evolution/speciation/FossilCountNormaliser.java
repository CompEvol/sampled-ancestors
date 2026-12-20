package sa.evolution.speciation;

/**
 * The normaliser of the fossilized birth-death density given the number m of extant samples and the number k of
 * fossils, with the origin integrated out under the improper uniform prior on (0, infinity). The tree, including
 * the fossil ages and which fossils are sampled ancestors, stays random: observed fossil ages are data, and the
 * density at them includes their likelihood p(ages | m, k, rates).
 * <p>
 * With z marking the fossils, the probability that one lineage of age T leaves no extant sample and no fossil
 * marked otherwise is p0(T) at the rates (lambda, mu + r psi z, psi (1 - z), rho), so integrating over the origin
 * (CODEPhylo/phylolean#40)
 * <pre>
 *   Z_{k,m} = &#8747;_0^&#8734; P_T(k fossils, m extant samples) dT = [z^k] beta(z)^m / (lambda m),
 *   beta(z) = 2 lambda rho / D(z),   D(z) = c1(z) (1 + c2(z)) = sqrt(P(z)) - (A0 + A1 z - 2 lambda rho),
 *   P(z) = (A0 + A1 z)^2 + 4 lambda psi (1 - z),   A0 = lambda - mu - psi,   A1 = psi (1 - r).
 * </pre>
 * The density of a labelled tree, as {@link SABirthDeathModel} computes it, integrates over the fossil ages to
 * m! k! Z_{k,m}, which is the normaliser used.
 * <p>
 * The coefficient is computed with no cancellation. In z = zeta w, zeta the saddle point of beta(x)^m / x^k on the
 * real axis below the radius of convergence, D = D0 (1 - T(w)) where T has nonnegative coefficients; then
 * h = -log(1 - T) and exp(m h) follow by recurrences whose terms are all nonnegative. The cost is O(k^2).
 */
public final class FossilCountNormaliser {

    private FossilCountNormaliser() {
    }

    /**
     * log Z_{k,m}, the probability (integrated over the origin) of k fossils and m extant samples.
     *
     * @return log Z_{k,m}, negative infinity for invalid arguments
     */
    public static double logZ(int k, int m, double lambda, double mu, double psi, double rho, double r) {
        if (m < 1 || k < 0 || !(lambda > 0) || !(mu >= 0) || !(psi >= 0) || !(rho > 0 && rho <= 1)
                || !(r >= 0 && r <= 1) || (k > 0 && psi == 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        double a0 = lambda - mu - psi, a1 = psi * (1 - r);
        double p0 = a0 * a0 + 4 * lambda * psi, p1 = 2 * a0 * a1 - 4 * lambda * psi, p2 = a1 * a1;
        double c1 = Math.sqrt(p0);
        double d0 = c1 - (a0 - 2 * lambda * rho);
        double logBeta0 = Math.log(2 * lambda * rho / d0);
        if (k == 0) {
            return m * logBeta0 - Math.log(lambda * m);
        }
        if (k > 0 && a1 == 0 && p1 == 0) {
            return Double.NEGATIVE_INFINITY;
        }

        double zeta = Math.exp(saddleLogRadius(k, m, lambda, rho, a0, a1, p0, p1, p2));

        // S = sqrt(P(zeta w)), and D = D0 (1 - T)
        double q1 = p1 * zeta, q2 = p2 * zeta * zeta;
        double[] s = new double[k + 1];
        s[0] = c1;
        for (int j = 1; j <= k; j++) {
            double v = j == 1 ? q1 : j == 2 ? q2 : 0;
            for (int i = 1; i < j; i++) {
                v -= s[i] * s[j - i];
            }
            s[j] = v / (2 * c1);
        }
        double[] t = new double[k + 1];
        for (int j = 1; j <= k; j++) {
            t[j] = Math.max(0, -(s[j] - (j == 1 ? a1 * zeta : 0)) / d0);
        }
        // h = -log(1 - T): (1 - T) h' = T'
        double[] h = new double[k + 1];
        for (int j = 1; j <= k; j++) {
            double v = 0;
            for (int i = 1; i < j; i++) {
                v += t[i] * (j - i) * h[j - i];
            }
            h[j] = t[j] + v / j;
        }
        // f = exp(m h): j f_j = m sum_i i h_i f_(j-i); linear in f, so rescaled when large
        double[] f = new double[k + 1];
        f[0] = 1;
        double logScale = 0;
        for (int j = 1; j <= k; j++) {
            double v = 0;
            for (int i = 1; i <= j; i++) {
                v += i * h[i] * f[j - i];
            }
            f[j] = m * v / j;
            if (f[j] > 1e200) {
                for (int i = 0; i <= j; i++) {
                    f[i] *= 1e-200;
                }
                logScale += 200 * Math.log(10);
            }
        }
        if (!(f[k] > 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        return m * logBeta0 + Math.log(f[k]) + logScale - k * Math.log(zeta) - Math.log(lambda * m);
    }

    /** log of the radius minimising m log beta(x) - k log x below the radius of convergence of beta. */
    static double saddleLogRadius(int k, int m, double lambda, double rho, double a0, double a1,
                                  double p0, double p1, double p2) {
        // beta has nonnegative coefficients, so its nearest singularity is real and positive: a zero of P
        // (a branch point) or of D (a pole, where ell(z) = (P - L^2) / (4 lambda) = 0 and L > 0)
        double r0 = Double.POSITIVE_INFINITY;
        if (p2 > 0) {
            double disc = p1 * p1 - 4 * p2 * p0;
            if (disc >= 0) {
                for (double z : new double[]{(-p1 - Math.sqrt(disc)) / (2 * p2), (-p1 + Math.sqrt(disc)) / (2 * p2)}) {
                    if (z > 0) r0 = Math.min(r0, z);
                }
            }
        } else if (p1 < 0) {
            r0 = Math.min(r0, -p0 / p1);
        }
        double psi = (p0 - a0 * a0) / (4 * lambda);
        double den = psi - rho * a1;
        if (den != 0) {
            double z = (psi + rho * a0 - lambda * rho * rho) / den;
            if (z > 0 && a0 + a1 * z - 2 * lambda * rho > 0) r0 = Math.min(r0, z);
        }
        double hi = Double.isInfinite(r0) ? Math.log(1e6) : Math.log(r0) - 1e-12;
        double lo = hi - 40;
        // m log beta(e^x) - k x is convex in x
        for (int it = 0; it < 120; it++) {
            double a = lo + (hi - lo) * 0.381966, b = lo + (hi - lo) * 0.618034;
            if (objective(a, k, m, lambda, rho, a0, a1, p0, p1, p2) < objective(b, k, m, lambda, rho, a0, a1, p0, p1, p2)) {
                hi = b;
            } else {
                lo = a;
            }
        }
        return (lo + hi) / 2;
    }

    private static double objective(double x, int k, int m, double lambda, double rho, double a0, double a1,
                                    double p0, double p1, double p2) {
        double z = Math.exp(x);
        double p = Math.max(0, p0 + p1 * z + p2 * z * z);
        double d = Math.sqrt(p) - (a0 + a1 * z - 2 * lambda * rho);
        return d > 0 ? -m * Math.log(d) - k * x : Double.POSITIVE_INFINITY;
    }

    // ------------------------------------------------------------------------------------------------------------
    // Given the origin T or the root age R. With z marking the fossils and y the extant samples, the generating
    // function of one lineage of age t is G(z, y) = p0(t; lambda, mu + r psi z, psi (1 - z), rho (1 - y)), fractional
    // linear in y: G = a(z) + b(z) sum_(j>=1) u(z)^(j-1) y^j, with, at c1, c2 of those rates and rho' = rho,
    //   E = e^(-c1 t),  P0 = 1 + c2,  Q0 = 1 - c2,  D0 = P0 + E Q0,
    //   a = (lambda + mu' + psi')/(2 lambda) - c1 (P0 - E Q0) / (2 lambda D0),  b = 4 rho E / D0^2,  u = 2 lambda rho (1 - E) / (c1 D0).
    // Given the origin, the normaliser is [z^k y^m] G = [z^k] b u^(m-1); given the root age, with a sample on each side,
    // [z^k y^m] (G - p0(t))^2 = [z^k] b u^(m-2) (2 (a - p0) u + (m - 1) b) (m >= 2), [z^k] 2 (a - p0) b (m = 1). The z
    // coefficient is a contour integral on the circle through the saddle point of the integrand on the real axis, whose
    // coefficients are nonnegative: so it increases along the real axis up to the nearest singularity, which bounds the
    // search, and the trapezoidal rule is doubled until two estimates agree.
    // ------------------------------------------------------------------------------------------------------------

    /** log [z^k y^m] G(z, y, T): the probability that one lineage of age T leaves k fossils and m extant samples. */
    public static double logZOrigin(int k, int m, double lambda, double mu, double psi, double rho, double r, double T) {
        return logContour(k, m, lambda, mu, psi, rho, r, T, false);
    }

    /**
     * log [z^k y^m] (G(z, y, R) - p0(R))^2: the probability that the two sides of a root at age R leave k fossils and
     * m extant samples together, with at least one sample each.
     */
    public static double logZRoot(int k, int m, double lambda, double mu, double psi, double rho, double r, double R) {
        if (k + m < 2) {
            return Double.NEGATIVE_INFINITY;
        }
        return logContour(k, m, lambda, mu, psi, rho, r, R, true);
    }

    static final double MIN_RADIUS = 0.05;
    static final double TOLERANCE = 1e-12;
    static final int MAX_POINTS = 1 << 16;

    private static double logContour(int k, int m, double lambda, double mu, double psi, double rho, double r, double t,
                                     boolean root) {
        if (m < 1 || k < 0 || !(lambda > 0) || !(mu >= 0) || !(psi >= 0) || !(rho > 0 && rho <= 1)
                || !(r >= 0 && r <= 1) || (k > 0 && psi == 0) || !(t > 0) || Double.isInfinite(t)) {
            return Double.NEGATIVE_INFINITY;
        }
        double p0 = abu(0, 0, lambda, mu, psi, rho, r, t)[0];
        if (k == 0) {
            double[] v = logF(0, 0, lambda, mu, psi, rho, r, t, m, root, p0);
            return v[0];
        }
        // the radius: the integrand increases along the real axis up to its nearest singularity
        double x = Math.log(1e-3);
        double fx = logF(Math.exp(x), 0, lambda, mu, psi, rho, r, t, m, root, p0)[0];
        while (x < 8) {
            double fn = logF(Math.exp(x + 0.02), 0, lambda, mu, psi, rho, r, t, m, root, p0)[0];
            if (!(Double.isFinite(fn) && fn > fx)) {
                break;
            }
            x += 0.02;
            fx = fn;
        }
        double hi = x, lo = Math.min(Math.log(MIN_RADIUS), hi - 1);
        for (int it = 0; it < 100; it++) {
            double a = lo + (hi - lo) * 0.381966, b = lo + (hi - lo) * 0.618034;
            double ha = logF(Math.exp(a), 0, lambda, mu, psi, rho, r, t, m, root, p0)[0] - k * a;
            double hb = logF(Math.exp(b), 0, lambda, mu, psi, rho, r, t, m, root, p0)[0] - k * b;
            if (!Double.isFinite(ha)) ha = Double.POSITIVE_INFINITY;
            if (!Double.isFinite(hb)) hb = Double.POSITIVE_INFINITY;
            if (ha < hb) {
                hi = b;
            } else {
                lo = a;
            }
        }
        double rad = Math.exp((lo + hi) / 2);
        double logF0 = logF(rad, 0, lambda, mu, psi, rho, r, t, m, root, p0)[0];
        if (!Double.isFinite(logF0)) {
            return Double.NEGATIVE_INFINITY;
        }
        // (1/M) sum_j F(z_j) z_j^(-k), z_j = rad e^(2 pi i j / M), relative to F(rad) rad^(-k); conjugate symmetry
        double prev = Double.NaN;
        for (int pts = 32; pts <= MAX_POINTS; pts *= 2) {
            double sum = 0;
            for (int j = 0; j <= pts / 2; j++) {
                double th = 2 * Math.PI * j / pts;
                double[] lf = logF(rad * Math.cos(th), rad * Math.sin(th), lambda, mu, psi, rho, r, t, m, root, p0);
                double re = lf[0] - logF0, im = lf[1] - k * th;
                double v = Math.exp(re) * Math.cos(im);
                sum += (j == 0 || j == pts / 2) ? v : 2 * v;
            }
            double est = sum / pts;
            if (!Double.isNaN(prev) && Math.abs(est - prev) <= TOLERANCE * Math.abs(est)) {
                return est > 0 ? logF0 - k * Math.log(rad) + Math.log(est) : Double.NEGATIVE_INFINITY;
            }
            prev = est;
        }
        return prev > 0 ? logF0 - k * Math.log(rad) + Math.log(prev) : Double.NEGATIVE_INFINITY;
    }

    /** log of the integrand at z = zr + i zi, as (real part, imaginary part). */
    static double[] logF(double zr, double zi, double lambda, double mu, double psi, double rho, double r, double t,
                         int m, boolean root, double p0) {
        double[] v = abu(zr, zi, lambda, mu, psi, rho, r, t);
        double[] logB = clog(v[2], v[3]), logU = clog(v[4], v[5]);
        if (!root) {
            return new double[]{logB[0] + (m - 1) * logU[0], logB[1] + (m - 1) * logU[1]};
        }
        double ar = v[0] - p0, ai = v[1];
        if (m == 1) {
            double[] la = clog(ar, ai);
            return new double[]{Math.log(2) + la[0] + logB[0], la[1] + logB[1]};
        }
        // b u^(m-2) (2 (a - p0) u + (m - 1) b)
        double[] au = mul(ar, ai, v[4], v[5]);
        double[] w = clog(2 * au[0] + (m - 1) * v[2], 2 * au[1] + (m - 1) * v[3]);
        return new double[]{logB[0] + (m - 2) * logU[0] + w[0], logB[1] + (m - 2) * logU[1] + w[1]};
    }

    /** a, b and u at complex z, as {Re a, Im a, Re b, Im b, Re u, Im u}. */
    static double[] abu(double zr, double zi, double lambda, double mu, double psi, double rho, double r, double t) {
        // mu' = mu + r psi z, psi' = psi (1 - z)
        double mur = mu + r * psi * zr, mui = r * psi * zi;
        double psr = psi * (1 - zr), psi_i = -psi * zi;
        double dr = lambda - mur - psr, di = -mui - psi_i;                      // lambda - mu' - psi'
        double[] dd = mul(dr, di, dr, di);
        double[] c1 = csqrt(dd[0] + 4 * lambda * psr, dd[1] + 4 * lambda * psi_i);
        if (c1[0] < 0) {
            c1[0] = -c1[0];
            c1[1] = -c1[1];
        }
        double[] kap = div(-dr, -di, c1[0], c1[1]);
        double[] nu = div(2 * lambda * rho, 0, c1[0], c1[1]);
        double p0r = 1 + kap[0] + nu[0], p0i = kap[1] + nu[1];
        double q0r = 1 - kap[0] - nu[0], q0i = -kap[1] - nu[1];
        double[] e = cexp(-c1[0] * t, -c1[1] * t);
        double[] eq = mul(e[0], e[1], q0r, q0i);
        double nr = p0r - eq[0], ni = p0i - eq[1], d0r = p0r + eq[0], d0i = p0i + eq[1];
        double[] ratio = div(nr, ni, d0r, d0i);
        double[] c1ratio = mul(c1[0], c1[1], ratio[0], ratio[1]);
        double ar = (lambda + mur + psr - c1ratio[0]) / (2 * lambda), ai = (mui + psi_i - c1ratio[1]) / (2 * lambda);
        double[] d02 = mul(d0r, d0i, d0r, d0i);
        double[] b = div(4 * rho * e[0], 4 * rho * e[1], d02[0], d02[1]);
        double[] u = mul(nu[0], nu[1], 1 - e[0], -e[1]);
        u = div(u[0], u[1], d0r, d0i);
        return new double[]{ar, ai, b[0], b[1], u[0], u[1]};
    }

    private static double[] mul(double ar, double ai, double br, double bi) {
        return new double[]{ar * br - ai * bi, ar * bi + ai * br};
    }

    private static double[] div(double ar, double ai, double br, double bi) {
        double d = br * br + bi * bi;
        return new double[]{(ar * br + ai * bi) / d, (ai * br - ar * bi) / d};
    }

    private static double[] cexp(double ar, double ai) {
        double e = Math.exp(ar);
        return new double[]{e * Math.cos(ai), e * Math.sin(ai)};
    }

    private static double[] csqrt(double ar, double ai) {
        double m = Math.hypot(ar, ai);
        double re = Math.sqrt((m + ar) / 2), im = Math.copySign(Math.sqrt((m - ar) / 2), ai);
        return new double[]{re, im};
    }

    private static double[] clog(double ar, double ai) {
        return new double[]{Math.log(Math.hypot(ar, ai)), Math.atan2(ai, ar)};
    }
}

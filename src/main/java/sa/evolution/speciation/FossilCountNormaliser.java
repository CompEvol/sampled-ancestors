package sa.evolution.speciation;

/**
 * The probability, integrated over the origin under the improper uniform prior on (0, infinity), that the
 * fossilized birth-death process leaves k fossils and m extant samples. It normalises the law of the fossil ages
 * given the extant and the fossil taxa ({@link SABirthDeathTaxaModel} with no origin and no root age).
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
}

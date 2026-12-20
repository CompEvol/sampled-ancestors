package sa.evolution.speciation;

import java.util.Arrays;

/**
 * The normaliser of the fossilized birth-death density given the samples: the n sampled taxa, m of them
 * extant and k fossils, and the ages of the fossils, with the origin integrated out under the improper
 * uniform prior on (0, infinity). The topology, the times of the bifurcations and which fossils are
 * sampled ancestors stay random. This is the law of an analysis with fixed fossil ages: it integrates to one
 * over the trees such an analysis samples.
 * <p>
 * The normaliser Z is the integral of the unnormalised density of {@link SABirthDeathModel} (origin
 * integrated out) over those trees. In the time u(t) = lambda &#8747;_0^t g, g = 1/q, a bifurcation contributes
 * du and nothing else, so, back from the present, the number j of lineages changes only by a bifurcation
 * (weight j(j-1), the orientations counted), a fossil tip (one lineage more, weight w = psi q(s) p0s(s)) or a
 * sampled ancestor (on any of the j lineages, weight psi (1 - r)). With b_j = j! (j-1)! a_j the states move
 * by translation, b_j(u) = &#934;^(j)(u), and a fossil at u_s acts as
 * <pre>
 *   &#934; &#8594; (y - u_s) (psi (1 - r) + w (y - u_s)) &#934;'(y),     &#934;_0(y) = (m - 1)! (4 rho)^m y^m,
 *   Z = &#934;_k(u_&#8734;) / lambda,
 * </pre>
 * the fossils taken from the youngest. Expanded about u_&#8734;, where u_&#8734; - u_s = lambda &#8747;_s^&#8734; g, every coefficient
 * is positive, so nothing cancels; only the Taylor coefficients of order at most k - i of &#934;_i are needed, so
 * the cost is O(k^2) and does not depend on m. Integrated over the fossil ages, n! times nothing else, it gives
 * the probability that the process leaves k fossils and m extant samples (CODEPhylo/phylolean#40).
 */
public final class FossilAgesNormaliser {

    private FossilAgesNormaliser() {
    }

    /**
     * log Z, the normaliser given m extant samples and the fossil ages, the origin integrated out.
     *
     * @param m          the number of extant samples, at least 1
     * @param fossilAges the ages of the fossils (tips and sampled ancestors), positive; not modified
     * @param lambda     birth rate, positive
     * @param mu         death rate, nonnegative
     * @param psi        sampling rate, nonnegative (positive if there are fossils)
     * @param rho        sampling probability at the present, in (0, 1]
     * @param r          removal probability on sampling, in [0, 1]
     * @return log Z, negative infinity for invalid arguments
     */
    public static double logZ(int m, double[] fossilAges, double lambda, double mu, double psi, double rho, double r) {
        return logZ(m, fossilAges, lambda, mu, psi, rho, r, Double.POSITIVE_INFINITY, 0);
    }

    /**
     * log Z given the origin T: the integral of the density of {@link SABirthDeathModel} given the origin over the
     * trees with the same samples, g(T) &#934;_k'(u_T), the expansion taken about u_T.
     *
     * @return log Z, negative infinity for invalid arguments or a fossil not younger than T
     */
    public static double logZOrigin(int m, double[] fossilAges, double lambda, double mu, double psi, double rho, double r,
                                    double T) {
        if (!(T > 0) || Double.isInfinite(T)) {
            return Double.NEGATIVE_INFINITY;
        }
        return logZ(m, fossilAges, lambda, mu, psi, rho, r, T, 1);
    }

    /**
     * log Z given the root age R (a bifurcation with a sample on each side): the integral of the density of
     * {@link SABirthDeathModel} with conditionOnRoot, before any conditioning, over the trees with the same samples,
     * lambda g(R)^2 &#934;_k''(u_R): two lineages at R join at the root.
     *
     * @return log Z, negative infinity for invalid arguments or a fossil not younger than R
     */
    public static double logZRoot(int m, double[] fossilAges, double lambda, double mu, double psi, double rho, double r,
                                  double R) {
        if (!(R > 0) || Double.isInfinite(R) || m + fossilAges.length < 2) {
            return Double.NEGATIVE_INFINITY;
        }
        return logZ(m, fossilAges, lambda, mu, psi, rho, r, R, 2);
    }

    /**
     * The recursion expanded about u_X (X = infinity, the origin or the root age), returning the Taylor
     * coefficient of order e of &#934;_k times the factor of the mode.
     */
    static double logZ(int m, double[] fossilAges, double lambda, double mu, double psi, double rho, double r,
                       double X, int e) {
        int k = fossilAges.length;
        if (m < 1 || !(lambda > 0) || !(mu >= 0) || !(psi >= 0) || !(rho > 0 && rho <= 1) || !(r >= 0 && r <= 1)
                || (k > 0 && psi == 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        double c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
        double c2 = -(lambda - mu - 2 * lambda * rho - psi) / c1;
        double logUInf = logD(0, X, lambda, c1, c2);

        // Phi_0 about u_X: (m-1)! (4 rho)^m C(m, j) u_X^(m-j), j <= min(k + e, m)
        int len = k + e;
        double[] phi = new double[len + 1];
        double[] logC = new double[len + 1];
        double max = Double.NEGATIVE_INFINITY;
        for (int j = 0; j <= Math.min(len, m); j++) {
            logC[j] = logBinomial(m, j) + (m - j) * logUInf;
            max = Math.max(max, logC[j]);
        }
        for (int j = 0; j <= Math.min(len, m); j++) {
            phi[j] = Math.exp(logC[j] - max);
        }
        double logScale = logFactorial(m - 1) + m * Math.log(4 * rho) + max;

        double[] ages = fossilAges.clone();
        Arrays.sort(ages);
        double a = psi * (1 - r);
        double[] dphi = new double[len + 1];
        for (int i = 0; i < k; i++) {
            double s = ages[i];
            if (!(s > 0) || !(s < X)) {
                return Double.NEGATIVE_INFINITY;
            }
            double d = Math.exp(logD(s, X, lambda, c1, c2));
            double w = Math.exp(Math.log(psi) + logQ(s, c1, c2)) * p0s(s, lambda, mu, psi, rho, r, c1, c2);
            if (!Double.isFinite(w)) {
                return Double.NEGATIVE_INFINITY;      // q(s) overflows: an age far beyond any data
            }
            // (y' + d) (a + w d + w y') = e0 + e1 y' + e2 y'^2
            double e0 = d * (a + w * d), e1 = a + 2 * w * d, e2 = w;
            int top = len - i;        // phi has coefficients 0..top; keep 0..top-1 after the step
            for (int j = 0; j < top; j++) {
                dphi[j] = (j + 1) * phi[j + 1];
            }
            double mx = 0;
            for (int j = 0; j < top; j++) {
                double v = e0 * dphi[j];
                if (j >= 1) v += e1 * dphi[j - 1];
                if (j >= 2) v += e2 * dphi[j - 2];
                phi[j] = v;
                mx = Math.max(mx, v);
            }
            phi[top] = 0;
            if (!(mx > 0)) {
                return Double.NEGATIVE_INFINITY;
            }
            for (int j = 0; j < top; j++) {
                phi[j] /= mx;
            }
            logScale += Math.log(mx);
        }
        if (!(phi[e] > 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        double logCoef = Math.log(phi[e]) + logScale;
        if (e == 0) {
            return logCoef - Math.log(lambda);                                   // Phi_k(u_inf) / lambda
        } else if (e == 1) {
            return logCoef - logQ(X, c1, c2);                                    // g(T) Phi_k'(u_T)
        }
        return Math.log(2 * lambda) + logCoef - 2 * logQ(X, c1, c2);              // lambda g(R)^2 Phi_k''(u_R)
    }

    /** log(u_inf - u(s)) = log(lambda &#8747;_s^&#8734; g). */
    static double logD(double s, double lambda, double c1, double c2) {
        return logD(s, Double.POSITIVE_INFINITY, lambda, c1, c2);
    }

    /** log(u_X - u(s)) = log(lambda &#8747;_s^X g), s &lt; X &lt;= infinity. */
    static double logD(double s, double X, double lambda, double c1, double c2) {
        double v = Math.log(lambda) - Math.log(c1) - c1 * s - Math.log((1 + c2) + (1 - c2) * Math.exp(-c1 * s));
        if (Double.isInfinite(X)) {
            return v - Math.log(1 + c2);
        }
        return v + Math.log(-Math.expm1(-c1 * (X - s))) - Math.log((1 + c2) + (1 - c2) * Math.exp(-c1 * X));
    }

    /** log q(s), q = 1/g = (e^(c1 s/2) (1 + c2) + e^(-c1 s/2) (1 - c2))^2. */
    static double logQ(double s, double c1, double c2) {
        return c1 * s + 2 * Math.log((1 + c2) + (1 - c2) * Math.exp(-c1 * s));
    }

    /** r + (1 - r) p0(s). */
    static double p0s(double s, double lambda, double mu, double psi, double rho, double r, double c1, double c2) {
        double e = Math.exp(-c1 * s);
        double p0 = (lambda + mu + psi - c1 * ((1 + c2) - e * (1 - c2)) / ((1 + c2) + e * (1 - c2))) / (2 * lambda);
        return r + (1 - r) * p0;
    }

    private static double logFactorial(int n) {
        double s = 0;
        for (int i = 2; i <= n; i++) {
            s += Math.log(i);
        }
        return s;
    }

    private static double logBinomial(int n, int j) {
        return logFactorial(n) - logFactorial(j) - logFactorial(n - j);
    }
}

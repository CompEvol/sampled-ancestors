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
 * the cost is O(k^2) and does not depend on m. The coefficients are kept by the ratios of neighbours, which
 * stay within the range of a double when the coefficients do not. Integrated over the fossil ages, n! times nothing else, it gives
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
        double c1c2 = SABirthDeathModel.c1c2(lambda, mu, psi, rho);
        double[] ages = fossilAges.clone();
        Arrays.sort(ages);
        return finish(logCoefByRatios(m, ages, lambda, mu, psi, rho, r, X, e, c1, c1c2), e, X, lambda, c1, c1c2);
    }

    /** The factor of the mode on the Taylor coefficient of order e of &#934;_k about u_X. */
    private static double finish(double logCoef, int e, double X, double lambda, double c1, double c1c2) {
        if (!(logCoef > Double.NEGATIVE_INFINITY)) {
            return Double.NEGATIVE_INFINITY;
        }
        if (e == 0) {
            return logCoef - Math.log(lambda);                                   // Phi_k(u_inf) / lambda
        } else if (e == 1) {
            return logCoef - logQ(X, c1, c1c2);                                    // g(T) Phi_k'(u_T)
        }
        return Math.log(2 * lambda) + logCoef - 2 * logQ(X, c1, c1c2);              // lambda g(R)^2 Phi_k''(u_R)
    }

    /**
     * The recursion on the ratios r_j = a_(j+1) / a_j of the Taylor coefficients a_j of &#934;_i about u_X, with the
     * log of a_0. The coefficients themselves span more than the range of a double once there are a few hundred
     * fossils, and the smallest, a_0, is the one the value is read from; their ratios do not. With
     * T_j = e0 (j + 1) r_j + e1 j + e2 (j - 1) / r_(j-1), the new coefficient of order j is a_j T_j, so
     * r_j becomes r_j T_(j+1) / T_j and log a_0 gains log T_0. Every term is positive: nothing cancels, and
     * there is one division for each coefficient.
     *
     * @param ages the fossil ages, sorted, each in (0, X)
     * @return the log of the Taylor coefficient of order e of &#934;_k about u_X
     */
    static double logCoefByRatios(int m, double[] ages, double lambda, double mu, double psi, double rho, double r,
                                  double X, int e, double c1, double c1c2) {
        int k = ages.length;
        int len = k + e;
        double uX = Math.exp(logD(0, X, lambda, c1, c1c2));
        int n = Math.min(len, m);                 // the coefficients of order 0..n are kept and positive
        double[] rr = new double[len + 2], ss = new double[len + 2], T = new double[len + 2], U = new double[len + 2];
        for (int j = 0; j < n; j++) {
            rr[j] = (m - j) / ((j + 1) * uX);
            ss[j] = 1 / rr[j];
        }
        double l0 = logFactorial(m - 1) + m * Math.log(4 * rho) + m * Math.log(uX);
        double a = psi * (1 - r);
        for (int i = 0; i < k; i++) {
            double s = ages[i];
            double d = Math.exp(logD(s, X, lambda, c1, c1c2));
            double w = Math.exp(Math.log(psi) + logQ(s, c1, c1c2)) * p0s(s, lambda, mu, psi, rho, r, c1, c1c2);
            if (!(s > 0) || !(s < X) || !Double.isFinite(w)) {
                return Double.NEGATIVE_INFINITY;
            }
            double e0 = d * (a + w * d), e1 = a + 2 * w * d, e2 = w;
            int top = len - i;
            int last = Math.min(top - 1, n);      // T_j for j = 0..last
            T[0] = n >= 1 ? e0 * rr[0] : 0;
            if (last >= 1) T[1] = (1 < n ? e0 * 2 * rr[1] : 0) + e1;
            for (int j = 2; j <= last; j++) {
                T[j] = (j < n ? e0 * (j + 1) * rr[j] : 0) + e1 * j + e2 * (j - 1) * ss[j - 1];
            }
            if (!(T[0] > 0)) {
                return Double.NEGATIVE_INFINITY;
            }
            for (int j = 0; j <= last; j++) U[j] = 1 / T[j];
            l0 += Math.log(T[0]);
            for (int j = 0; j < last; j++) {
                rr[j] = rr[j] * T[j + 1] * U[j];
                ss[j] = ss[j] * T[j] * U[j + 1];
            }
            int nn = last;
            if (w > 0 && n + 1 <= top - 1) {        // the degree rises by one: the new top coefficient e2 n phi_n
                rr[n] = e2 * n * U[n];
                ss[n] = 1 / rr[n];
                nn = n + 1;
            }
            n = nn;
        }
        if (e > n) {
            return Double.NEGATIVE_INFINITY;
        }
        for (int j = 0; j < e; j++) l0 += Math.log(rr[j]);
        return l0;
    }

    /**
     * The same recursion on the logarithms of the coefficients: every term is positive, so each new coefficient
     * is a log-sum-exp of at most three, and nothing is lost whatever the range of the coefficients. Ten
     * times the cost of {@link #logCoefByRatios}, which the tests check against it.
     *
     * @param ages the fossil ages, sorted, each in (0, X)
     * @return the log of the Taylor coefficient of order e of &#934;_k about u_X
     */
    static double logCoefByLogs(int m, double[] ages, double lambda, double mu, double psi, double rho, double r,
                                double X, int e, double c1, double c1c2) {
        int k = ages.length;
        int len = k + e;
        double logUX = logD(0, X, lambda, c1, c1c2);
        double[] l = new double[len + 2];
        double[] nl = new double[len + 2];
        Arrays.fill(l, Double.NEGATIVE_INFINITY);
        double logK = logFactorial(m - 1) + m * Math.log(4 * rho);
        for (int j = 0; j <= Math.min(len, m); j++) {
            l[j] = logK + logBinomial(m, j) + (m - j) * logUX;
        }
        double[] logN = new double[len + 2];
        for (int j = 1; j < logN.length; j++) {
            logN[j] = Math.log(j);
        }
        double a = psi * (1 - r);
        for (int i = 0; i < k; i++) {
            double s = ages[i];
            double d = Math.exp(logD(s, X, lambda, c1, c1c2));
            double w = Math.exp(Math.log(psi) + logQ(s, c1, c1c2)) * p0s(s, lambda, mu, psi, rho, r, c1, c1c2);
            if (!(s > 0) || !(s < X) || !Double.isFinite(w)) {
                return Double.NEGATIVE_INFINITY;
            }
            double le0 = Math.log(d * (a + w * d)), le1 = Math.log(a + 2 * w * d), le2 = Math.log(w);
            int top = len - i;        // l has the orders 0..top; keep 0..top-1
            for (int j = 0; j < top; j++) {
                double t0 = le0 + logN[j + 1] + l[j + 1];
                double t1 = j >= 1 ? le1 + logN[j] + l[j] : Double.NEGATIVE_INFINITY;
                double t2 = j >= 2 ? le2 + logN[j - 1] + l[j - 1] : Double.NEGATIVE_INFINITY;
                double mx = Math.max(t0, Math.max(t1, t2));
                nl[j] = mx > Double.NEGATIVE_INFINITY
                        ? mx + Math.log(Math.exp(t0 - mx) + Math.exp(t1 - mx) + Math.exp(t2 - mx))
                        : Double.NEGATIVE_INFINITY;
            }
            nl[top] = Double.NEGATIVE_INFINITY;
            double[] tmp = l;
            l = nl;
            nl = tmp;
        }
        return l[e];
    }

    /** log(u_inf - u(s)) = log(lambda &#8747;_s^&#8734; g). */
    static double logD(double s, double lambda, double c1, double c1c2) {
        return logD(s, Double.POSITIVE_INFINITY, lambda, c1, c1c2);
    }

    /**
     * log(u_X - u(s)) = log(lambda &#8747;_s^X g), s &lt; X &lt;= infinity: with B as in {@link #logB},
     * lambda (X - s) sinhc(c1 (X - s)/2) / (B(s) B(X)), and lambda e^(-c1 s/2) / ((c1 + c1 c2) B(s)) at X infinite.
     */
    static double logD(double s, double X, double lambda, double c1, double c1c2) {
        if (Double.isInfinite(X)) {
            return Math.log(lambda) - c1 * s / 2 - Math.log(c1 + c1c2) - logB(s, c1, c1c2);
        }
        double z = c1 * (X - s) / 2;
        double logSinhc = z < 1e-4 ? z * z / 6 : z + Math.log(-Math.expm1(-2 * z) / (2 * z));
        return Math.log(lambda) + Math.log(X - s) + logSinhc - logB(s, c1, c1c2) - logB(X, c1, c1c2);
    }

    /**
     * log B(s), B(s) = e^(c1 s/2) (1 + c2) + e^(-c1 s/2) (1 - c2) = 2 cosh(c1 s/2) + c1 c2 s sinhc(c1 s/2): written
     * in c1 and the product c1 c2, which is finite at c1 = 0 (no sampling through time, the death rate equal to
     * the birth rate), where c2 is not.
     */
    static double logB(double s, double c1, double c1c2) {
        double y = c1 * s / 2;
        double h = y < 1e-8 ? 1 : -Math.expm1(-2 * y) / (2 * y);
        return y + Math.log(1 + Math.exp(-2 * y) + c1c2 * s * h);
    }

    /** log q(s), q = 1/g = B(s)^2. */
    static double logQ(double s, double c1, double c1c2) {
        return 2 * logB(s, c1, c1c2);
    }

    /** r + (1 - r) p0(s). */
    static double p0s(double s, double lambda, double mu, double psi, double rho, double r, double c1, double c1c2) {
        return r + (1 - r) * SABirthDeathModel.p0(s, lambda, mu, psi, rho, c1);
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

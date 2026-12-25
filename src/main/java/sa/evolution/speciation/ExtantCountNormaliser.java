package sa.evolution.speciation;

/**
 * The normalisers of the fossilized birth-death density conditioned on m, the number of extant
 * samples (leaves at the present that are not sampled ancestors); the fossils, their number, their
 * ages and which of them are sampled ancestors, stay random (CODEPhylo/phylolean#40).
 * <p>
 * Sampling through time does not change the number of extant lineages, except that a removal kills
 * the sampled lineage, so M is the rho-sampled number of survivors of a birth-death process with
 * birth rate lambda and death rate mu' = mu + r psi. With delta = lambda - mu', for one lineage of age t
 * <pre>
 *   A = lambda rho (1 - e^(-delta t)),  C = delta e^(-delta t),  K = rho delta / (A + C),  u = A / (A + C),
 *   E_t[y^M] = 1 - K (1 - y) / (1 - u y),   P_t(M = m) = K (1 - u) u^(m-1)  (m &gt;= 1),
 * </pre>
 * which at delta = 0 are K = rho / (1 + lambda rho t) and u = lambda rho t / (1 + lambda rho t). All three
 * quantities are computed through g = (1 - e^(-delta t)) / delta (delta &gt;= 0) or
 * h = (e^(delta t) - 1) / delta (delta &lt; 0), which are smooth through delta = 0 and do not overflow.
 * <ul>
 * <li>{@link #logProbability}: log P_t(M = m), the normaliser given the origin t.</li>
 * <li>{@link #logZ}: log &#8747;_0^&#8734; P_T(M = m) dT, the normaliser with the origin integrated out under
 * the improper uniform prior: 1 / (lambda m) if lambda &gt;= mu', and
 * (1 / (lambda m)) (lambda rho / (lambda rho + mu' - lambda))^m otherwise.</li>
 * <li>{@link #logZRoot}: log of [y^m] F(y)^2, F(y) = E_R[y^M; at least one sample], the probability that two
 * lineages of age R (the two sides of the root) leave m extant samples together and at least one sample
 * each: 2 a0 b u^(m-1) + b^2 (m - 1) u^(m-2), b = K (1 - u), a0 = (1 - K) - p0(R), p0 being the probability
 * of no sample at all under the full birth-death-sampling process.</li>
 * </ul>
 */
public final class ExtantCountNormaliser {

    private ExtantCountNormaliser() {
    }

    /** log K, log u and log(1 - u) for one lineage of age t (rho &gt; 0, lambda &gt; 0). */
    static double[] logKU(double lambda, double muPrime, double rho, double t) {
        double delta = lambda - muPrime;
        double x = delta * t;
        double num, logD, logK, log1mU;
        if (delta >= 0) {
            // A + C = delta (lambda rho g + e^(-delta t))
            double g = delta == 0 ? t : -Math.expm1(-x) / delta;
            num = lambda * rho * g;
            double e = Math.exp(-x);
            logD = Math.log(num + e);
            logK = Math.log(rho) - logD;
            log1mU = -x - logD;
        } else {
            // A + C = delta e^(-delta t) (lambda rho h + 1)
            double h = Math.expm1(x) / delta;
            num = lambda * rho * h;
            logD = Math.log1p(num);
            logK = Math.log(rho) + x - logD;
            log1mU = -logD;
        }
        double logU = Math.log(num) - logD;
        return new double[]{logK, logU, log1mU};
    }

    /**
     * log P_t(M = m), the probability that one lineage of age t leaves exactly m extant samples.
     *
     * @param m       the number of extant samples
     * @param lambda  birth rate, positive
     * @param muPrime mu + r psi, nonnegative
     * @param rho     sampling probability at the present, in (0, 1]
     * @param t       the age of the lineage (the origin)
     * @return the log probability, negative infinity for m &lt; 1 or invalid arguments
     */
    public static double logProbability(int m, double lambda, double muPrime, double rho, double t) {
        if (m < 1 || !valid(lambda, muPrime, rho) || !(t >= 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        double[] k = logKU(lambda, muPrime, rho, t);
        return k[0] + k[2] + (m == 1 ? 0 : (m - 1) * k[1]);
    }

    /**
     * log Z_m = log &#8747;_0^&#8734; P_T(M = m) dT, the normaliser with the origin integrated out.
     *
     * @return log Z_m, negative infinity for m &lt; 1 or invalid arguments
     */
    public static double logZ(int m, double lambda, double muPrime, double rho) {
        if (m < 1 || !valid(lambda, muPrime, rho)) {
            return Double.NEGATIVE_INFINITY;
        }
        double logZ = -Math.log(lambda * m);
        if (muPrime > lambda) {
            logZ += m * (Math.log(lambda * rho) - Math.log(lambda * rho + muPrime - lambda));
        }
        return logZ;
    }

    /**
     * log of the probability that the two sides of a root at age R leave exactly m extant samples together
     * and at least one sample (of any kind) each.
     *
     * @param m      the number of extant samples
     * @param lambda birth rate, positive
     * @param mu     death rate, nonnegative
     * @param psi    sampling rate, nonnegative
     * @param rho    sampling probability at the present, in (0, 1]
     * @param r      removal probability on sampling, in [0, 1]
     * @param R      the root age
     * @return the log probability, negative infinity for m &lt; 1 or invalid arguments
     */
    public static double logZRoot(int m, double lambda, double mu, double psi, double rho, double r, double R) {
        double muPrime = mu + r * psi;
        if (m < 1 || !valid(lambda, muPrime, rho) || !(psi >= 0) || !(r >= 0 && r <= 1) || !(R >= 0)) {
            return Double.NEGATIVE_INFINITY;
        }
        double[] k = logKU(lambda, muPrime, rho, R);
        double logB = k[0] + k[2];
        // a0 = P(M = 0, at least one sample) = (1 - p0) - K, nonnegative (clamped against rounding)
        double a0 = Math.max(0, oneMinusP0(lambda, mu, psi, rho, R) - Math.exp(k[0]));
        if (m == 1) {
            return Math.log(2 * a0) + logB;
        }
        if (k[1] == Double.NEGATIVE_INFINITY) {
            return m == 2 ? 2 * logB : Double.NEGATIVE_INFINITY;
        }
        double u = Math.exp(k[1]);
        return logB + (m - 2) * k[1] + Math.log(2 * a0 * u + Math.exp(logB) * (m - 1));
    }

    /** 1 - p0(t), p0 the probability that a lineage of age t leaves no sample (Stadler 2010). */
    static double oneMinusP0(double lambda, double mu, double psi, double rho, double t) {
        double c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
        double c2 = -(lambda - mu - 2 * lambda * rho - psi) / c1;
        double e = Math.exp(-c1 * t);
        return 1 - (lambda + mu + psi - c1 * ((1 + c2) - e * (1 - c2)) / ((1 + c2) + e * (1 - c2))) / (2 * lambda);
    }

    private static boolean valid(double lambda, double muPrime, double rho) {
        return lambda > 0 && muPrime >= 0 && rho > 0 && rho <= 1;
    }
}

package sa.evolution.speciation;

import beast.base.evolution.tree.Tree;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import org.junit.jupiter.api.Test;
import sa.util.ZeroBranchSATreeParser;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * Tests of the normaliser of the fossilized birth-death density conditioned on the root age and on
 * the number of samples (conditionOnSampleCount).
 */
public class SampleCountNormaliserTest {

    /**
     * Reference: q_i(t) = P(i samples | one lineage at time t) from the backward equations
     * q_i' = -(lambda + mu + psi) q_i + lambda sum_j q_j q_{i-j} + psi (1 - r) q_{i-1} + mu [i = 0] + psi r [i = 1],
     * q(0) = (1 - rho, rho, 0, ...), by RK4; then Z_n = sum_{i=1}^{n-1} q_i q_{n-i}. Independent of the
     * closed form and of the contour integral.
     */
    static double logZOde(int n, double lambda, double mu, double psi, double rho, double r, double R, int steps) {
        double[] q = new double[n + 1];
        q[0] = 1 - rho;
        q[1] = rho;
        double h = R / steps;
        for (int s = 0; s < steps; s++) {
            double[] k1 = rhs(q, lambda, mu, psi, r);
            double[] k2 = rhs(axpy(q, k1, h / 2), lambda, mu, psi, r);
            double[] k3 = rhs(axpy(q, k2, h / 2), lambda, mu, psi, r);
            double[] k4 = rhs(axpy(q, k3, h), lambda, mu, psi, r);
            for (int i = 0; i <= n; i++) {
                q[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
            }
        }
        double z = 0;
        for (int i = 1; i < n; i++) {
            z += q[i] * q[n - i];
        }
        return Math.log(z);
    }

    private static double[] rhs(double[] q, double lambda, double mu, double psi, double r) {
        int N = q.length - 1;
        double[] d = new double[N + 1];
        for (int i = 0; i <= N; i++) {
            double conv = 0;
            for (int j = 0; j <= i; j++) {
                conv += q[j] * q[i - j];
            }
            d[i] = -(lambda + mu + psi) * q[i] + lambda * conv + (i > 0 ? psi * (1 - r) * q[i - 1] : 0);
        }
        d[0] += mu;
        d[1] += psi * r;
        return d;
    }

    private static double[] axpy(double[] x, double[] y, double a) {
        double[] z = new double[x.length];
        for (int i = 0; i < x.length; i++) {
            z[i] = x[i] + a * y[i];
        }
        return z;
    }

    @Test
    public void testAgainstBackwardEquations() {
        // {lambda, mu, psi, rho, r, R, n}: n near the mean, far below it (old root), far above it
        // (young root: Z_n is tiny and the contour radius is above 1), and r > 0
        double[][] cases = {
                {1.0, 0.5, 0.3, 0.5, 0.0, 6.0, 2},
                {1.0, 0.5, 0.3, 0.5, 0.0, 6.0, 20},
                {1.0, 0.5, 0.3, 0.5, 0.0, 6.0, 120},
                {1.0, 0.5, 0.3, 0.5, 0.0, 0.5, 20},
                {1.0, 0.5, 0.3, 0.5, 0.0, 0.5, 60},
                {2.0, 0.5, 0.5, 0.8, 0.0, 5.0, 30},
                {1.5, 0.5, 1.0, 0.5, 0.5, 2.0, 40},
                {1.0, 0.3, 2.0, 0.0, 1.0, 1.5, 15},
                {0.8, 0.6, 0.2, 0.3, 0.0, 1.0, 150},
                // large n: the contour radius is just inside the pole of the generating function
                {1.0, 0.5, 0.3, 0.5, 0.0, 3.0, 500},
                {1.0, 0.5, 0.3, 0.5, 0.3, 1.0, 400},
        };
        for (double[] c : cases) {
            int n = (int) c[6];
            double expected = logZOde(n, c[0], c[1], c[2], c[3], c[4], c[5], 2000);
            double got = SampleCountNormaliser.logZ(n, c[0], c[1], c[2], c[3], c[4], c[5]);
            assertEquals(expected, got, 1e-7 * Math.max(1, Math.abs(expected)), java.util.Arrays.toString(c));
        }
    }

    /** The contour integral at the saddle point, with many points: the reference for large n. */
    static double logZSaddle(int n, double lambda, double mu, double psi, double rho, double r, double R) {
        double p0 = SampleCountNormaliser.p0(lambda, mu, psi, rho, R, 0.0, 0.0, r)[0];
        double x = SampleCountNormaliser.saddleLogRadius(n, lambda, mu, psi, rho, r, R, p0);
        double prev = 0, e = 0;
        for (int M = 1024; M <= 1 << 20; M *= 2) {
            e = SampleCountNormaliser.scaledCoefficient(lambda, mu, psi, rho, r, R, p0, n, Math.exp(x), M);
            if (M > 1024 && Math.abs(e - prev) <= 1e-13 * Math.abs(e)) {
                break;
            }
            prev = e;
        }
        return Math.log(e) - n * x;
    }

    @Test
    public void testPoleSubtractionAgainstSaddlePoint() {
        // young root (z_c ~ 3.6), old root (z_c ~ 1.0004), r > 0, near-critical rates
        double[][] cases = {
                {1.0, 0.5, 0.3, 0.5, 0.0, 3.0},
                {1.0, 0.5, 0.3, 0.5, 0.0, 0.5},
                {2.0, 0.5, 0.5, 0.8, 0.0, 5.0},
                {1.5, 0.5, 1.0, 0.5, 0.5, 2.0},
                {1.0, 0.9, 0.05, 0.1, 0.0, 20.0},
                {3.0, 2.9, 0.1, 0.01, 0.0, 10.0},
        };
        for (double[] c : cases) {
            double p0 = SampleCountNormaliser.p0(c[0], c[1], c[2], c[3], c[5], 0.0, 0.0, c[4])[0];
            double[] pole = SampleCountNormaliser.poleLogRadius(c[0], c[1], c[2], c[3], c[4], c[5], p0);
            for (int n : new int[]{40, 100, 500, 3000}) {
                double byPole = SampleCountNormaliser.logZByPole(n, c[0], c[1], c[2], c[3], c[4], c[5], p0,
                        Math.exp(pole[0]));
                double bySaddle = logZSaddle(n, c[0], c[1], c[2], c[3], c[4], c[5]);
                assertEquals(bySaddle, byPole, 1e-10 * Math.max(1, Math.abs(bySaddle)),
                        java.util.Arrays.toString(c) + " n=" + n);
            }
        }
    }

    @Test
    public void testFallbackWithoutPoleSubtraction() {
        // the path taken when the winding-number check fails: the saddle-point contour, for large n too
        double[][] cases = {
                {1.0, 0.5, 0.3, 0.5, 0.0, 6.0, 120},
                {1.0, 0.5, 0.3, 0.5, 0.0, 0.5, 60},
                {1.0, 0.5, 0.3, 0.5, 0.0, 3.0, 500},
                {1.5, 0.5, 1.0, 0.5, 0.5, 2.0, 40},
        };
        for (double[] c : cases) {
            int n = (int) c[6];
            double expected = logZOde(n, c[0], c[1], c[2], c[3], c[4], c[5], 2000);
            double withPole = SampleCountNormaliser.logZ(n, c[0], c[1], c[2], c[3], c[4], c[5], true);
            double fallback = SampleCountNormaliser.logZ(n, c[0], c[1], c[2], c[3], c[4], c[5], false);
            assertEquals(expected, fallback, 1e-7 * Math.max(1, Math.abs(expected)), java.util.Arrays.toString(c));
            assertEquals(withPole, fallback, 1e-9 * Math.max(1, Math.abs(expected)), java.util.Arrays.toString(c));
        }
    }

    @Test
    public void testValues() {
        // computed with the PhyloLean reference scripts (backward equations, 1500 RK4 steps)
        assertEquals(-5.4538384960, SampleCountNormaliser.logZ(20, 1.0, 0.5, 0.3, 0.5, 0.0, 6.0), 1e-8);
        assertEquals(-122.3342591545, SampleCountNormaliser.logZ(100, 1.0, 0.5, 0.3, 0.5, 0.0, 0.5), 1e-6);
    }

    @Test
    public void testSumOverNIsProbabilityOfBothSidesSampled() {
        // sum_n Z_n = (1 - p0(R))^2
        double lambda = 1.2, mu = 0.7, psi = 0.4, rho = 0.6, r = 0.0, R = 2.0;
        double sum = 0;
        for (int n = 2; n < 400; n++) {
            sum += Math.exp(SampleCountNormaliser.logZ(n, lambda, mu, psi, rho, r, R));
        }
        double p0 = SampleCountNormaliser.p0(lambda, mu, psi, rho, R, 0.0, 0.0, r)[0];
        assertEquals((1 - p0) * (1 - p0), sum, 1e-10);
    }

    private static SABirthDeathModel model(Tree tree, boolean sampleCount, double r) {
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue("conditionOnRoot", true);
        m.setInputValue("conditionOnSampling", true);
        m.setInputValue("conditionOnSampleCount", sampleCount);
        m.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(0.4, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(2.25, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(1.05, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(0.45, NonNegativeReal.INSTANCE));
        m.initAndValidate();
        return m;
    }

    @Test
    public void testModelReplacesTheNormaliser() throws Exception {
        // law (B) = law (A) * (1 - p0(x1))^2 / Z_n: the log densities differ by 2 log(1 - p0(x1)) - log Z_n
        for (double r : new double[]{0.0, 0.3}) {
            Tree tree = new ZeroBranchSATreeParser("((3 : 1.5, 4 : 0.5) : 1 , (1 : 2, 2 : 1) : 3);", false, true, 0);
            double logA = model(tree, false, r).calculateLogP();
            double logB = model(tree, true, r).calculateLogP();
            double x1 = tree.getRoot().getHeight();
            int n = tree.getLeafNodeCount();
            double p0 = SampleCountNormaliser.p0(2.25, 1.05, 0.45, 0.4, x1, 0.0, 0.0, r)[0];
            double logZ = SampleCountNormaliser.logZ(n, 2.25, 1.05, 0.45, 0.4, r, x1);
            // and law (B) is normalised over the sampled space: n! labellings, 2^(n-1) orientations
            double logSpace = logFactorial(n) + (n - 1) * Math.log(2);
            assertEquals(2 * Math.log(1 - p0) - logZ - logSpace, logB - logA, 1e-10);
        }
    }

    @Test
    public void testRequiresRootAndSamplingConditioning() throws Exception {
        Tree tree = new ZeroBranchSATreeParser("((3 : 1.5, 4 : 0.5) : 1 , (1 : 2, 2 : 1) : 3);", false, true, 0);
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue("conditionOnRoot", true);
        m.setInputValue("conditionOnRhoSampling", true);
        m.setInputValue("conditionOnSampleCount", true);
        m.setInputValue("removalProbability", new RealScalarParam<>(0.0, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(0.4, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(2.25, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(1.05, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(0.45, NonNegativeReal.INSTANCE));
        assertThrows(IllegalArgumentException.class, m::initAndValidate);
    }

    static double logFactorial(int n) {
        double s = 0;
        for (int i = 2; i <= n; i++) s += Math.log(i);
        return s;
    }
}

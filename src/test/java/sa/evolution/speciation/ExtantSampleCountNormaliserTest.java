package sa.evolution.speciation;

import beast.base.evolution.tree.Tree;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import org.junit.jupiter.api.Test;
import sa.util.ZeroBranchSATreeParser;

import java.math.BigDecimal;
import java.math.MathContext;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Tests of the normaliser of the fossilized birth-death density with the origin integrated out
 * (conditionOnSampleCount without origin or conditionOnRoot).
 */
public class ExtantSampleCountNormaliserTest {

    // ------------------------------------------------------------------------------------------
    // Reference 1: the same coefficient formula, by direct series division in 60-digit arithmetic.
    // ------------------------------------------------------------------------------------------

    static double logZExact(int n, double lambda, double mu, double psi, double rho, double r) {
        MathContext mc = new MathContext(60);
        BigDecimal l = new BigDecimal(lambda), m = new BigDecimal(mu), p = new BigDecimal(psi);
        BigDecimal ro = new BigDecimal(rho), rr = new BigDecimal(r);
        BigDecimal two = BigDecimal.valueOf(2), four = BigDecimal.valueOf(4);
        BigDecimal a = l.subtract(m).subtract(p);
        BigDecimal b = p.multiply(BigDecimal.ONE.subtract(rr));
        BigDecimal q0 = a.multiply(a).add(four.multiply(l).multiply(p));
        BigDecimal q1 = two.multiply(a).multiply(b).subtract(four.multiply(l).multiply(p));
        BigDecimal q2 = b.multiply(b);
        BigDecimal[] s = new BigDecimal[n + 2];
        s[0] = q0.sqrt(mc);
        s[1] = q1.multiply(s[0]).divide(two.multiply(q0), mc);
        BigDecimal half = new BigDecimal("0.5");
        for (int k = 1; k <= n; k++) {
            BigDecimal t = q1.multiply(BigDecimal.valueOf(k).subtract(half)).multiply(s[k])
                    .add(q2.multiply(BigDecimal.valueOf(k - 2)).multiply(s[k - 1]));
            s[k + 1] = t.negate().divide(q0.multiply(BigDecimal.valueOf(k + 1)), mc);
        }
        BigDecimal c = a.subtract(two.multiply(l).multiply(ro));
        BigDecimal h0 = logDer(s, c, b, n, mc);
        BigDecimal hD = logDer(s, c, b.add(two.multiply(l).multiply(ro)), n, mc);
        BigDecimal z = h0.subtract(hD).divide(l.multiply(BigDecimal.valueOf(n)), mc);
        // log of a BigDecimal: scale by a power of 10, then Math.log of the mantissa
        int e = z.precision() - z.scale() - 1;
        return Math.log(z.movePointLeft(e).doubleValue()) + e * Math.log(10);
    }

    private static BigDecimal logDer(BigDecimal[] s, BigDecimal c, BigDecimal n1, int n, MathContext mc) {
        BigDecimal[] d = s.clone();
        d[0] = d[0].subtract(c);
        d[1] = d[1].subtract(n1);
        BigDecimal[] h = new BigDecimal[n];
        for (int k = 0; k < n; k++) {
            BigDecimal acc = BigDecimal.valueOf(k + 1).multiply(d[k + 1]);
            for (int j = 0; j < k; j++) {
                acc = acc.subtract(h[j].multiply(d[k - j], mc));
            }
            h[k] = acc.divide(d[0], mc);
        }
        return h[n - 1];
    }

    private static double[][] cases() {
        Random rng = new Random(7);
        double[][] c = new double[40][];
        // fixed cases: super-, sub- and critical, low and high rho, removal, and the hard corners
        double[][] fixed = {
                {1, 0.5, 0.75, 0.5, 0}, {1, 1, 0.5, 0.5, 0}, {0.5, 1, 0.75, 0.5, 0}, {0.5, 1, 0.75, 0.9, 0},
                {1, 0.5, 0.75, 0.01, 0}, {1, 0.5, 0.75, 0.5, 0.3}, {0.5, 1, 0.75, 0.5, 0.7}, {2, 1, 0.1, 0.1, 1},
                {1, 0, 0.5, 1, 0}, {1, 1e-8, 0.5, 1, 0}, {0.026, 0, 83.8, 1, 0}, {2.8235, 1.1436, 0.6576, 0.4279, 0},
                {1, 0.5, 0, 0.5, 0}};
        System.arraycopy(fixed, 0, c, 0, fixed.length);
        for (int i = fixed.length; i < c.length; i++) {
            double lambda = Math.exp(rng.nextDouble() * Math.log(1e4)) * 1e-2;
            double mu = rng.nextBoolean() ? 0 : Math.exp(rng.nextDouble() * Math.log(1e5)) * 1e-3;
            double psi = Math.exp(rng.nextDouble() * Math.log(1e5)) * 1e-3;
            double rho = rng.nextBoolean() ? 1 : Math.exp(rng.nextDouble() * Math.log(1e3)) * 1e-3;
            double r = new double[]{0, 1, rng.nextDouble()}[rng.nextInt(3)];
            c[i] = new double[]{lambda, mu, psi, rho, r};
        }
        return c;
    }

    @Test
    public void testAgainstHighPrecision() {
        for (double[] c : cases()) {
            double tol = 1e-11;
            for (int n : new int[]{1, 2, 3, 10, 100, 400}) {
                double expected = logZExact(n, c[0], c[1], c[2], c[3], c[4]);
                double actual = ExtantSampleCountNormaliser.logZ(n, c[0], c[1], c[2], c[3], c[4]);
                assertEquals(expected, actual, tol, "n = " + n + " " + java.util.Arrays.toString(c));
            }
        }
    }

    // ------------------------------------------------------------------------------------------
    // Reference 2, independent of the generating function: the backward equations of the number of
    // samples left by one lineage, with and without a sample at the present, integrated over T.
    // ------------------------------------------------------------------------------------------

    static double logZOde(int n, double lambda, double mu, double psi, double rho, double r, double h) {
        // y = (q_0..q_n, q0_0..q0_n, I): q_i(T) = P(i samples), q0_i(T) = P(i samples, none at the
        // present), I = integral of q_n - q0_n
        double[] y = new double[2 * n + 3];
        y[0] = 1 - rho;
        y[1] = rho;
        y[n + 1] = 1 - rho;
        double t = 0;
        while (true) {
            double[] k1 = rhs(y, n, lambda, mu, psi, r);
            double[] k2 = rhs(axpy(y, k1, h / 2), n, lambda, mu, psi, r);
            double[] k3 = rhs(axpy(y, k2, h / 2), n, lambda, mu, psi, r);
            double[] k4 = rhs(axpy(y, k3, h), n, lambda, mu, psi, r);
            for (int i = 0; i < y.length; i++) {
                y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
            }
            t += h;
            // the integrand decays exponentially; q_n itself does not, so stop well above its rounding
            if (t > 5 && Math.abs(y[n] - y[2 * n + 1]) < 1e-12 * y[2 * n + 2] || t > 400) {
                return Math.log(y[2 * n + 2]);
            }
        }
    }

    private static double[] rhs(double[] y, int n, double lambda, double mu, double psi, double r) {
        double[] d = new double[y.length];
        for (int off : new int[]{0, n + 1}) {
            for (int i = 0; i <= n; i++) {
                double conv = 0;
                for (int j = 0; j <= i; j++) {
                    conv += y[off + j] * y[off + i - j];
                }
                d[off + i] = -(lambda + mu + psi) * y[off + i] + lambda * conv
                        + (i > 0 ? psi * (1 - r) * y[off + i - 1] : 0);
            }
            d[off] += mu;
            d[off + 1] += psi * r;
        }
        d[2 * n + 2] = y[n] - y[2 * n + 1];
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
        double[][] cs = {{1, 0.5, 0.3, 0.5, 0}, {1, 1, 0.3, 0.5, 0.2}, {0.5, 1, 0.3, 0.9, 0}, {2, 0.2, 1, 0.3, 0.5},
                {1, 0.5, 0.75, 0.5, 1}};
        for (double[] c : cs) {
            for (int n : new int[]{1, 2, 5, 12}) {
                double expected = logZOde(n, c[0], c[1], c[2], c[3], c[4], 0.004);
                double actual = ExtantSampleCountNormaliser.logZ(n, c[0], c[1], c[2], c[3], c[4]);
                assertEquals(expected, actual, 1e-8, "n = " + n + " " + java.util.Arrays.toString(c));
            }
        }
    }

    @Test
    public void testDoubleAgainstDoubleDouble() {
        double[][] cs = {{1, 0.5, 0.75, 0.5, 0}, {0.5, 1, 0.75, 0.9, 0}, {1, 1, 0.5, 0.5, 0.3}, {3, 0.1, 2, 0.99, 0.5}};
        for (double[] c : cs) {
            for (int n : new int[]{5, 200, 3000}) {
                double fast = ExtantSampleCountNormaliser.logZ(n, c[0], c[1], c[2], c[3], c[4]);
                double slow = ExtantSampleCountNormaliser.logZ(n, c[0], c[1], c[2], c[3], c[4], 1);
                double quad = ExtantSampleCountNormaliser.logZ(Math.min(n, 400), c[0], c[1], c[2], c[3], c[4], 2);
                assertEquals(ExtantSampleCountNormaliser.logZ(Math.min(n, 400), c[0], c[1], c[2], c[3], c[4], 1), quad,
                        1e-11 * Math.max(1, Math.abs(quad)));
                assertEquals(slow, fast, 1e-11 * Math.max(1, Math.abs(slow)), "n = " + n + " " + java.util.Arrays.toString(c));
            }
        }
    }

    @Test
    public void testFactorisation() {
        // Q - N^2 = 4 lambda (1 - z) L1(z) and Q - N0^2 = 4 lambda L0(z), the basis of the O(n) form
        Random rng = new Random(3);
        for (int i = 0; i < 100; i++) {
            double lambda = rng.nextDouble() * 3, mu = rng.nextDouble() * 3, psi = rng.nextDouble() * 3;
            double rho = rng.nextDouble(), r = rng.nextDouble(), z = rng.nextDouble() * 4 - 2;
            double a = lambda - mu - psi, b = psi * (1 - r), c = a - 2 * lambda * rho;
            double e0 = rho * a - lambda * rho * rho + psi;
            double Q = (a + b * z) * (a + b * z) + 4 * lambda * psi * (1 - z);
            double N = c + (b + 2 * lambda * rho) * z, N0 = c + b * z;
            assertEquals(Q - N * N, 4 * lambda * (1 - z) * (e0 + (rho * b + lambda * rho * rho) * z), 1e-10);
            assertEquals(Q - N0 * N0, 4 * lambda * (e0 + (rho * b - psi) * z), 1e-10);
        }
    }

    @Test
    public void testInputs() {
        assertEquals(Double.NEGATIVE_INFINITY, ExtantSampleCountNormaliser.logZ(0, 1, 0.5, 0.3, 0.5, 0));
        assertEquals(Double.NEGATIVE_INFINITY, ExtantSampleCountNormaliser.logZ(3, 1, 0.5, 0.3, 0, 0));
        assertEquals(Double.NEGATIVE_INFINITY, ExtantSampleCountNormaliser.logZ(3, 0, 0.5, 0.3, 0.5, 0));
        assertEquals(Double.NEGATIVE_INFINITY, ExtantSampleCountNormaliser.logZ(3, 1, 0.5, 0.3, 0.5, 1.5));
    }

    // ------------------------------------------------------------------------------------------
    // The model
    // ------------------------------------------------------------------------------------------

    static final String TREE = "((3 : 1.5, 4 : 0.5) : 1 , (1 : 2, 2 : 1) : 3);";

    private static SABirthDeathModel model(Tree tree, boolean integrated, double r, Double origin) {
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        if (integrated) {
            m.setInputValue("conditionOnSampleCount", true);
            m.setInputValue("conditionOnRhoSampling", true);
        } else {
            m.setInputValue("origin", new RealScalarParam<>(origin, PositiveReal.INSTANCE));
        }
        m.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(0.4, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(2.25, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(1.05, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(0.45, NonNegativeReal.INSTANCE));
        m.initAndValidate();
        return m;
    }

    @Test
    public void testModelIntegratesTheOrigin() throws Exception {
        // the density given the origin T, unconditioned, is g(T) times terms free of T; integrated
        // over T above the root age and divided by Z_n, it is the density with the origin integrated out
        for (double r : new double[]{0.0, 0.3}) {
            Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
            double x0 = 7.0;
            SABirthDeathModel given = model(tree, false, r, x0);
            double logGiven = given.calculateLogP();
            double logIntegrated = model(tree, true, r, null).calculateLogP();
            double x1 = tree.getRoot().getHeight();
            int n = tree.getLeafNodeCount();
            double c1 = given.c1, c2 = given.c2;
            // the tail of g by quadrature (Simpson on [x1, x1 + 60], with T = x1 + u)
            int steps = 60000;
            double hh = 60.0 / steps, tail = 0;
            for (int k = 0; k <= steps; k++) {
                double w = k == 0 || k == steps ? 1 : (k % 2 == 1 ? 4 : 2);
                tail += w / given.q(x1 + k * hh, c1, c2);
            }
            tail *= hh / 3;
            assertEquals(Math.log(tail), given.log_qTail(x1, c1, c2), 1e-9);
            double logZ = ExtantSampleCountNormaliser.logZ(n, 2.25, 1.05, 0.45, 0.4, r);
            // the integrated density is normalised over the sampled space: n! labellings, 2^(n-1) orientations
            double logSpace = SampleCountNormaliserTest.logFactorial(n) + (n - 1) * Math.log(2);
            assertEquals(Math.log(given.q(x0, c1, c2)) + Math.log(tail) - logZ - logSpace, logIntegrated - logGiven, 1e-9);
        }
    }

    @Test
    public void testModelNeedsAnExtantSample() throws Exception {
        Tree tree = new ZeroBranchSATreeParser("((3 : 1.5, 4 : 0.5) : 1 , (1 : 1.5, 2 : 1) : 3);", false, true, 0);
        // with every node 0.5 older, no tip is at the present
        SABirthDeathModel m = model(tree, true, 0.0, null);
        assertTrue(Double.isFinite(m.calculateLogP()));
        for (int i = 0; i < tree.getNodeCount(); i++) {
            tree.getNode(i).setHeight(tree.getNode(i).getHeight() + 0.5);
        }
        assertEquals(Double.NEGATIVE_INFINITY, m.calculateLogP());
    }

    @Test
    public void testRequiresRhoSamplingCondition() throws Exception {
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue("conditionOnSampleCount", true);
        m.setInputValue("conditionOnSampling", true);
        m.setInputValue("removalProbability", new RealScalarParam<>(0.0, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(0.4, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(2.25, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(1.05, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(0.45, NonNegativeReal.INSTANCE));
        assertThrows(IllegalArgumentException.class, m::initAndValidate);
    }

    @Test
    public void testTiming() {
        // not an assertion (machines differ): the cost per evaluation, printed
        double[][] cs = {{1, 0.5, 0.75, 0.5, 0}, {0.026, 0, 83.8, 1, 0}, {0.026, 1e-3, 83.8, 1, 0}};
        for (double[] c : cs) {
            for (int n : new int[]{100, 1000, 10000}) {
                int reps = 1000000 / n;
                double sink = 0;
                for (int i = 0; i < reps; i++) {
                    sink += ExtantSampleCountNormaliser.logZ(n, c[0] * (1 + 1e-12 * i), c[1], c[2], c[3], c[4]);
                }
                long t = System.nanoTime();
                for (int i = 0; i < reps; i++) {
                    sink += ExtantSampleCountNormaliser.logZ(n, c[0] * (1 + 1e-12 * i), c[1], c[2], c[3], c[4]);
                }
                double ms = (System.nanoTime() - t) / 1e6 / reps;
                System.out.printf("logZ n = %d %s: %.4f ms, path %d (%s)%n", n, java.util.Arrays.toString(c), ms,
                        ExtantSampleCountNormaliser.lastPath, sink);
            }
        }
    }
}

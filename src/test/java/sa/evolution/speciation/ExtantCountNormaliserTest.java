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
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Tests of the fossilized birth-death density conditioned on the number of extant samples
 * (conditionOnExtantCount), in its three modes: the origin integrated out, the root age given, the
 * origin given.
 */
public class ExtantCountNormaliserTest {

    // ------------------------------------------------------------------------------------------
    // References, independent of the closed forms: the backward equations of the number of extant
    // samples left by one lineage, e_i(t) = P_t(M = i), integrated by RK4 from e(0) = (1 - rho, rho, 0, ...),
    //   e_i' = -(lambda + mu') e_i + lambda sum_j e_j e_(i-j) + mu' [i = 0],
    // and, for the root, p(t) = P(no sample at all), p' = mu - (lambda + mu + psi) p + lambda p^2, p(0) = 1 - rho.
    // ------------------------------------------------------------------------------------------

    private static double[] extantRhs(double[] e, double lambda, double muPrime) {
        double[] d = new double[e.length];
        for (int i = 0; i < e.length; i++) {
            double conv = 0;
            for (int j = 0; j <= i; j++) {
                conv += e[j] * e[i - j];
            }
            d[i] = -(lambda + muPrime) * e[i] + lambda * conv;
        }
        d[0] += muPrime;
        return d;
    }

    private static double[] axpy(double[] x, double[] y, double a) {
        double[] z = new double[x.length];
        for (int i = 0; i < x.length; i++) {
            z[i] = x[i] + a * y[i];
        }
        return z;
    }

    private static double[] rk4(double[] e, double lambda, double muPrime, double h) {
        double[] k1 = extantRhs(e, lambda, muPrime);
        double[] k2 = extantRhs(axpy(e, k1, h / 2), lambda, muPrime);
        double[] k3 = extantRhs(axpy(e, k2, h / 2), lambda, muPrime);
        double[] k4 = extantRhs(axpy(e, k3, h), lambda, muPrime);
        double[] z = new double[e.length];
        for (int i = 0; i < e.length; i++) {
            z[i] = e[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        }
        return z;
    }

    private static double[] start(int m, double rho) {
        double[] e = new double[m + 1];
        e[0] = 1 - rho;
        if (m >= 1) {
            e[1] = rho;
        }
        return e;
    }

    /** P_T(M = m) by the backward equations. */
    static double probabilityOde(int m, double lambda, double mu, double psi, double rho, double r, double T) {
        int steps = 20000;
        double h = T / steps;
        double[] e = start(m, rho);
        for (int k = 0; k < steps; k++) {
            e = rk4(e, lambda, mu + r * psi, h);
        }
        return e[m];
    }

    /**
     * &#8747;_0^&#8734; P_T(M = m) dT by the backward equations, the integral carried as one more component
     * (the last, which the equations of the others do not see).
     */
    static double integratedOde(int m, double lambda, double mu, double psi, double rho, double r) {
        double h = 0.002;
        double[] e = start(m + 1, rho);
        e[m + 1] = 0;
        double t = 0;
        while (true) {
            e = rk4Integral(e, m, lambda, mu + r * psi, h);
            t += h;
            if (t > 5 && e[m] < 1e-13 * e[m + 1] || t > 400) {
                return e[m + 1];
            }
        }
    }

    private static double[] integralRhs(double[] y, int m, double lambda, double muPrime) {
        double[] d = extantRhs(java.util.Arrays.copyOf(y, m + 1), lambda, muPrime);
        d = java.util.Arrays.copyOf(d, m + 2);
        d[m + 1] = y[m];
        return d;
    }

    private static double[] rk4Integral(double[] y, int m, double lambda, double muPrime, double h) {
        double[] k1 = integralRhs(y, m, lambda, muPrime);
        double[] k2 = integralRhs(axpy(y, k1, h / 2), m, lambda, muPrime);
        double[] k3 = integralRhs(axpy(y, k2, h / 2), m, lambda, muPrime);
        double[] k4 = integralRhs(axpy(y, k3, h), m, lambda, muPrime);
        double[] z = new double[y.length];
        for (int i = 0; i < y.length; i++) {
            z[i] = y[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        }
        return z;
    }

    /** [y^m] F(y)^2, F(y) = E_R[y^M; at least one sample], by the backward equations. */
    static double rootOde(int m, double lambda, double mu, double psi, double rho, double r, double R) {
        int steps = 20000;
        double h = R / steps;
        double[] e = start(m, rho);
        double p = 1 - rho;
        java.util.function.DoubleUnaryOperator rp = x -> mu - (lambda + mu + psi) * x + lambda * x * x;
        for (int k = 0; k < steps; k++) {
            e = rk4(e, lambda, mu + r * psi, h);
            double l1 = rp.applyAsDouble(p), l2 = rp.applyAsDouble(p + h / 2 * l1);
            double l3 = rp.applyAsDouble(p + h / 2 * l2), l4 = rp.applyAsDouble(p + h * l3);
            p += h / 6 * (l1 + 2 * l2 + 2 * l3 + l4);
        }
        double[] f = e.clone();
        f[0] -= p;
        double z = 0;
        for (int i = 0; i <= m; i++) {
            z += f[i] * f[m - i];
        }
        return z;
    }

    // ------------------------------------------------------------------------------------------
    // The normalisers against the references
    // ------------------------------------------------------------------------------------------

    @Test
    public void testOriginGivenAgainstBackwardEquations() {
        double[][] cs = {{1, .5, .75, .5, 0, 2}, {1, .5, .75, .05, .5, 6}, {2, 1.5, 3, 1, 0, 1}, {.5, 1, .75, .5, 0, 3},
                {1, .2, 2, .3, .3, .5}, {1, .9, .1, .8, 0, 10}};
        for (double[] c : cs) {
            for (int m : new int[]{1, 2, 3, 5, 7}) {
                double expected = probabilityOde(m, c[0], c[1], c[2], c[3], c[4], c[5]);
                double actual = Math.exp(ExtantCountNormaliser.logProbability(m, c[0], c[1] + c[4] * c[2], c[3], c[5]));
                assertEquals(expected, actual, 1e-10 * expected, "m = " + m + " " + java.util.Arrays.toString(c));
            }
        }
        // values of the Python reference
        assertEquals(0.0004599308456, Math.exp(ExtantCountNormaliser.logProbability(5, 1, .5 + .5 * .75, .05, 6)), 1e-13);
        double[] expected = {0.1839397206, 0.116272079, 0.02936805494};
        int[] ms = {1, 2, 5};
        for (int i = 0; i < ms.length; i++) {
            assertEquals(expected[i], Math.exp(ExtantCountNormaliser.logProbability(ms[i], 1, .5, .5, 2)), 1e-9);
        }
    }

    @Test
    public void testIntegratedAgainstBackwardEquations() {
        double[][] cs = {{1, .5, .75, .5, 0}, {1, .5, .75, .05, .5}, {2, 1.5, 3, 1, 0}, {.5, 1, .75, .5, 0},
                {1, .2, 2, .3, .3}, {1, .5, .75, .5, 1}};
        for (double[] c : cs) {
            for (int m : new int[]{1, 2, 3, 5}) {
                double expected = integratedOde(m, c[0], c[1], c[2], c[3], c[4]);
                double actual = Math.exp(ExtantCountNormaliser.logZ(m, c[0], c[1] + c[4] * c[2], c[3]));
                assertEquals(expected, actual, 1e-9 * expected, "m = " + m + " " + java.util.Arrays.toString(c));
            }
        }
        assertEquals(0.0246914, Math.exp(ExtantCountNormaliser.logZ(3, .5, 1, .5)), 1e-7);
        assertEquals(1.0 / 3, Math.exp(ExtantCountNormaliser.logZ(3, 1, .5 + .5 * .75, .05)), 1e-15);
    }

    @Test
    public void testRootAgainstBackwardEquations() {
        double[][] cs = {{1, .5, .75, .5, 0, 2}, {1, .5, .75, .05, .5, 6}, {2, 1.5, 3, 1, 0, 1}, {.5, 1, .75, .5, 0, 3},
                {1, .2, 2, .3, .3, .5}, {1, .9, .1, .8, 0, 10}};
        for (double[] c : cs) {
            for (int m : new int[]{1, 2, 3, 7}) {
                double expected = rootOde(m, c[0], c[1], c[2], c[3], c[4], c[5]);
                double actual = Math.exp(ExtantCountNormaliser.logZRoot(m, c[0], c[1], c[2], c[3], c[4], c[5]));
                assertEquals(expected, actual, 1e-9 * expected, "m = " + m + " " + java.util.Arrays.toString(c));
            }
        }
        // values of the Python reference
        double[] expected = {0.08874596185, 0.08993196781, 0.07823489947, 0.02614982498};
        int[] ms = {1, 2, 3, 7};
        for (int i = 0; i < ms.length; i++) {
            assertEquals(expected[i], Math.exp(ExtantCountNormaliser.logZRoot(ms[i], 1, .5, .75, .5, 0, 2)), 1e-10);
        }
        assertEquals(0.00312805765, Math.exp(ExtantCountNormaliser.logZRoot(3, 1, .9, .1, .8, 0, 10)), 1e-11);
    }

    @Test
    public void testNearCritical() {
        // delta = lambda - mu' at 0 and within 1e-12 of it: the closed forms are continuous through it and
        // agree with the delta = 0 limits K = rho / (1 + lambda rho t), u = lambda rho t / (1 + lambda rho t)
        double lambda = 1, rho = 0.4, t = 3;
        double d = 1 + lambda * rho * t;
        for (int m : new int[]{1, 2, 6}) {
            double limit = Math.log(rho / d) + Math.log(1 / d) + (m - 1) * Math.log(lambda * rho * t / d);
            for (double eps : new double[]{0, 1e-12, -1e-12, 1e-9, -1e-9}) {
                double muPrime = lambda + eps;
                assertEquals(limit, ExtantCountNormaliser.logProbability(m, lambda, muPrime, rho, t), 1e-7);
                assertEquals(-Math.log(lambda * m), ExtantCountNormaliser.logZ(m, lambda, muPrime, rho), 1e-7);
            }
            // mu' = mu + r psi exactly lambda
            double expected = rootOde(m, 1, 0.5, 1, rho, 0.5, t);
            assertEquals(expected, Math.exp(ExtantCountNormaliser.logZRoot(m, 1, 0.5, 1, rho, 0.5, t)), 1e-9 * expected);
            assertEquals(probabilityOde(m, 1, 0.5, 1, rho, 0.5, t),
                    Math.exp(ExtantCountNormaliser.logProbability(m, 1, 1, rho, t)), 1e-12);
        }
        // a large origin far from criticality neither overflows nor underflows
        assertTrue(Double.isFinite(ExtantCountNormaliser.logProbability(4, 1, 3, 0.5, 1000)));
        assertTrue(Double.isFinite(ExtantCountNormaliser.logProbability(4, 3, 1, 0.5, 1000)));
        assertTrue(Double.isFinite(ExtantCountNormaliser.logZRoot(4, 1, 3, 0.5, 0.5, 0, 1000)));
    }

    @Test
    public void testInputs() {
        assertEquals(Double.NEGATIVE_INFINITY, ExtantCountNormaliser.logProbability(0, 1, .5, .5, 2));
        assertEquals(Double.NEGATIVE_INFINITY, ExtantCountNormaliser.logZ(0, 1, .5, .5));
        assertEquals(Double.NEGATIVE_INFINITY, ExtantCountNormaliser.logZRoot(0, 1, .5, .75, .5, 0, 2));
        assertEquals(Double.NEGATIVE_INFINITY, ExtantCountNormaliser.logZ(3, 1, .5, 0));
        assertEquals(Double.NEGATIVE_INFINITY, ExtantCountNormaliser.logProbability(3, 0, .5, .5, 2));
        // no sampling through time: one extant sample cannot be split over both sides of the root
        assertEquals(Double.NEGATIVE_INFINITY, ExtantCountNormaliser.logZRoot(1, 1, .5, 0, .5, 0, 2));
    }

    // ------------------------------------------------------------------------------------------
    // The model
    // ------------------------------------------------------------------------------------------

    /** one extant sample (leaf 1), root age 5 */
    static final String TREE1 = "((3 : 1.5, 4 : 0.5) : 1 , (1 : 2, 2 : 1) : 3);";
    /** three extant samples (leaves 1, 3, 4), root age 2.5 */
    static final String TREE3 = "((3 : 1.5, 4 : 1.5) : 1 , (1 : 2, 2 : 1) : 0.5);";

    static final double LAMBDA = 2.25, MU = 1.05, PSI = 0.45, RHO = 0.4;

    enum Mode { INTEGRATED, ROOT, ORIGIN }

    private static SABirthDeathModel model(Tree tree, double r, Mode mode, boolean extant, boolean conditionOnSampling) {
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        if (mode == Mode.ORIGIN) {
            m.setInputValue("origin", new RealScalarParam<>(7.0, PositiveReal.INSTANCE));
        } else if (mode == Mode.ROOT) {
            m.setInputValue("conditionOnRoot", true);
        }
        m.setInputValue("conditionOnExtantCount", extant);
        m.setInputValue("conditionOnSampling", conditionOnSampling);
        m.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
        m.initAndValidate();
        return m;
    }

    @Test
    public void testModelIdentities() throws Exception {
        for (String newick : new String[]{TREE1, TREE3}) {
            int m = newick.equals(TREE1) ? 1 : 3;
            for (double r : new double[]{0.0, 0.3}) {
                Tree tree = new ZeroBranchSATreeParser(newick, false, true, 0);
                double x1 = tree.getRoot().getHeight();
                double muPrime = MU + r * PSI;

                // origin given: the unconditioned density divided by P_x0(M = m)
                SABirthDeathModel plain = model(tree, r, Mode.ORIGIN, false, false);
                double logPlain = plain.calculateLogP();
                double logOrigin = model(tree, r, Mode.ORIGIN, true, false).calculateLogP();
                assertEquals(-ExtantCountNormaliser.logProbability(m, LAMBDA, muPrime, RHO, 7.0), logOrigin - logPlain, 1e-12);

                // origin integrated out: g(x0) = 1/q(x0) replaced by its tail above x1, divided by Z_m
                double c1 = plain.c1, c2 = plain.c2;
                double logIntegrated = model(tree, r, Mode.INTEGRATED, true, false).calculateLogP();
                assertEquals(Math.log(plain.q(7.0, c1, c2)) + plain.log_qTail(x1, c1, c2)
                                - ExtantCountNormaliser.logZ(m, LAMBDA, muPrime, RHO), logIntegrated - logPlain, 1e-12);

                // root age given: (1 - p0(x1))^2 of conditionOnSampling replaced by Z^ext_m(x1)
                double logSampling = model(tree, r, Mode.ROOT, false, true).calculateLogP();
                double logRoot = model(tree, r, Mode.ROOT, true, false).calculateLogP();
                double oneMinusP0 = plain.oneMinusP0(x1, c1, c2);
                assertEquals(2 * Math.log(oneMinusP0) - ExtantCountNormaliser.logZRoot(m, LAMBDA, MU, PSI, RHO, r, x1),
                        logRoot - logSampling, 1e-12);
                assertEquals(oneMinusP0, ExtantCountNormaliser.oneMinusP0(LAMBDA, MU, PSI, RHO, x1), 1e-15);
            }
        }
    }

    @Test
    public void testModelNeedsAnExtantSample() throws Exception {
        for (Mode mode : Mode.values()) {
            Tree tree = new ZeroBranchSATreeParser(TREE3, false, true, 0);
            SABirthDeathModel m = model(tree, 0.0, mode, true, false);
            assertTrue(Double.isFinite(m.calculateLogP()), mode.toString());
            // with every node 0.5 older, no tip is at the present: m = 0
            for (int i = 0; i < tree.getNodeCount(); i++) {
                tree.getNode(i).setHeight(tree.getNode(i).getHeight() + 0.5);
            }
            assertEquals(Double.NEGATIVE_INFINITY, m.calculateLogP(), mode.toString());
        }
    }

    @Test
    public void testModelNearCritical() throws Exception {
        // mu' = mu + r psi = lambda: finite, and continuous with a slightly supercritical death rate
        for (Mode mode : Mode.values()) {
            Tree tree = new ZeroBranchSATreeParser(TREE3, false, true, 0);
            double[] logP = new double[2];
            for (int k = 0; k < 2; k++) {
                SABirthDeathModel m = new SABirthDeathModel();
                m.setInputValue("tree", tree);
                if (mode == Mode.ORIGIN) {
                    m.setInputValue("origin", new RealScalarParam<>(7.0, PositiveReal.INSTANCE));
                } else if (mode == Mode.ROOT) {
                    m.setInputValue("conditionOnRoot", true);
                }
                m.setInputValue("conditionOnExtantCount", true);
                m.setInputValue("removalProbability", new RealScalarParam<>(0.5, UnitInterval.INSTANCE));
                m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
                m.setInputValue("birthRate", new RealScalarParam<>(1.0, PositiveReal.INSTANCE));
                m.setInputValue("deathRate", new RealScalarParam<>(k == 0 ? 0.5 : 0.5 - 1e-10, NonNegativeReal.INSTANCE));
                m.setInputValue("samplingRate", new RealScalarParam<>(1.0, NonNegativeReal.INSTANCE));
                m.initAndValidate();
                logP[k] = m.calculateLogP();
            }
            assertTrue(Double.isFinite(logP[0]), mode.toString());
            assertEquals(logP[0], logP[1], 1e-8, mode.toString());
        }
    }

    @Test
    public void testValidation() throws Exception {
        Tree tree = new ZeroBranchSATreeParser(TREE3, false, true, 0);
        for (String other : new String[]{"conditionOnSampleCount", "conditionOnSampling", "conditionOnRhoSampling"}) {
            for (boolean root : new boolean[]{false, true}) {
                SABirthDeathModel m = base(tree, RHO);
                m.setInputValue("conditionOnRoot", root);
                m.setInputValue(other, true);
                assertThrows(IllegalArgumentException.class, m::initAndValidate, other);
            }
        }
        // rho missing or zero
        SABirthDeathModel noRho = base(tree, null);
        assertThrows(IllegalArgumentException.class, noRho::initAndValidate);
        SABirthDeathModel zeroRho = base(tree, 0.0);
        assertThrows(IllegalArgumentException.class, zeroRho::initAndValidate);
        // without conditionOnExtantCount, no origin and no root condition is still an error
        SABirthDeathModel none = base(tree, RHO);
        none.setInputValue("conditionOnExtantCount", false);
        assertThrows(IllegalArgumentException.class, none::initAndValidate);
        // the root mode needs neither conditionOnSampling nor conditionOnRhoSampling
        SABirthDeathModel root = base(tree, RHO);
        root.setInputValue("conditionOnRoot", true);
        root.initAndValidate();
        assertTrue(Double.isFinite(root.calculateLogP()));
    }

    private static SABirthDeathModel base(Tree tree, Double rho) {
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue("conditionOnExtantCount", true);
        m.setInputValue("removalProbability", new RealScalarParam<>(0.0, UnitInterval.INSTANCE));
        if (rho != null) {
            m.setInputValue("rho", new RealScalarParam<>(rho, UnitInterval.INSTANCE));
        }
        m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
        return m;
    }
}

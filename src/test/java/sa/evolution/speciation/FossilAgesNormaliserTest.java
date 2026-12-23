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
 * Tests of the fossilized birth-death density given the samples (conditionOnFossilAges): the density of
 * SABirthDeathModel, the origin integrated out, divided by FossilAgesNormaliser, integrates to one over
 * the trees with the same extant samples and the same fossil ages.
 */
public class FossilAgesNormaliserTest {

    static final double LAMBDA = 1.0, MU = 0.5, PSI = 0.7, RHO = 0.6;

    private static SABirthDeathModel model(String newick, double r) throws Exception {
        Tree tree = new ZeroBranchSATreeParser(newick, false, true, 0);
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue("conditionOnFossilAges", true);
        m.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
        m.initAndValidate();
        return m;
    }

    private static double density(String newick, double r) throws Exception {
        return Math.exp(model(newick, r).calculateLogP());
    }

    /** &#8747;_a^&#8734; f, by the midpoint rule in z, x = a + z / (1 - z). */
    interface F { double at(double x) throws Exception; }

    private static double tail(F f, double a, int n) throws Exception {
        double s = 0;
        for (int i = 0; i < n; i++) {
            double z = (i + 0.5) / n;
            double x = a + z / (1 - z);
            s += f.at(x) / ((1 - z) * (1 - z));
        }
        return s / n;
    }

    /** &#8747;_a^b f by the midpoint rule. */
    private static double range(F f, double a, double b, int n) throws Exception {
        double s = 0;
        for (int i = 0; i < n; i++) {
            s += f.at(a + (i + 0.5) * (b - a) / n);
        }
        return s * (b - a) / n;
    }

    /** One extant sample E and one fossil F of age s: F a sampled ancestor of E, or a tip. */
    @Test
    public void testOneFossilIntegratesToOne() throws Exception {
        double s = 0.8;
        for (double r : new double[]{0.0, 0.4}) {
            // both orientations of the root, as the sampler visits them: F to the right or to the left
            double sa = density("(E:" + s + ",F:0.0);", r) + density("(F:0.0,E:" + s + ");", r);
            double tip = tail(x1 -> density("(E:" + x1 + ",F:" + (x1 - s) + ");", r)
                    + density("(F:" + (x1 - s) + ",E:" + x1 + ");", r), s, 4000);
            assertEquals(1.0, sa + tip, 1e-5, "r = " + r);
        }
    }

    /**
     * Two extant samples E1, E2 and one fossil F of age s: the six trees (F a tip in three topologies, or a
     * sampled ancestor of E1, of E2 or of their ancestor above the root).
     */
    @Test
    public void testTwoExtantOneFossilIntegratesToOne() throws Exception {
        double s = 0.5, r = 0.3;
        int n = 300;
        // F a tip: ((E1,E2):h,F) root x1 > max(h, s), h < x1; ((Ei,F):h,Ej) with s < h < x1
        double cherry = tail(x1 -> range(h -> density("((E1:" + h + ",E2:" + h + "):" + (x1 - h) + ",F:" + (x1 - s) + ");", r),
                0, x1, n), s, n);
        double withF = 2 * tail(x1 -> range(h -> density("((E1:" + h + ",F:" + (h - s) + "):" + (x1 - h) + ",E2:" + x1 + ");", r),
                s, x1, n), s, n);
        // F a sampled ancestor: on Ei below the root h > s, or above the root h < s (the root is F)
        double saBelow = 2 * tail(h -> density("((E1:" + s + ",F:0.0):" + (h - s) + ",E2:" + h + ");", r), s, 4000);
        double saAbove = range(h -> density("((E1:" + h + ",E2:" + h + "):" + (s - h) + ",F:0.0);", r), 0, s, 4000);
        // each tree in its orientations(3) = 4 orientations, as the sampler visits them
        assertEquals(1.0, orientations(3) * (cherry + withF + saBelow + saAbove), 2e-4);
    }

    /**
     * References from an independent route: n! times the normaliser of the labelled law, whose integral over
     * the fossil ages was checked against the probability of k fossils and m extant samples, itself checked
     * against the backward equations.
     */
    @Test
    public void testReferenceValues() {
        assertEquals(-3.37874403075074, FossilAgesNormaliser.logZ(2, new double[]{0.4, 1.3}, 1, .5, .7, .6, .3), 1e-11);
        assertEquals(-6.50155363360883, FossilAgesNormaliser.logZ(3, new double[]{2.5, 0.2, 0.9}, 2, 1.5, 1, 1.0, 0), 1e-11);
        assertEquals(-4.75625988224227, FossilAgesNormaliser.logZ(1, new double[]{0.3, 0.8, 1.1, 2.0}, .5, 1, .75, .5, 0), 1e-11);
        assertEquals(-5.28161088815924, FossilAgesNormaliser.logZ(4, new double[]{0.05, 0.5}, 1, .2, 2, .3, .9), 1e-11);
    }

    /** The state recursion directly: a_j(u) moved by Taylor shifts between the fossils, in plain u. */
    static double logZDirect(int m, double[] ages, double lambda, double mu, double psi, double rho, double r) {
        double c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
        double c2 = -(lambda - mu - 2 * lambda * rho - psi) / c1;
        double uInf = Math.exp(FossilAgesNormaliser.logD(0, lambda, c1, c2));
        double[] sorted = ages.clone();
        java.util.Arrays.sort(sorted);
        int n = m + ages.length;
        double[] b = new double[n + 2];         // b_j = j! (j-1)! a_j, b_j' = b_(j+1)
        double fm = 1;
        for (int i = 2; i <= m; i++) fm *= i;
        double fm1 = fm / m;
        b[m] = fm * fm1 * Math.pow(4 * rho, m);
        double u = 0;
        for (double s : sorted) {
            double us = uInf - Math.exp(FossilAgesNormaliser.logD(s, lambda, c1, c2));
            b = shift(b, us - u);
            u = us;
            double w = psi * Math.exp(FossilAgesNormaliser.logQ(s, c1, c2)) * FossilAgesNormaliser.p0s(s, lambda, mu, psi, rho, r, c1, c2);
            double[] nb = new double[b.length];
            for (int j = 1; j < b.length; j++) {
                nb[j] = j * (psi * (1 - r) * b[j] + w * (j - 1) * b[j - 1]);
            }
            b = nb;
        }
        // Z = (1/lambda) &#8747;_u^uInf a_1 = (1/lambda) &#8747; b_1 = (1/lambda) (b_0(uInf) - b_0(u)), b_0 set to 0 at u
        b[0] = 0;
        double[] e = shift(b, uInf - u);
        return Math.log(e[0]) - Math.log(lambda);
    }

    private static double[] shift(double[] b, double d) {
        double[] z = new double[b.length];
        for (int j = 0; j < b.length; j++) {
            double t = 1;
            for (int i = 0; j + i < b.length; i++) {
                z[j] += b[j + i] * t;
                t *= d / (i + 1);
            }
        }
        return z;
    }

    @Test
    public void testAgainstDirectRecursion() {
        java.util.Random rng = new java.util.Random(7);
        for (int t = 0; t < 40; t++) {
            int m = 1 + rng.nextInt(6), k = rng.nextInt(7);
            double[] ages = new double[k];
            for (int i = 0; i < k; i++) ages[i] = 3 * rng.nextDouble();
            double lambda = 0.3 + 2 * rng.nextDouble(), mu = 2 * rng.nextDouble(), psi = 0.1 + rng.nextDouble();
            double rho = 0.05 + 0.95 * rng.nextDouble(), r = rng.nextInt(3) == 0 ? 0 : rng.nextDouble();
            double a = FossilAgesNormaliser.logZ(m, ages, lambda, mu, psi, rho, r);
            double b = logZDirect(m, ages, lambda, mu, psi, rho, r);
            assertEquals(b, a, 1e-9 * Math.max(1, Math.abs(b)), "case " + t);
        }
    }

    /**
     * Many fossils: the coefficients of the recursion span more than the range of a double, and the smallest,
     * from which the value is read, must not be lost. The expected values are from the recursion in 60-digit
     * decimal arithmetic.
     */
    @Test
    public void testManyFossils() {
        double lambda = 1.5, mu = 0.5, psi = 0.4, rho = 0.7, X = 6;
        java.util.Random rng = new java.util.Random(7);
        double[] ages = new double[1000];
        for (int i = 0; i < ages.length; i++) ages[i] = 5 * (0.001 + 0.998 * rng.nextDouble());
        double c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
        double c2 = -(lambda - mu - 2 * lambda * rho - psi) / c1;
        double logQ = FossilAgesNormaliser.logQ(X, c1, c2);
        // log Phi(u_inf), log Phi'(u_X), log Phi''(u_X) with 50 extant samples
        assertEquals(3787.0364209152613,
                FossilAgesNormaliser.logZ(50, ages, lambda, mu, psi, rho, 0) + Math.log(lambda), 1e-8);
        assertEquals(3783.4012088532672,
                FossilAgesNormaliser.logZOrigin(50, ages, lambda, mu, psi, rho, 0, X) + logQ, 1e-8);
        assertEquals(3797.6834059506523,
                FossilAgesNormaliser.logZRoot(50, ages, lambda, mu, psi, rho, 0, X) - Math.log(lambda) + 2 * logQ, 1e-8);
    }

    /** The recursion on the ratios of the coefficients agrees with the one on their logarithms. */
    @Test
    public void testAgainstLogRecursion() {
        java.util.Random rng = new java.util.Random(11);
        for (int t = 0; t < 40; t++) {
            int m = 1 + rng.nextInt(60), k = rng.nextInt(t < 35 ? 80 : 1500), e = rng.nextInt(3);
            double[] ages = new double[k];
            for (int i = 0; i < k; i++) ages[i] = 0.01 + 3 * rng.nextDouble();
            java.util.Arrays.sort(ages);
            double lambda = 0.3 + 2 * rng.nextDouble(), mu = 2 * rng.nextDouble(), psi = 0.1 + rng.nextDouble();
            double rho = 0.05 + 0.95 * rng.nextDouble(), r = rng.nextInt(3) == 0 ? 0 : rng.nextDouble();
            double X = e == 0 ? Double.POSITIVE_INFINITY : 3.5;
            if (e == 2 && m + k < 2) continue;
            double c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
            double c2 = -(lambda - mu - 2 * lambda * rho - psi) / c1;
            double a = FossilAgesNormaliser.logZ(m, ages, lambda, mu, psi, rho, r, X, e);
            double l = FossilAgesNormaliser.logCoefByLogs(m, ages, lambda, mu, psi, rho, r, X, e, c1, c2);
            double b = e == 0 ? l - Math.log(lambda)
                    : e == 1 ? l - FossilAgesNormaliser.logQ(X, c1, c2)
                    : Math.log(2 * lambda) + l - 2 * FossilAgesNormaliser.logQ(X, c1, c2);
            assertEquals(b, a, 1e-9 * Math.max(1, Math.abs(b)), "case " + t);
        }
    }

    /** O(k^2): 1000 fossils and 200 extant samples well within a millisecond-scale budget. */
    @Test
    public void testSpeed() {
        java.util.Random rng = new java.util.Random(1);
        double[] ages = new double[1000];
        for (int i = 0; i < ages.length; i++) ages[i] = 50 * rng.nextDouble();
        double z = 0;
        for (int i = 0; i < 200; i++) z += FossilAgesNormaliser.logZ(200, ages, 1, .5, .3, .5, .2);   // warm-up
        long t0 = System.nanoTime();
        int reps = 200;
        for (int i = 0; i < reps; i++) z += FossilAgesNormaliser.logZ(200, ages, 1, .5, .3, .5, .2);
        double ms = (System.nanoTime() - t0) / 1e6 / reps;
        System.out.println("FossilAgesNormaliser, 1000 fossils, 200 extant: " + ms + " ms");
        assertTrue(Double.isFinite(z));
        assertTrue(ms < 20, "took " + ms + " ms");
    }

    @Test
    public void testValidation() throws Exception {
        Tree tree = new ZeroBranchSATreeParser("((E1:1,F:0.5):1,E2:2);", false, true, 0);
        for (String other : new String[]{"conditionOnSampling", "conditionOnRhoSampling",
                "conditionOnExtantCount", "conditionOnSampleCount"}) {
            SABirthDeathModel m = new SABirthDeathModel();
            m.setInputValue("tree", tree);
            m.setInputValue("conditionOnFossilAges", true);
            m.setInputValue(other, true);
            m.setInputValue("removalProbability", new RealScalarParam<>(0.0, UnitInterval.INSTANCE));
            m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
            m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
            m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
            m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
            assertThrows(IllegalArgumentException.class, m::initAndValidate, other);
        }
    }

    /**
     * The number of orientations in which the sampler visits a tree with n samples: each of its n - 1 internal
     * nodes, the fake node of a sampled ancestor included, has a left and a right child.
     */
    static double orientations(int n) {
        return Math.pow(2, n - 1);
    }
}

package sa.evolution.speciation;

import beast.base.evolution.tree.Tree;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import org.junit.jupiter.api.Test;
import sa.util.ZeroBranchSATreeParser;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * conditionOnExtantAndFossilCounts and conditionOnFossilAges given the root age (conditionOnRoot) or the origin:
 * the normalised densities integrate to one over every tree with the same samples (and fossil ages).
 */
public class FossilRootOriginTest {

    static final double LAMBDA = 1.0, MU = 0.5, PSI = 0.7, RHO = 0.6, R_REMOVAL = 0.3;

    enum Mode { ROOT, ORIGIN }

    private static double density(String newick, String option, Mode mode, double age) throws Exception {
        Tree tree = new ZeroBranchSATreeParser(newick, false, true, 0);
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue(option, true);
        if (mode == Mode.ROOT) {
            m.setInputValue("conditionOnRoot", true);
        } else {
            m.setInputValue("origin", new RealScalarParam<>(age, PositiveReal.INSTANCE));
        }
        m.setInputValue("removalProbability", new RealScalarParam<>(R_REMOVAL, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
        m.initAndValidate();
        return Math.exp(m.calculateLogP());
    }

    interface F { double at(double x) throws Exception; }

    private static double range(F f, double a, double b, int n) throws Exception {
        double s = 0;
        for (int i = 0; i < n; i++) {
            s += f.at(a + (i + 0.5) * (b - a) / n);
        }
        return s * (b - a) / n;
    }

    static final String AGES = "conditionOnFossilAges", COUNTS = "conditionOnExtantAndFossilCounts";

    /** Given the root age R: E1, E2 and a fossil F of age s, all five tree shapes with a bifurcation at R. */
    private static double rootTwoExtantOneFossil(String option, double s, double R, int n) throws Exception {
        double cherry = range(h -> density("((E1:" + h + ",E2:" + h + "):" + (R - h) + ",F:" + (R - s) + ");", option, Mode.ROOT, 0), 0, R, n);
        double withF = 2 * range(h -> density("((E1:" + h + ",F:" + (h - s) + "):" + (R - h) + ",E2:" + R + ");", option, Mode.ROOT, 0), s, R, n);
        double sa = 2 * density("((E1:" + s + ",F:0.0):" + (R - s) + ",E2:" + R + ");", option, Mode.ROOT, 0);
        return cherry + withF + sa;
    }

    /** Given the origin T: E and a fossil F of age s, F a sampled ancestor at the top, or a tip. */
    private static double originOneExtantOneFossil(String option, double s, double T, int n) throws Exception {
        double sa = density("(E:" + s + ",F:0.0);", option, Mode.ORIGIN, T);
        double tip = range(x1 -> density("(E:" + x1 + ",F:" + (x1 - s) + ");", option, Mode.ORIGIN, T), s, T, n);
        return sa + tip;
    }

    @Test
    public void testFossilAgesRoot() throws Exception {
        assertEquals(1.0, orientations(3) * rootTwoExtantOneFossil(AGES, 0.6, 1.5, 4000), 1e-6);
        assertEquals(1.0, orientations(2) * density("(E:1.5,F:0.9);", AGES, Mode.ROOT, 0), 1e-12);
        assertEquals(1.0, orientations(2) * density("(E1:1.5,E2:1.5);", AGES, Mode.ROOT, 0), 1e-12);
    }

    @Test
    public void testFossilAgesOrigin() throws Exception {
        assertEquals(1.0, orientations(2) * originOneExtantOneFossil(AGES, 0.6, 2.0, 4000), 1e-6);
        assertEquals(1.0, orientations(2) * range(h -> density("(E1:" + h + ",E2:" + h + ");", AGES, Mode.ORIGIN, 2.0), 0, 2.0, 4000), 1e-6);
    }

    @Test
    public void testCountsRoot() throws Exception {
        double R = 1.5;
        assertEquals(1.0, orientations(2) * range(s -> density("(E:" + R + ",F:" + (R - s) + ");", COUNTS, Mode.ROOT, 0), 0, R, 4000), 1e-6);
        assertEquals(1.0, orientations(2) * density("(E1:1.5,E2:1.5);", COUNTS, Mode.ROOT, 0), 1e-12);
        assertEquals(1.0, orientations(3) * range(s -> rootTwoExtantOneFossil(COUNTS, s, R, 300), 0, R, 300), 1e-4);
    }

    @Test
    public void testCountsOrigin() throws Exception {
        double T = 2.0;
        assertEquals(1.0, orientations(2) * range(s -> originOneExtantOneFossil(COUNTS, s, T, 300), 0, T, 300), 1e-4);
        assertEquals(1.0, orientations(2) * range(h -> density("(E1:" + h + ",E2:" + h + ");", COUNTS, Mode.ORIGIN, T), 0, T, 4000), 1e-6);
    }

    /** References: the prototype, checked against the backward equations of (fossils, extant samples). */
    @Test
    public void testCountReferences() {
        double[][] cases = {
                {1, .5, .7, .6, .3, 1, 1, 1.5, -2.72235424560913, -3.8048117631144},
                {1, .5, .7, .6, .3, 2, 2, 2.0, -3.88900716935583, -4.42193125734506},
                {2, 1.5, 1, 1.0, 0, 3, 3, 1.2, -4.49535445361878, -4.94206591886641},
                {.5, 1, .75, .5, 0, 4, 1, 3.0, -4.7019759375014, -4.86955673789826},
                {1, .2, 2, .3, .9, 0, 2, 0.8, -5.44813967163884, -6.48421567528446},
                {1.2, .3, .6, .4, .2, 20, 8, 2.5, -8.22024604429508, -7.07623154965542}};
        for (double[] c : cases) {
            int k = (int) c[5], m = (int) c[6];
            assertEquals(c[8], FossilCountNormaliser.logZOrigin(k, m, c[0], c[1], c[2], c[3], c[4], c[7]), 1e-10, "origin " + k + "," + m);
            assertEquals(c[9], FossilCountNormaliser.logZRoot(k, m, c[0], c[1], c[2], c[3], c[4], c[7]), 1e-10, "root " + k + "," + m);
        }
    }

    /** Z_ages integrated over a fossil age gives m! k! times the count normaliser (times lambda at the root). */
    @Test
    public void testAgesIntegrateToCounts() throws Exception {
        double[][] cases = {{1, .5, .7, .6, .3}, {2, 1.5, 1, 1.0, 0}, {.5, 1, .75, .5, 0}};
        for (double[] c : cases) {
            for (int m = 1; m <= 3; m++) {
                final int mm = m;
                double X = 1.7;
                double o = range(s -> Math.exp(FossilAgesNormaliser.logZOrigin(mm, new double[]{s}, c[0], c[1], c[2], c[3], c[4], X)), 0, X, 20000);
                double eo = Math.exp(FossilCountNormaliser.logZOrigin(1, m, c[0], c[1], c[2], c[3], c[4], X)) * factorial(m);
                assertEquals(eo, o, 1e-7 * eo, "origin m = " + m);
                double rt = range(s -> Math.exp(FossilAgesNormaliser.logZRoot(mm, new double[]{s}, c[0], c[1], c[2], c[3], c[4], X)), 0, X, 20000);
                double er = Math.exp(FossilCountNormaliser.logZRoot(1, m, c[0], c[1], c[2], c[3], c[4], X)) * factorial(m) * c[0];
                assertEquals(er, rt, 1e-7 * er, "root m = " + m);
            }
        }
    }

    private static double factorial(int n) {
        double f = 1;
        for (int i = 2; i <= n; i++) f *= i;
        return f;
    }

    @Test
    public void testSpeed() {
        java.util.Random rng = new java.util.Random(1);
        double[] ages = new double[1000];
        for (int i = 0; i < ages.length; i++) ages[i] = 20 * rng.nextDouble();
        double z = 0;
        for (int i = 0; i < 100; i++) {
            z += FossilCountNormaliser.logZRoot(1000, 200, 1, .5, .3, .5, .2, 25.0);
            z += FossilAgesNormaliser.logZRoot(200, ages, 1, .5, .3, .5, .2, 25.0);
        }
        long t0 = System.nanoTime();
        for (int i = 0; i < 100; i++) z += FossilCountNormaliser.logZRoot(1000, 200, 1, .5, .3, .5, .2, 25.0);
        long t1 = System.nanoTime();
        for (int i = 0; i < 100; i++) z += FossilAgesNormaliser.logZRoot(200, ages, 1, .5, .3, .5, .2, 25.0);
        long t2 = System.nanoTime();
        System.out.println("root forms, 1000 fossils, 200 extant: counts " + (t1 - t0) / 1e8 + " ms, ages " + (t2 - t1) / 1e8 + " ms");
        assertEquals(true, Double.isFinite(z));
    }

    /**
     * The number of orientations in which the sampler visits a tree with n samples: each of its n - 1 internal
     * nodes, the fake node of a sampled ancestor included, has a left and a right child.
     */
    static double orientations(int n) {
        return Math.pow(2, n - 1);
    }
}

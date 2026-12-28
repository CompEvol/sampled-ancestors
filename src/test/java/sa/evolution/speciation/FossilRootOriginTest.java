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
 * conditionOnFossilAges given the root age (conditionOnRoot) or the origin: the density integrates to one over
 * every tree with the same taxa and fossil ages.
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

    static final String AGES = "conditionOnFossilAges";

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
        assertEquals(1.0, rootTwoExtantOneFossil(AGES, 0.6, 1.5, 4000), 1e-6);
        assertEquals(1.0, density("(E:1.5,F:0.9);", AGES, Mode.ROOT, 0), 1e-12);
        assertEquals(1.0, density("(E1:1.5,E2:1.5);", AGES, Mode.ROOT, 0), 1e-12);
    }

    @Test
    public void testFossilAgesOrigin() throws Exception {
        assertEquals(1.0, originOneExtantOneFossil(AGES, 0.6, 2.0, 4000), 1e-6);
        assertEquals(1.0, range(h -> density("(E1:" + h + ",E2:" + h + ");", AGES, Mode.ORIGIN, 2.0), 0, 2.0, 4000), 1e-6);
    }

    @Test
    public void testSpeed() {
        java.util.Random rng = new java.util.Random(1);
        double[] ages = new double[1000];
        for (int i = 0; i < ages.length; i++) ages[i] = 20 * rng.nextDouble();
        double z = 0;
        for (int i = 0; i < 100; i++) {
            z += FossilAgesNormaliser.logZRoot(200, ages, 1, .5, .3, .5, .2, 25.0);
        }
        long t1 = System.nanoTime();
        for (int i = 0; i < 100; i++) z += FossilAgesNormaliser.logZRoot(200, ages, 1, .5, .3, .5, .2, 25.0);
        long t2 = System.nanoTime();
        System.out.println("root form, 1000 fossils, 200 extant: " + (t2 - t1) / 1e8 + " ms");
        assertEquals(true, Double.isFinite(z));
    }
}

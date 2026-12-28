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
 * Tests of the fossilized birth-death density given the extant and the fossil taxa, the origin integrated out:
 * the density of the tree given the taxa and their ages (SABirthDeathModel with conditionOnFossilAges) times the
 * density of the fossil ages given the taxa (SABirthDeathTaxaModel) integrates to one over all trees on those
 * taxa, the fossil ages included.
 */
public class FossilCountNormaliserTest {

    static final double LAMBDA = 1.0, MU = 0.5, PSI = 0.7, RHO = 0.6;

    private static double density(String newick, double r) throws Exception {
        Tree tree = new ZeroBranchSATreeParser(newick, false, true, 0);
        double logP = 0;
        for (SABirthDeathModel m : new SABirthDeathModel[]{new SABirthDeathModel(), new SABirthDeathTaxaModel()}) {
            m.setInputValue("tree", tree);
            if (!(m instanceof SABirthDeathTaxaModel)) {
                m.setInputValue("conditionOnFossilAges", true);
            }
            m.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
            m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
            m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
            m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
            m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
            m.initAndValidate();
            logP += m.calculateLogP();
        }
        return Math.exp(logP);
    }

    interface F { double at(double x) throws Exception; }

    /** &#8747;_a^&#8734; f by the midpoint rule in z, x = a + z / (1 - z). */
    private static double tail(F f, double a, int n) throws Exception {
        double s = 0;
        for (int i = 0; i < n; i++) {
            double z = (i + 0.5) / n;
            double v = f.at(a + z / (1 - z));
            s += (Double.isFinite(v) ? v : 0) / ((1 - z) * (1 - z));   // ages where q overflows contribute nothing
        }
        return s / n;
    }

    /** One extant sample and one fossil: F a sampled ancestor of E or a tip, its age s integrated too. */
    @Test
    public void testOneFossilIntegratesToOne() throws Exception {
        for (double r : new double[]{0.0, 0.4}) {
            // each labelled tree once, whichever child is stored on the left
            double sa = tail(s -> density("(E:" + s + ",F:0.0);", r), 0, 3000);
            double tip = tail(s -> tail(x1 -> density("(E:" + x1 + ",F:" + (x1 - s) + ");", r), s, 400), 0, 400);
            assertEquals(1.0, sa + tip, 2e-4, "r = " + r);
        }
    }

    /** Two extant samples, no fossil: the cherry height integrated. */
    @Test
    public void testNoFossilIntegratesToOne() throws Exception {
        double total = tail(h -> density("(E1:" + h + ",E2:" + h + ");", 0.3), 0, 4000);
        assertEquals(1.0, total, 1e-6);
    }

    /** Z_ages integrated over the ages gives m! k! Z_{k,m}: the two normalisers agree. */
    @Test
    public void testAgreesWithFossilAgesNormaliser() throws Exception {
        double[][] cases = {{1, .5, .7, .6, .3}, {2, 1.5, 1, 1.0, 0}, {.5, 1, .75, .5, 0}};
        for (double[] c : cases) {
            for (int m = 1; m <= 3; m++) {
                final int mm = m;
                double one = tail(s -> Math.exp(FossilAgesNormaliser.logZ(mm, new double[]{s}, c[0], c[1], c[2], c[3], c[4])), 0, 20000);
                double expected = Math.exp(FossilCountNormaliser.logZ(1, m, c[0], c[1], c[2], c[3], c[4])) * factorial(m);
                assertEquals(expected, one, 1e-6 * expected);
            }
        }
    }

    private static double factorial(int n) {
        double f = 1;
        for (int i = 2; i <= n; i++) f *= i;
        return f;
    }

    /** References computed at 100 digits from the series, and for small cases checked against a contour integral. */
    @Test
    public void testReferenceValues() {
        double[][] cases = {
                {1, .5, .7, .6, .3, 0, 1, -0.944304637375499},
                {1, .5, .7, .6, .3, 1, 1, -1.74964514185483},
                {1, .5, .7, .6, .3, 2, 2, -2.93124903038559},
                {2, 1.5, 1, 1.0, 0, 3, 3, -4.10135828290415},
                {.5, 1, .75, .5, 0, 4, 1, -3.49496853709186},
                {1, .2, 2, .3, .9, 2, 4, -9.50116334539594},
                {1.3, .4, .2, .8, .1, 150, 40, -96.2681617800391},
                {.7, .9, 1.5, .05, 0, 80, 120, -393.047655352445}};
        for (double[] c : cases) {
            double z = FossilCountNormaliser.logZ((int) c[5], (int) c[6], c[0], c[1], c[2], c[3], c[4]);
            assertEquals(c[7], z, 1e-11 * Math.max(1, Math.abs(c[7])), java.util.Arrays.toString(c));
        }
    }

    /**
     * With no fossil and no sampling through time it is the integral over the origin of the probability of m
     * extant samples: 1/(lambda m) for lambda >= mu, else (lambda rho / (lambda rho + mu - lambda))^m / (lambda m).
     */
    @Test
    public void testNoFossilsNoSampling() {
        for (int m = 1; m < 6; m++) {
            assertEquals(-Math.log(1.0 * m), FossilCountNormaliser.logZ(0, m, 1.0, 0.4, 0.0, 0.7, 0.0), 1e-12);
            assertEquals(m * Math.log(0.5 * 0.7 / (0.5 * 0.7 + 0.9 - 0.5)) - Math.log(0.5 * m),
                    FossilCountNormaliser.logZ(0, m, 0.5, 0.9, 0.0, 0.7, 0.0), 1e-12);
        }
    }

    @Test
    public void testSpeed() {
        double z = 0;
        for (int i = 0; i < 200; i++) z += FossilCountNormaliser.logZ(1000, 200, 1, .5, .3, .5, .2);
        long t0 = System.nanoTime();
        int reps = 200;
        for (int i = 0; i < reps; i++) z += FossilCountNormaliser.logZ(1000, 200, 1, .5, .3, .5, .2);
        double ms = (System.nanoTime() - t0) / 1e6 / reps;
        System.out.println("FossilCountNormaliser, 1000 fossils, 200 extant: " + ms + " ms");
        assertTrue(Double.isFinite(z));
        assertTrue(ms < 20, "took " + ms + " ms");
    }
}

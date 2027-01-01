package sa.evolution.speciation;

import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeParser;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Tests of the law of the taxa (SABirthDeathTaxaModel) and of its product with the density of the tree given the
 * taxa and their ages (SABirthDeathModel with conditionOnFossilAges). The reference values are from phylolean's
 * reference programs, which are proved to compute the laws (CODEPhylo/phylolean#103).
 */
public class SABirthDeathTaxaModelTest {

    /** A model on the tree: mode is an origin, 0 for the root age, or -1 for neither. */
    private static SABirthDeathModel model(SABirthDeathModel m, String newick, double lambda, double mu, double psi,
                                           double rho, double r, double mode, String... flags) throws Exception {
        Tree tree = new TreeParser(newick, false);
        m.setInputValue("tree", tree);
        m.setInputValue("birthRate", new RealScalarParam<>(lambda, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(mu, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(psi, NonNegativeReal.INSTANCE));
        m.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(rho, UnitInterval.INSTANCE));
        for (String flag : flags) {
            m.setInputValue(flag, true);
        }
        if (mode > 0) {
            m.setInputValue("origin", new RealScalarParam<>(mode, PositiveReal.INSTANCE));
        } else if (mode == 0) {
            m.setInputValue("conditionOnRoot", true);
        }
        m.initAndValidate();
        return m;
    }

    private static double taxa(String newick, double lambda, double mu, double psi, double rho, double r, double mode)
            throws Exception {
        return model(new SABirthDeathTaxaModel(), newick, lambda, mu, psi, rho, r, mode).calculateLogP();
    }

    private static double prior(String newick, double lambda, double mu, double psi, double rho, double r, double mode)
            throws Exception {
        return model(new SABirthDeathModel(), newick, lambda, mu, psi, rho, r, mode, "conditionOnFossilAges").calculateLogP();
    }

    /**
     * Given the origin, or the root age: the density of the number of taxa and their ages, and the density of
     * the tree given them.
     */
    @Test
    public void testGivenOriginOrRootAge() throws Exception {
        // newick, lambda, mu, psi, rho, origin (or 0: given the root age), log density of the tree given the
        // taxa and ages, log density of the taxa
        Object[][] cases = {
                {"((A:1.0,B:0.4):0.5,C:1.5);", 1.5, 0.5, 0.4, 0.7, 2.5, -3.4517000362829897, -5.913017018047985},
                {"((A:1.0,B:0.4):0.5,C:1.5);", 1.5, 0.5, 0.4, 0.7, 0.0, -2.2395097803067356, -5.582293502848219},
                {"((A:1.0,B:0.4):0.5,C:1.5);", 0.8, 1.1, 0.6, 1.0, 2.5, -3.9578913641903997, -5.904590715062189},
                {"((A:0.6,B:0.0):0.9,C:1.5);", 1.5, 0.5, 0.4, 0.7, 2.5, -2.5821754480012435, -5.913017018047985},
                {"((A:0.6,B:0.0):0.9,C:1.5);", 0.8, 1.1, 0.6, 1.0, 0.0, -1.2382320093052472, -4.810526861292272},
                {"(((A:0.5,B:0.3):0.4,C:0.9):0.6,D:0.7);", 1.0, 0.7, 0.3, 0.5, 2.5, -3.988375843932173, -6.398876947211618},
                {"(((A:0.5,B:0.0):0.4,C:0.2):0.6,D:0.3);", 2.0, 0.1, 0.05, 1.0, 0.0, -3.268939774332975, -17.157506444469693},
                {"(((A:0.3,B:0.3):0.4,C:0.0):0.5,(D:0.5,E:0.0):0.2);", 1.5, 0.5, 0.4, 0.7, 2.5, -3.6346254323372795, -9.09026180146823},
                {"(((A:0.3,B:0.3):0.4,C:0.0):0.5,(D:0.5,E:0.0):0.2);", 0.5, 1.5, 0.8, 0.2, 0.0, -3.3568015514396174, -7.804487946173539}};
        for (Object[] c : cases) {
            String newick = (String) c[0];
            double lambda = (double) c[1], mu = (double) c[2], psi = (double) c[3], rho = (double) c[4], mode = (double) c[5];
            assertEquals((double) c[6], prior(newick, lambda, mu, psi, rho, 0, mode), 1e-10, newick);
            assertEquals((double) c[7], taxa(newick, lambda, mu, psi, rho, 0, mode), 1e-10, newick);
        }
    }

    /**
     * With neither: the density of the fossil ages given the extant and the fossil taxa, the origin integrated
     * out. The references are the density of the tree given the taxa and ages and the density of the tree given
     * the extant and the fossil taxa, the ages random; the law of the ages is their ratio.
     */
    @Test
    public void testOriginIntegratedOut() throws Exception {
        Object[][] cases = {
                {"((A:1.0,B:0.4):0.5,C:1.5);", 1.5, 0.5, 0.4, 0.7, -4.512705057947459, -5.0018845816330995},
                {"((A:1.0,B:0.4):0.5,C:1.5);", 1.0, 0.7, 0.3, 0.5, -3.3330018390879905, -3.899108129697212},
                {"(((A:0.5,B:0.3):0.4,C:0.9):0.6,D:0.7);", 1.5, 0.5, 0.4, 0.7, -5.24197687384137, -6.115740324055871},
                {"(((A:0.3,B:0.3):0.4,C:0.2):0.5,(D:0.6,E:0.4):0.2);", 1.0, 0.7, 0.3, 0.5, -5.156282056143981, -6.979369820264216},
                {"((A:0.6,B:0.0):0.9,C:1.5);", 1.5, 0.5, 0.4, 0.7, -3.643180469665714, -4.132359993351353},
                {"(((A:0.5,B:0.0):0.4,C:0.2):0.6,D:0.3);", 1.0, 0.7, 0.3, 0.5, -2.8714464759322946, -5.595920037803617},
                {"(((A:0.3,B:0.3):0.4,C:0.0):0.5,(D:0.5,E:0.0):0.2);", 1.5, 0.5, 0.4, 0.7, -3.433096657854416, -5.313949976976641},
                {"((A:0.7,B:0.7):0.5,C:0.0);", 1.0, 0.7, 0.3, 0.5, -1.0307654727388451, -2.2541388323542657}};
        for (Object[] c : cases) {
            String newick = (String) c[0];
            double lambda = (double) c[1], mu = (double) c[2], psi = (double) c[3], rho = (double) c[4];
            assertEquals((double) c[5], prior(newick, lambda, mu, psi, rho, 0, -1), 1e-10, newick);
            assertEquals((double) c[6] - (double) c[5], taxa(newick, lambda, mu, psi, rho, 0, -1), 1e-10, newick);
        }
    }

    /**
     * The two together are the density of the tree and the taxa jointly, given a sample: the density with
     * conditionOnSampling. With removal too.
     */
    @Test
    public void testProductIsJointDensity() throws Exception {
        String[] trees = {"((A:1.0,B:0.4):0.5,C:1.5);", "((A:0.6,B:0.0):0.9,C:1.5);",
                "(((A:0.3,B:0.3):0.4,C:0.0):0.5,(D:0.5,E:0.0):0.2);", "(((A:0.5,B:0.3):0.4,C:0.9):0.6,D:0.7);"};
        double[][] rates = {{1.5, 0.5, 0.4, 0.7, 0}, {0.8, 1.1, 0.6, 1.0, 0}, {1.0, 0.7, 0.3, 0.5, 0.3}, {2.0, 0.1, 0.05, 1.0, 0.6}};
        for (int i = 0; i < trees.length; i++) {
            for (double[] v : rates) {
                for (double mode : new double[]{2.5, 0}) {
                    double joint = model(new SABirthDeathModel(), trees[i], v[0], v[1], v[2], v[3], v[4], mode,
                            "conditionOnSampling").calculateLogP();
                    double product = prior(trees[i], v[0], v[1], v[2], v[3], v[4], mode)
                            + taxa(trees[i], v[0], v[1], v[2], v[3], v[4], mode);
                    assertEquals(joint, product, 1e-10, trees[i] + " mode " + mode);
                }
            }
        }
    }

    /**
     * With no sampling through time the law is of the number of taxa, and the tree prior is the birth-death prior
     * given the origin, or the root age, and the number of taxa: here at the death rate equal to the birth rate.
     */
    @Test
    public void testNoSamplingThroughTime() throws Exception {
        // newick, lambda = mu, rho, origin (or 0: given the root age), log density of the tree given the taxa,
        // log probability of the number of taxa
        Object[][] cases = {
                {"((A:1.0,B:1.0):0.5,C:1.5);", 1.5, 1.0, 2.25, -3.2654039573532687, -1.9949289107797465},
                {"((A:1.0,B:1.0):0.5,C:1.5);", 1.0, 0.5, 0.0, -1.7553918250571803, -1.2733822556981034},
                {"((A:0.3,B:0.3):0.9,(C:0.7,D:0.7):0.5);", 1.0, 0.5, 0.0, -2.5015935020836513, -1.8030534758468142},
                {"(((A:0.2,B:0.2):0.3,C:0.5):0.6,(D:0.4,E:0.4):0.7);", 1.5, 1.0, 1.6500000000000001, -3.5687128994187614, -2.6030108110011625},
                {"(A:0.8,B:0.8);", 1.0, 0.5, 1.2000000000000002, -0.3852624007906449, -1.450832882257462}};
        for (Object[] c : cases) {
            String newick = (String) c[0];
            double rate = (double) c[1], rho = (double) c[2], mode = (double) c[3];
            assertEquals((double) c[4], prior(newick, rate, rate, 0, rho, 0, mode), 1e-10, newick);
            assertEquals((double) c[5], taxa(newick, rate, rate, 0, rho, 0, mode), 1e-10, newick);
            assertEquals((double) c[5], taxa(newick, rate, rate + 1e-8, 0, rho, 0, mode), 1e-6, newick);
        }
        // the origin integrated out: there is no fossil age, and the law of the ages is trivial
        assertEquals(0.0, taxa("((A:1.0,B:1.0):0.5,C:1.5);", 1.5, 0.5, 0, 0.7, 0, -1), 1e-12);
        assertEquals(0.0, taxa("((A:1.0,B:1.0):0.5,C:1.5);", 1.0, 1.0, 0, 0.5, 0, -1), 1e-12);
    }

    /** Given the root age the root is a branching: a sampled ancestor there has no density. */
    @Test
    public void testOutsideTheSupport() throws Exception {
        assertEquals(Double.NEGATIVE_INFINITY, taxa("(A:1.0,B:0.0);", 1.5, 0.5, 0.4, 0.7, 0, 0));
    }

    @Test
    public void testValidation() {
        for (String flag : new String[]{"conditionOnSampling", "conditionOnRhoSampling"}) {
            assertThrows(IllegalArgumentException.class, () -> model(new SABirthDeathTaxaModel(),
                    "((A:1.0,B:0.4):0.5,C:1.5);", 1.5, 0.5, 0.4, 0.7, 0, 2.5, flag), flag);
        }
    }

    /** The class is listed as a BEAST service, in version.xml and in module-info, so that an XML can name it. */
    @Test
    public void testIsRegisteredAsAService() throws Exception {
        String name = SABirthDeathTaxaModel.class.getName();
        // surefire runs in target/test-classes: the project root is the property the pom sets
        java.nio.file.Path basedir = java.nio.file.Path.of(System.getProperty("sa.basedir", System.getProperty("user.dir")));
        String version = java.nio.file.Files.readString(basedir.resolve("version.xml"));
        assertTrue(version.contains("<provider classname=\"" + name + "\"/>"), "version.xml lists " + name);
        String module = java.nio.file.Files.readString(basedir.resolve("src/main/java/module-info.java"));
        assertTrue(module.contains(name + ","), "module-info provides " + name);
    }
}

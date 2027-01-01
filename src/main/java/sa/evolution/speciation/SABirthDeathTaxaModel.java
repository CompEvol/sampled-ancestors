package sa.evolution.speciation;

import beast.base.core.Description;
import beast.base.evolution.tree.Tree;

/**
 * The law of the taxa under the birth-death-sampling process: the density of the taxa of the tree, their number
 * and their ages, and not of the tree. With {@link SABirthDeathModel} and conditionOnFossilAges, which is the
 * density of the tree given the taxa and their ages, the sum of the two log densities is the log density of the
 * tree and the taxa jointly.
 * <p>
 * The taxa are named uniformly at random, so the densities are of named taxa. With Z the integral of the
 * density of the process over the trees on the taxa with the given ages ({@link FossilAgesNormaliser}), n the
 * number of taxa, m of them extant and k fossils:
 * <ul>
 * <li>given the origin T and a sample: Z_T / (n! (1 - p0(T))), a density of the number of taxa and their ages;</li>
 * <li>given the root age R and a sample on each side of the root (conditionOnRoot): Z_R / (n! lambda (1 - p0(R))^2),
 * a density of the number of taxa and their ages;</li>
 * <li>with neither, the origin integrated out under the improper uniform prior: the number of taxa has no law,
 * and the density is that of the fossil ages given the extant and the fossil taxa, Z / (m! k! Z_{k,m})
 * ({@link FossilCountNormaliser}).</li>
 * </ul>
 * Each is a probability law, and the law of the process is it composed with the law of the tree given the taxa
 * and their ages (CODEPhylo/phylolean: fbdTaxaOriginLaw, fbdTaxaRootLaw, fbdTaxaAgesLaw).
 */
@Description("The law of the taxa under the birth-death-sampling process: the density of the number of taxa of " +
        "the tree and their ages, given the origin and a sample, or given the root age and a sample on each side " +
        "of the root (conditionOnRoot), or, with neither, the density of the fossil ages given the extant and the " +
        "fossil taxa, the origin integrated out. It is not a density of the tree. Added to SABirthDeathModel with " +
        "conditionOnFossilAges, the density of the tree given the taxa and their ages, it gives the density of " +
        "the tree and the taxa jointly; with fixed taxa and ages it is a likelihood of them, a function of the " +
        "rates only. Requires rho > 0 and an extant taxon. The inputs are those of SABirthDeathModel; " +
        "conditionOnSampling, conditionOnRhoSampling and conditionOnFossilAges are not used.")
public class SABirthDeathTaxaModel extends SABirthDeathModel {

    @Override
    public void initAndValidate() {
        if (conditionOnSamplingInput.get() || conditionOnRhoSamplingInput.get()) {
            throw new IllegalArgumentException("SABirthDeathTaxaModel: conditionOnSampling and conditionOnRhoSampling "
                    + "are not used. Given the origin the law is given a sample; with conditionOnRoot, a sample on "
                    + "each side of the root.");
        }
        // the modes, the normaliser and its cache are those of the density given the taxa and their ages
        conditionOnFossilAgesInput.setValue(true, this);
        super.initAndValidate();
    }

    @Override
    public double calculateLogP() {
        Tree tree = combinedTree.getTree();
        updateParameters();
        if (lambda < 0 || mu < 0 || psi < 0) {
            return logP = Double.NEGATIVE_INFINITY;
        }
        double x0 = origin;
        double x1 = combinedTree.getHeightOfNode(tree.getRoot().getNr());
        boolean root = conditionOnRootInput.get();
        if (x0 < x1 || r == 1 && tree.getDirectAncestorNodeCount() > 0 || root && tree.getRoot().isFake()) {
            return logP = Double.NEGATIVE_INFINITY;
        }
        int m = extantSampleCount(tree);
        if (m == 0) {
            return logP = Double.NEGATIVE_INFINITY;
        }
        double[] ages = fossilAgesOf(tree);
        int k = ages.length;
        double logZ = logFossilAgesNormaliser(m, ages, normaliserAge(x0, x1));
        if (!Double.isFinite(logZ)) {
            return logP = Double.NEGATIVE_INFINITY;
        }
        if (originIntegrated) {
            double logCount = logFossilCountNormaliser(k, m);
            if (!Double.isFinite(logCount)) {
                return logP = Double.NEGATIVE_INFINITY;
            }
            logP = logZ - logCount - logFactorial(m) - logFactorial(k);
        } else if (root) {
            logP = logZ - Math.log(lambda) - 2 * Math.log(oneMinusP0(x1, c1, c2)) - logFactorial(m + k);
        } else {
            logP = logZ - Math.log(oneMinusP0(x0, c1, c2)) - logFactorial(m + k);
        }
        return logP;
    }

    // cache of log Z_{k,m}: it depends on the parameters, k and m only
    private final double[] fossilCountKey = new double[7];
    private double fossilCountValue = Double.NaN;

    /** log Z_{k,m}, the integral over the origin of the probability of k fossils and m extant samples. */
    protected double logFossilCountNormaliser(int k, int m) {
        double[] key = {k, m, lambda, mu, psi, rho, r};
        if (!Double.isNaN(fossilCountValue) && java.util.Arrays.equals(key, fossilCountKey)) {
            return fossilCountValue;
        }
        fossilCountValue = FossilCountNormaliser.logZ(k, m, lambda, mu, psi, rho, r);
        System.arraycopy(key, 0, fossilCountKey, 0, key.length);
        return fossilCountValue;
    }

    private static double logFactorial(int n) {
        double s = 0;
        for (int i = 2; i <= n; i++) {
            s += Math.log(i);
        }
        return s;
    }
}

package sa.evolution.operators;

import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.inference.State;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import beast.base.util.Randomizer;
import org.junit.jupiter.api.Test;
import sa.evolution.speciation.SABirthDeathModel;
import sa.util.ZeroBranchSATreeParser;

import java.util.HashSet;
import java.util.Set;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Under the fossilized birth-death prior alone the Hastings ratio of the operator cancels the ratio of the
 * prior densities, so every proposal is accepted; the ages of the taxa do not move; and on two taxa, where the
 * law of the tree given the taxa is known in closed form, the fossil is a sampled ancestor as often as it says.
 */
public class SAHeatBathSPRTest {

    static final double LAMBDA = 1.0, MU = 0.5, PSI = 0.7, RHO = 0.6;

    // five taxa at the present and four fossils, B a sampled ancestor; the labels in the order BEAST sorts them
    static final String TREE = "((((A:0.6,(B:0.0,C:0.3):0.2):0.5,(D:0.4,E:0.4):0.7):0.4,(F:0.2,G:0.9):0.4):0.3,(H:0.5,I:1.2):0.6):0.0;";

    private static SABirthDeathModel model(Tree tree, double r, Double origin, boolean root, boolean fossilAges) {
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue("conditionOnFossilAges", fossilAges);
        m.setInputValue("conditionOnRoot", root);
        if (origin != null) m.setInputValue("origin", new RealScalarParam<>(origin, PositiveReal.INSTANCE));
        m.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
        m.initAndValidate();
        return m;
    }

    /** Runs the operator under the prior alone. Returns the share of the steps at which the tree has a sampled ancestor. */
    private static double run(Tree tree, SABirthDeathModel prior, int steps, boolean rootChanges_, boolean rootFixed) throws Exception {
        SAHeatBathSPR operator = new SAHeatBathSPR();
        operator.initByName("tree", tree, "model", prior, "weight", 1.0);
        State state = new State();
        state.initByName("stateNode", tree);
        state.initialise();
        state.setPosterior(prior);
        int n = tree.getLeafNodeCount();
        double[] ages = new double[n];
        for (int i = 0; i < n; i++) ages[i] = tree.getNode(i).getHeight();
        double rootAge = tree.getRoot().getHeight();
        Node[] nodes = tree.getNodesAsArray().clone();
        double logP = state.robustlyCalcPosterior(prior);
        assertTrue(Double.isFinite(logP), "the prior of the starting tree");
        int proposed = 0, withAncestor = 0, rootChanges = 0;
        Set<Integer> counts = new HashSet<>();
        Node oldRoot = tree.getRoot();
        for (int step = 0; step < steps; step++) {
            state.store(step);
            double logHR = operator.proposal();
            if (logHR == Double.NEGATIVE_INFINITY) {
                // the root was chosen, or a child of a root that is not moved: nothing was changed
                state.restore();
                state.setEverythingDirty(false);
            } else {
                proposed++;
                state.storeCalculationNodes();
                state.checkCalculationNodesDirtiness();
                double newLogP = prior.calculateLogP();
                assertEquals(0.0, newLogP - logP + logHR, 1e-8 * Math.max(1, Math.abs(logP)),
                        "the Hastings ratio cancels the ratio of the prior densities");
                state.acceptCalculationNodes();
                logP = newLogP;
                state.setEverythingDirty(false);
            }
            for (int i = 0; i < n; i++) assertEquals(ages[i], tree.getNode(i).getHeight(), 0.0, "the age of a taxon");
            // a node keeps its number, by which a tree likelihood keeps what it has computed for it
            for (int i = 0; i < nodes.length; i++) {
                assertTrue(tree.getNode(i) == nodes[i] && nodes[i].getNr() == i, "node " + i + " keeps its number");
            }
            if (rootFixed) assertEquals(rootAge, tree.getRoot().getHeight(), 0.0, "the root is not moved");
            if (tree.getRoot() != oldRoot) {
                rootChanges++;
                oldRoot = tree.getRoot();
            }
            int count = tree.getDirectAncestorNodeCount();
            counts.add(count);
            if (count > 0) withAncestor++;
        }
        assertTrue(proposed > steps / 2, "proposals made: " + proposed);
        if (rootChanges_) assertTrue(rootChanges > 0, "the root changes");
        if (n > 2 && prior.removalProbability.get().get() < 1) assertTrue(counts.size() > 2, "numbers of sampled ancestors visited: " + counts);
        return withAncestor / (double) steps;
    }

    @Test
    public void everyProposalIsAcceptedGivenTheOrigin() throws Exception {
        Randomizer.setSeed(127);
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        run(tree, model(tree, 0.0, 3.0, false, false), 200000, true, false);
    }

    @Test
    public void everyProposalIsAcceptedUnderTheTreePrior() throws Exception {
        Randomizer.setSeed(128);
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        run(tree, model(tree, 0.0, 3.0, false, true), 20000, true, false);
    }

    @Test
    public void everyProposalIsAcceptedWithRemoval() throws Exception {
        Randomizer.setSeed(129);
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        run(tree, model(tree, 0.4, 3.0, false, false), 100000, true, false);
    }

    @Test
    public void theRootIsNotMovedGivenTheRootAge() throws Exception {
        Randomizer.setSeed(130);
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        run(tree, model(tree, 0.0, null, true, true), 20000, false, true);
    }

    @Test
    public void theRootIsNotMovedWithTheOriginIntegratedOut() throws Exception {
        Randomizer.setSeed(131);
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        run(tree, model(tree, 0.0, null, false, true), 20000, false, true);
    }

    /**
     * One taxon at the present and one fossil at the age s, below an origin at T. The fossil is a tip, with a
     * branching at an age between s and T, of mass 2 psi q(s) p0(s) (u(T) - u(s)), or a sampled ancestor, of
     * mass psi.
     */
    @Test
    public void twoTaxa() throws Exception {
        Randomizer.setSeed(132);
        double s = 0.8, origin = 2.0;
        Tree tree = new ZeroBranchSATreeParser("(A:1.5,B:0.7):0.0;", false, true, 0);
        SABirthDeathModel prior = model(tree, 0.0, origin, false, false);
        int steps = 400000;
        double share = run(tree, prior, steps, false, false);

        SAHeatBathSPR f = new SAHeatBathSPR();
        f.initByName("tree", tree, "model", prior, "weight", 1.0);
        f.proposal(); // reads the rates
        double c1 = Math.sqrt((LAMBDA - MU - PSI) * (LAMBDA - MU - PSI) + 4 * LAMBDA * PSI);
        double tip = 2 * PSI * SABirthDeathModel.q(s, LAMBDA, MU, PSI, RHO, c1)
                * SABirthDeathModel.p0(s, LAMBDA, MU, PSI, RHO, c1) * (f.u(origin) - f.u(s));
        double expected = PSI / (PSI + tip);
        // the steps at which the root is chosen leave the tree as it is, so the draws are not independent
        double sd = Math.sqrt(expected * (1 - expected) / (steps / 6.0));
        assertEquals(expected, share, 5 * sd, "the share of trees in which the fossil is a sampled ancestor");

        // u and its inverse
        for (double t : new double[]{1e-6, 0.3, 1.0, 2.5, 10}) assertEquals(t, f.age(f.u(t)), 1e-9 * Math.max(1, t));
        // du/dt = lambda / q
        double t = 0.9, e = 1e-5;
        assertEquals(LAMBDA / SABirthDeathModel.q(t, LAMBDA, MU, PSI, RHO, c1), (f.u(t + e) - f.u(t - e)) / (2 * e), 1e-8);
    }
}

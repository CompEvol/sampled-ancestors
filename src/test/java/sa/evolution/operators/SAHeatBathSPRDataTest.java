package sa.evolution.operators;

import beast.base.evolution.alignment.Alignment;
import beast.base.evolution.alignment.Sequence;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.inference.State;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import beast.base.util.Randomizer;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Test;
import sa.evolution.speciation.SABirthDeathModel;
import sa.util.ZeroBranchSATreeParser;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * The operator with places weighted by parsimony. The costs are those of a parsimony length computed site by
 * site with no packing and no cache; the Hastings ratio is the ratio of the prior densities, inverted, times
 * exp(power * the change of the parsimony length of the tree), so that the move is a draw from the prior times
 * exp(-power * length) given the rest of the tree; and with that ratio a chain under the prior alone gives the
 * trees of the chain without data.
 */
public class SAHeatBathSPRDataTest {

    static final double LAMBDA = 1.0, MU = 0.5, PSI = 0.7, RHO = 0.6;
    static final String TREE = SAHeatBathSPRTest.TREE;
    static final String TAXA = "ABCDEFGHI";
    static final String CODES = "ACGTRYN-";
    static final int[] SETS = {1, 2, 4, 8, 1 | 4, 2 | 8, 15, 15};

    @AfterEach
    public void reset() {
        FitchCosts.check = false;
    }

    /** Random sequences, with ambiguity codes and gaps; the taxon `absent` (or none, -1) is left out of the alignment. */
    private static Map<String, String> sequences(long seed, int length) {
        Random random = new Random(seed);
        Map<String, String> sequences = new HashMap<>();
        char[] base = new char[length];
        for (int site = 0; site < length; site++) base[site] = CODES.charAt(random.nextInt(4));
        for (char taxon : TAXA.toCharArray()) {
            StringBuilder b = new StringBuilder();
            for (int site = 0; site < length; site++) {
                double x = random.nextDouble();
                // most sites as the base, so that some are constant and some patterns repeat
                b.append(x < 0.55 ? base[site] : x < 0.9 ? CODES.charAt(random.nextInt(4)) : CODES.charAt(4 + random.nextInt(4)));
            }
            sequences.put(String.valueOf(taxon), b.toString());
        }
        return sequences;
    }

    private static Alignment alignment(Map<String, String> sequences, String absent) {
        List<Sequence> list = new ArrayList<>();
        for (char taxon : TAXA.toCharArray()) {
            String name = String.valueOf(taxon);
            if (!name.equals(absent)) list.add(new Sequence(name, sequences.get(name)));
        }
        Alignment alignment = new Alignment();
        alignment.initByName("sequence", list, "dataType", "nucleotide");
        return alignment;
    }

    /** The set of states of a taxon at a site: every state for a taxon that is not in the alignment. */
    private static int tipSet(Map<String, String> sequences, String absent, String taxon, int site) {
        if (taxon.equals(absent)) return 15;
        return SETS[CODES.indexOf(sequences.get(taxon).charAt(site))];
    }

    /** Fitch at one site: the set at x, adding the changes below it to count[0]. */
    private static int plain(Node x, Map<String, String> sequences, String absent, int site, int[] count) {
        if (x.isLeaf()) return tipSet(sequences, absent, x.getID(), site);
        int a = plain(x.getLeft(), sequences, absent, site, count), b = plain(x.getRight(), sequences, absent, site, count);
        if ((a & b) != 0) return a & b;
        count[0]++;
        return a | b;
    }

    /** The parsimony length of the tree below x, site by site. */
    private static int length(Node x, Map<String, String>[] sequences, String[] absent) {
        int[] count = new int[1];
        for (int d = 0; d < sequences.length; d++) {
            int sites = sequences[d].get("A").length();
            for (int site = 0; site < sites; site++) plain(x, sequences[d], absent[d], site, count);
        }
        return count[0];
    }

    /** The same for the tree in which the subtree v is taken out and put on the branch above x. */
    private static int plainMoved(Node y, Node v, Node p, Node x, Map<String, String> sequences, String absent, int site, int[] count) {
        int set;
        if (y.isLeaf()) {
            set = tipSet(sequences, absent, y.getID(), site);
        } else {
            Node left = y.getLeft(), right = y.getRight();
            Node s = p.getLeft() == v ? p.getRight() : p.getLeft();
            if (left == p) left = s;
            if (right == p) right = s;
            int a = plainMoved(left, v, p, x, sequences, absent, site, count);
            int b = plainMoved(right, v, p, x, sequences, absent, site, count);
            if ((a & b) != 0) set = a & b;
            else { count[0]++; set = a | b; }
        }
        if (y != x) return set;
        int sub = plain(v, sequences, absent, site, new int[1]);
        if ((set & sub) != 0) return set & sub;
        count[0]++;
        return set | sub;
    }

    private static SABirthDeathModel model(Tree tree, Double origin, boolean root) {
        SABirthDeathModel m = new SABirthDeathModel();
        m.setInputValue("tree", tree);
        m.setInputValue("conditionOnFossilAges", root);
        m.setInputValue("conditionOnRoot", root);
        if (origin != null) m.setInputValue("origin", new RealScalarParam<>(origin, PositiveReal.INSTANCE));
        m.setInputValue("removalProbability", new RealScalarParam<>(0.0, UnitInterval.INSTANCE));
        m.setInputValue("rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
        m.setInputValue("birthRate", new RealScalarParam<>(LAMBDA, PositiveReal.INSTANCE));
        m.setInputValue("deathRate", new RealScalarParam<>(MU, NonNegativeReal.INSTANCE));
        m.setInputValue("samplingRate", new RealScalarParam<>(PSI, NonNegativeReal.INSTANCE));
        m.initAndValidate();
        return m;
    }

    @SuppressWarnings("unchecked")
    private static Map<String, String>[] two(Map<String, String> a, Map<String, String> b) {
        return new Map[]{a, b};
    }

    /**
     * The cost of every branch of the rest of the tree, for every subtree, is the parsimony length of the tree with
     * the subtree on that branch less the lengths of the rest and of the subtree; over trees changed by the operator,
     * so that the sets kept between calls are brought up to date.
     */
    @Test
    public void theCostsAreTheChangesOfTheParsimonyLength() throws Exception {
        Randomizer.setSeed(140);
        FitchCosts.check = true;
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        SABirthDeathModel prior = model(tree, 3.0, false);
        Map<String, String>[] sequences = two(sequences(1, 90), sequences(2, 35));
        String[] absent = {"", "G"};
        List<Alignment> data = List.of(alignment(sequences[0], absent[0]), alignment(sequences[1], absent[1]));
        FitchCosts fitch = new FitchCosts(tree, data);
        assertEquals(125.0, fitch.siteCount(), 0.0);
        SAHeatBathSPR mover = new SAHeatBathSPR();
        mover.initByName("tree", tree, "model", prior, "weight", 1.0);
        int nodeCount = tree.getNodeCount(), compared = 0, positive = 0;
        for (int round = 0; round < 300; round++) {
            for (int nr = 0; nr < nodeCount; nr++) {
                Node v = tree.getNode(nr);
                if (v.isRoot()) continue;
                Node p = v.getParent(), s = p.getLeft() == v ? p.getRight() : p.getLeft();
                Node restRoot = p.isRoot() ? s : tree.getRoot();
                fitch.compute(tree, v);
                int subLength = length(v, sequences, absent);
                List<Node> rest = new ArrayList<>();
                collect(restRoot, v, p, rest);
                int restLength = -1;
                for (Node x : rest) {
                    int[] count = new int[1];
                    for (int d = 0; d < 2; d++) {
                        for (int site = 0; site < sequences[d].get("A").length(); site++) {
                            plainMoved(restRoot, v, p, x, sequences[d], absent[d], site, count);
                        }
                    }
                    int moved = count[0] - fitch.cost(x.getNr());
                    // what is left is the length of the rest of the tree, the same whichever the branch
                    if (restLength < 0) restLength = moved;
                    assertEquals(restLength, moved, "subtree " + nr + " on the branch above " + x.getNr());
                    if (fitch.cost(x.getNr()) > 0) positive++;
                    compared++;
                }
                // where it is now
                assertEquals(length(tree.getRoot(), sequences, absent), restLength + subLength + fitch.cost(s.getNr()));
            }
            for (int k = 0; k < 5; k++) mover.proposal();
        }
        assertTrue(compared > 50000 && positive > compared / 4, compared + " costs compared, " + positive + " positive");
    }

    private static void collect(Node y, Node v, Node p, List<Node> out) {
        out.add(y);
        if (y.isLeaf()) return;
        Node s = p.getLeft() == v ? p.getRight() : p.getLeft();
        for (Node child : y.getChildren()) collect(child == p ? s : child, v, p, out);
    }

    private static double ancestors(Tree tree) {
        return tree.getDirectAncestorNodeCount();
    }

    private static boolean together(Tree tree, int a, int b) {
        return tree.getNode(a).getParent() == tree.getNode(b).getParent();
    }

    /**
     * Runs the operator with or without data under the prior alone, a proposal accepted with the probability of
     * Metropolis and Hastings. Returns the mean number of sampled ancestors, the shares of trees in which A and C,
     * D and E, and H and I are the two children of a node, and the share of proposals accepted.
     */
    private static double[] run(List<Alignment> data, double power, double same, Double origin, boolean root, int steps,
                                Map<String, String>[] sequences, String[] absent) throws Exception {
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        SABirthDeathModel prior = model(tree, origin, root);
        SAHeatBathSPR operator = new SAHeatBathSPR();
        // same: the greatest share of the proposals to the branch the subtree is on, 1 for the input not given
        List<Object> inputs = new ArrayList<>(List.of("tree", tree, "model", prior, "weight", 1.0));
        if (data != null) inputs.addAll(List.of("data", data, "power", power));
        // with data the share is a quarter when it is not given
        if (same < 1 || data != null) inputs.addAll(List.of("sameBranchShare", same));
        operator.initByName(inputs.toArray());
        State state = new State();
        state.initByName("stateNode", tree);
        state.initialise();
        state.setPosterior(prior);
        double logP = state.robustlyCalcPosterior(prior);
        int length = data == null ? 0 : length(tree.getRoot(), sequences, absent);
        double[] sum = new double[5];
        int proposed = 0;
        for (int step = 0; step < steps; step++) {
            state.store(step);
            double logHR = operator.proposal();
            boolean accept = false;
            if (logHR != Double.NEGATIVE_INFINITY) {
                proposed++;
                state.storeCalculationNodes();
                state.checkCalculationNodesDirtiness();
                double newLogP = prior.calculateLogP();
                if (data != null) {
                    int newLength = length(tree.getRoot(), sequences, absent);
                    if (same == 1) assertEquals(power * (newLength - length), newLogP - logP + logHR, 1e-8 * Math.max(1, Math.abs(logP)),
                            "the Hastings ratio is that of the prior, inverted, times exp(power * the change of the length)");
                    accept = Math.log(Randomizer.nextDouble()) < newLogP - logP + logHR;
                    if (accept) length = newLength;
                } else if (same == 1) {
                    assertEquals(0.0, newLogP - logP + logHR, 1e-8 * Math.max(1, Math.abs(logP)));
                    accept = true;
                } else {
                    accept = Math.log(Randomizer.nextDouble()) < newLogP - logP + logHR;
                }
                if (accept) {
                    state.acceptCalculationNodes();
                    logP = newLogP;
                    sum[4]++;
                }
            }
            if (!accept) {
                state.restore();
                state.restoreCalculationNodes();
            }
            state.setEverythingDirty(false);
            sum[0] += ancestors(tree);
            if (together(tree, 0, 2)) sum[1]++;
            if (together(tree, 3, 4)) sum[2]++;
            if (together(tree, 7, 8)) sum[3]++;
        }
        for (int k = 0; k < 4; k++) sum[k] /= steps;
        sum[4] /= proposed;
        return sum;
    }

    private void sameTrees(Double origin, boolean root, long seed) throws Exception {
        Map<String, String>[] sequences = two(sequences(3, 60), sequences(4, 20));
        String[] absent = {"", "B"};
        List<Alignment> data = List.of(alignment(sequences[0], absent[0]), alignment(sequences[1], absent[1]));
        int steps = 600000;
        Randomizer.setSeed(seed);
        double[] plain = run(null, 0, 1, origin, root, steps, sequences, absent);
        System.out.println("SAHeatBathSPR without data:            " + java.util.Arrays.toString(plain));
        // with data; with fewer proposals to the same branch, without data and with
        double[][] variant = {{0.3, 1}, {0, 0.1}, {0.3, 0.25}, {0.3, 0}, {0, 0.6}};
        for (int v = 0; v < variant.length; v++) {
            Randomizer.setSeed(seed + 1 + v);
            double[] guided = run(variant[v][0] > 0 ? data : null, variant[v][0], variant[v][1], origin, root, steps, sequences, absent);
            String name = "power " + variant[v][0] + ", sameBranchShare " + variant[v][1];
            System.out.println("SAHeatBathSPR " + name + ": " + java.util.Arrays.toString(guided));
            assertTrue(guided[4] > 0.05 && guided[4] < 0.999, name + ", share accepted: " + guided[4]);
            assertEquals(plain[0], guided[0], 0.03, name + ", the mean number of sampled ancestors");
            for (int k = 1; k < 4; k++) assertEquals(plain[k], guided[k], 0.01, name + ", the share of trees with a pair, " + k);
        }
    }

    @Test
    public void underThePriorTheTreesAreThoseWithoutDataGivenTheOrigin() throws Exception {
        FitchCosts.check = true;
        sameTrees(3.0, false, 141);
    }

    @Test
    public void underThePriorTheTreesAreThoseWithoutDataGivenTheRootAge() throws Exception {
        sameTrees(null, true, 143);
    }

    /** Without data, or at power 0, the operator is as it was. */
    /** An alignment of characters drawn from the codes, the same at a site for taxa that are neighbours in TAXA. */
    private static Alignment drawn(String codes, int length, long seed, Object... type) {
        java.util.Random random = new java.util.Random(seed);
        List<Sequence> list = new ArrayList<>();
        char[] last = new char[length];
        for (char taxon : TAXA.toCharArray()) {
            for (int k = 0; k < length; k++) {
                if (last[k] == 0 || random.nextDouble() < 0.4) last[k] = codes.charAt(random.nextInt(codes.length()));
            }
            list.add(new Sequence(String.valueOf(taxon), new String(last)));
        }
        List<Object> inputs = new ArrayList<>(List.of("sequence", list));
        inputs.addAll(List.of(type));
        Alignment alignment = new Alignment();
        alignment.initByName(inputs.toArray());
        return alignment;
    }

    @Test
    public void withMorphologicalAndAminoAcidDataTheTreesUnderThePriorAreThoseWithoutData() throws Exception {
        FitchCosts.check = true;
        beast.base.evolution.datatype.StandardData standard = new beast.base.evolution.datatype.StandardData();
        standard.initByName("nrOfStates", 4);
        // characters of four states with missing values and gaps, and amino acids with their ambiguity codes
        List<Alignment> data = List.of(drawn("0123?-", 40, 11, "userDataType", standard),
                drawn("ARNDCQEGHILKMFPSTWYVX-?", 40, 12, "dataType", "aminoacid"));
        assertEquals(4, data.get(0).getDataType().getStateCount());
        assertEquals(20, data.get(1).getDataType().getStateCount());
        Map<String, String>[] unused = two(sequences(3, 2), sequences(4, 2));
        String[] absent = {"", ""};
        int steps = 600000;
        Randomizer.setSeed(171);
        double[] plain = run(null, 0, 1, 3.0, false, steps, unused, absent);
        Randomizer.setSeed(172);
        double[] guided = run(data, 2.0, 0.25, 3.0, false, steps, unused, absent);
        System.out.println("SAHeatBathSPR, morphological and amino acid data: " + java.util.Arrays.toString(guided));
        assertTrue(guided[4] > 0.05 && guided[4] < 0.999, "share accepted: " + guided[4]);
        assertEquals(plain[0], guided[0], 0.03, "the mean number of sampled ancestors");
        for (int k = 1; k < 4; k++) assertEquals(plain[k], guided[k], 0.01, "the share of trees with a pair, " + k);
    }

    @Test
    public void powerZeroIsThePriorAlone() throws Exception {
        Map<String, String> sequences = sequences(5, 40);
        // an alignment of integers has no bound on its states: it is left out, and the prior is alone
        List<Sequence> integers = new ArrayList<>();
        for (char taxon : TAXA.toCharArray()) integers.add(new Sequence(String.valueOf(taxon), "0,1," + (taxon % 3) + ",40"));
        Alignment unbounded = new Alignment();
        unbounded.initByName("sequence", integers, "dataType", "integer");
        int count = unbounded.getDataType().getStateCount();
        assertTrue(count < 2 || count > 32, "states " + count);
        for (int variant = 0; variant < 3; variant++) {
            Randomizer.setSeed(150);
            Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
            SABirthDeathModel prior = model(tree, 3.0, false);
            SAHeatBathSPR operator = new SAHeatBathSPR();
            if (variant == 0) operator.initByName("tree", tree, "model", prior, "weight", 1.0);
            else if (variant == 1) operator.initByName("tree", tree, "model", prior, "data", List.of(alignment(sequences, "")), "power", 0.0, "weight", 1.0);
            else operator.initByName("tree", tree, "model", prior, "data", List.of(unbounded), "weight", 1.0);
            State state = new State();
            state.initByName("stateNode", tree);
            state.initialise();
            state.setPosterior(prior);
            double logP = state.robustlyCalcPosterior(prior);
            for (int step = 0; step < 2000; step++) {
                state.store(step);
                double logHR = operator.proposal();
                if (logHR == Double.NEGATIVE_INFINITY) {
                    state.restore();
                } else {
                    state.storeCalculationNodes();
                    state.checkCalculationNodesDirtiness();
                    double newLogP = prior.calculateLogP();
                    assertEquals(0.0, newLogP - logP + logHR, 1e-8 * Math.max(1, Math.abs(logP)));
                    state.acceptCalculationNodes();
                    logP = newLogP;
                }
                state.setEverythingDirty(false);
            }
        }
    }
}

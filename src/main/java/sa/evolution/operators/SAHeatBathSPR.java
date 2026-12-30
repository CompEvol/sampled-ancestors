package sa.evolution.operators;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.operator.TreeOperator;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.util.Randomizer;
import sa.evolution.speciation.SABirthDeathModel;

/**
 * Heat-bath subtree prune and regraft for a sampled-ancestor tree under the fossilized birth-death prior.
 * <p>
 * A node other than the root is chosen uniformly, the subtree below it is detached, and it is attached again
 * at a place drawn from the law of the prior given the rest of the tree. In the time u(t) = lambda
 * &#8747;_0^t 1/q the density of the prior is constant in the ages of the branchings: a branching has the
 * weight 2 du and nothing else, a fossil that is a tip the weight psi q(s) p0(s), and a fossil that is a
 * sampled ancestor the weight psi (1 - r). So, with h the age of the root of the subtree, the subtree is
 * attached
 * <ul>
 * <li>by a branching on a lineage of the rest of the tree at an age above h, uniform in u over the lineages,
 * up to the origin, with the weight 2 du;</li>
 * <li>directly below a fossil of the rest of the tree that is a tip and is older than h, which becomes a
 * sampled ancestor, with the weight (1 - r) / (q(s) p0(s)), s the age of that fossil;</li>
 * <li>if the subtree is one fossil, as a sampled ancestor on a lineage of the rest of the tree that is there
 * at its age, with the weight (1 - r) / (q(h) p0(h)).</li>
 * </ul>
 * A fossil whose only descendants are detached is a tip of the rest of the tree, so the move changes which
 * fossils are sampled ancestors in both directions. The weights need neither the normaliser of the prior
 * given the taxa nor a table over the fossils: one move costs the number of nodes.
 * <p>
 * The Hastings ratio is the ratio of the prior densities, inverted, so under the prior alone every proposal
 * is accepted, and with data the acceptance probability is the ratio of the likelihoods. Without an origin,
 * or given the root age, the root is left where it is: a child of the root is not detached and nothing is
 * attached above the root.
 */
@Description("Heat-bath subtree prune and regraft for sampled-ancestor trees under the fossilized birth-death " +
        "prior: detaches the subtree below a node chosen uniformly and attaches it again at a place drawn from " +
        "the prior given the rest of the tree, by a branching on a lineage, below a fossil that becomes a " +
        "sampled ancestor, or, for one fossil, as a sampled ancestor on a lineage. Under the prior alone every " +
        "proposal is accepted. Without an origin, or given the root age, the root is not moved.")
public class SAHeatBathSPR extends TreeOperator {

    public final Input<SABirthDeathModel> modelInput = new Input<>("model",
            "the fossilized birth-death prior of the tree, whose rates and origin the move draws from.",
            Input.Validate.REQUIRED);

    private double lambda, mu, psi, rho, r, c1, a, origin;
    private boolean fixedRoot;

    // the places of the rest of the tree, by the number of the node below: the mass of a branching on its
    // branch, of making it a sampled ancestor, and of the detached fossil as a sampled ancestor on its branch
    private double[] branching, below, on, from, to;
    private boolean[] detached;

    @Override
    public void initAndValidate() {
        SABirthDeathModel model = modelInput.get();
        if (model.treeWOffsetInput.get() != null) {
            throw new IllegalArgumentException("SAHeatBathSPR: a tree with an offset is not supported.");
        }
        if (model.taxonInput.get() != null) {
            throw new IllegalArgumentException("SAHeatBathSPR: the model is the prior of one taxon, not of the tree.");
        }
    }

    /** u(t) = lambda &#8747;_0^t 1/q = lambda t tanhc(c1 t/2) / (4 + 2 a t tanhc(c1 t/2)), a = c1 c2. */
    double u(double t) {
        double y = c1 * t / 2;
        double tanhc = Math.abs(y) < 1e-4 ? 1 - y * y / 3 : Math.tanh(y) / y;
        return lambda * t * tanhc / (4 + 2 * a * t * tanhc);
    }

    /** The age at which u has the given value. */
    double age(double u) {
        double z = 2 * u / (lambda - 2 * a * u);
        double w = c1 * z;
        // atanh(w) / w, which is 1 at w = 0
        double atanhc = Math.abs(w) < 1e-4 ? 1 + w * w / 3 : 0.5 * Math.log1p(2 * w / (1 - w)) / w;
        return 2 * z * atanhc;
    }

    private double logQ(double t) {
        return Math.log(SABirthDeathModel.q(t, lambda, mu, psi, rho, c1));
    }

    /** log of q(s) p0(s) with removal, the weight of a fossil that is a tip over psi. */
    private double logTip(double s) {
        return logQ(s) + Math.log(r + (1 - r) * SABirthDeathModel.p0(s, lambda, mu, psi, rho, c1));
    }

    /** A sample at an age above the present: the same test as in the density of the model. */
    private boolean isFossil(double height) {
        return height > 0.000000000005 || rho == 0.;
    }

    private void markDetached(Node node) {
        detached[node.getNr()] = true;
        for (Node child : node.getChildren()) markDetached(child);
    }

    @Override
    public double proposal() {
        final Tree tree = treeInput.get();
        final int nodeCount = tree.getNodeCount();
        if (nodeCount < 3) return Double.NEGATIVE_INFINITY;

        final SABirthDeathModel model = modelInput.get();
        final double[] rates = model.currentRates();
        lambda = rates[0];
        mu = rates[1];
        psi = rates[2];
        rho = rates[3];
        r = rates[4];
        origin = rates[5];
        if (!(lambda > 0) || !(mu >= 0) || !(psi >= 0)) return Double.NEGATIVE_INFINITY;
        c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
        a = SABirthDeathModel.c1c2(lambda, mu, psi, rho);
        fixedRoot = model.conditionOnRootInput.get() || Double.isInfinite(origin);

        // every node is as likely as any other, before the move and after it; the root has no subtree to detach
        final Node v = tree.getNode(Randomizer.nextInt(nodeCount));
        if (v.isRoot()) return Double.NEGATIVE_INFINITY;
        final Node p = v.getParent();
        final Node s = p.getLeft() == v ? p.getRight() : p.getLeft();
        final Node gp = p.getParent();
        if (fixedRoot && gp == null) return Double.NEGATIVE_INFINITY;

        final double h = v.getHeight();
        final boolean oneFossil = v.isLeaf() && isFossil(h);
        final boolean ancestors = r < 1 && psi > 0;
        final double logOne = oneFossil ? Math.log(psi) + logTip(h) : 0;

        // the place it is at now
        final double logOld;
        if (v.isLeaf() && p.getHeight() == h) {
            logOld = Math.log(psi) + Math.log(1 - r);
        } else if (s.isLeaf() && s.getHeight() == p.getHeight()) {
            logOld = logOne + Math.log(1 - r) - logTip(s.getHeight());
        } else {
            logOld = logOne + Math.log(2) + Math.log(lambda) - logQ(p.getHeight());
        }

        // the places of the rest of the tree, their masses over that of the detached fossil as a tip
        if (branching == null || branching.length != nodeCount) {
            branching = new double[nodeCount];
            below = new double[nodeCount];
            on = new double[nodeCount];
            from = new double[nodeCount];
            to = new double[nodeCount];
            detached = new boolean[nodeCount];
        }
        java.util.Arrays.fill(detached, false);
        markDetached(v);
        final double uh = u(h);
        final double onMass = oneFossil && ancestors ? Math.exp(Math.log(1 - r) - logTip(h)) : 0;
        double total = 0;
        for (int i = 0; i < nodeCount; i++) {
            branching[i] = 0;
            below[i] = 0;
            on[i] = 0;
            if (detached[i] || i == p.getNr()) continue;
            final Node w = tree.getNode(i);
            Node parent = w.getParent();
            if (parent == p) parent = gp;
            final double lo = w.getHeight();
            final double hi;
            if (parent != null) hi = parent.getHeight();
            else if (fixedRoot) continue;
            else hi = origin;
            // a sampled ancestor of the rest of the tree is on the branch of its sibling, and has none of its own
            if (!(hi > lo)) continue;
            final double start = Math.max(lo, h);
            if (hi > start) {
                from[i] = start;
                to[i] = hi;
                branching[i] = 2 * (u(hi) - (start == h ? uh : u(start)));
                if (!(branching[i] > 0)) branching[i] = 0;
            }
            if (ancestors && w.isLeaf() && isFossil(lo) && lo > h) {
                below[i] = Math.exp(Math.log(1 - r) - logTip(lo));
            }
            if (lo < h && h < hi) on[i] = onMass;
            total += branching[i] + below[i] + on[i];
        }
        if (!(total > 0) || Double.isInfinite(total)) return Double.NEGATIVE_INFINITY;

        // a place in proportion to its mass
        double pick = Randomizer.nextDouble() * total;
        Node j = null;
        int kind = -1;
        for (int i = 0; i < nodeCount && j == null; i++) {
            if (branching[i] > 0) {
                if (pick < branching[i]) {
                    j = tree.getNode(i);
                    kind = 0;
                    break;
                }
                pick -= branching[i];
            }
            if (below[i] > 0) {
                if (pick < below[i]) {
                    j = tree.getNode(i);
                    kind = 1;
                    break;
                }
                pick -= below[i];
            }
            if (on[i] > 0) {
                if (pick < on[i]) {
                    j = tree.getNode(i);
                    kind = 2;
                    break;
                }
                pick -= on[i];
            }
        }
        if (j == null) return Double.NEGATIVE_INFINITY; // rounding at the end of the sum

        final double newHeight;
        final double logNew;
        if (kind == 0) {
            final int i = j.getNr();
            final double ulo = u(from[i]);
            newHeight = age(ulo + Randomizer.nextDouble() * (u(to[i]) - ulo));
            if (!(newHeight > from[i]) || !(newHeight < to[i])) return Double.NEGATIVE_INFINITY; // a tie in rounding
            logNew = logOne + Math.log(2) + Math.log(lambda) - logQ(newHeight);
        } else if (kind == 1) {
            newHeight = j.getHeight();
            logNew = logOne + Math.log(1 - r) - logTip(newHeight);
        } else {
            newHeight = h;
            logNew = Math.log(psi) + Math.log(1 - r);
        }

        tree.startEditing(this);
        if (j != s) {
            final Node jP = j.getParent();
            if (gp != null) replace(gp, p, s);
            else s.setParent(null);
            replace(p, s, j);
            // the root is set without renumbering the nodes: what is kept for each node by its number,
            // as a tree likelihood keeps its partial likelihoods, stays with the node
            if (jP != null) {
                replace(jP, j, p);
                if (gp == null) {
                    s.makeDirty(Tree.IS_FILTHY);
                    tree.setRootOnly(s);
                }
            } else {
                p.setParent(null);
                p.makeDirty(Tree.IS_FILTHY);
                tree.setRootOnly(p);
            }
        }
        p.setHeight(newHeight);
        return logOld - logNew;
    }
}

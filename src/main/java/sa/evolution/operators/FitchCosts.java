package sa.evolution.operators;

import beast.base.evolution.alignment.Alignment;
import beast.base.evolution.datatype.DataType;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;

import java.util.Arrays;
import java.util.List;

/**
 * Fitch parsimony costs of the places of a pruned subtree.
 * <p>
 * For a subtree of the tree, detached with its parent, and every node x of the rest of the tree,
 * {@link #cost(int)} is the number of changes that attaching the subtree to the branch above x adds to the
 * parsimony length of the rest and of the subtree: the number of sites at which the set of states of the
 * subtree and the set of states on that branch do not meet. Parsimony does not see the lengths of branches, so
 * the cost is the same for a branching at any age on the branch, for the subtree directly below a fossil x that
 * becomes a sampled ancestor, and for a fossil that is put on the branch as a sampled ancestor.
 * <p>
 * The sets of states are packed, one field of as many bits as there are states to a site, in 64-bit words. The
 * sets from below and from above of the whole tree are kept between calls and brought up to date by content, so
 * nothing has to be told of the moves that changed the tree; taking a subtree out changes sets only on the path
 * from it to the root and where a changed set is passed down.
 * <p>
 * A taxon that is not in an alignment, as a fossil without characters, has every state at every site of that
 * alignment, which never costs a change. Alignments of different data types are packed together, each site in a
 * field as wide as the largest number of states.
 * <p>
 * This is the parsimony code of the operator HeatBathSPR of the package of that name, without its site classes
 * and with every cost computed.
 */
final class FitchCosts {

    /** If true, every cost is compared with one computed from the tips with no cache (for tests). */
    static boolean check = false;

    private final int tips, states, words;
    private final long highBits, lowBits, fieldMask;
    private final long[][] dSet, uSet, bSet, d2, u2;
    private final long[] tmp;
    private final int[] dKeyL, dKeyR, dKeyVL, dKeyVR, verD, uKeyP, uKeyS, uKeyVP, uKeyVS, verU, bKeyD, bKeyU, dStamp;
    private final int[] cost;
    private int stamp;
    private final double sites;

    /**
     * @param tree the tree, whose tips are its nodes 0 to n - 1
     * @param data the alignments; a tip that is not a taxon of one has every state at its sites
     */
    FitchCosts(final Tree tree, final List<Alignment> data) {
        final int n = tree.getLeafNodeCount();
        tips = n;
        int most = 0;
        for (final Alignment alignment : data) most = Math.max(most, alignment.getDataType().getStateCount());
        if (most < 2 || most > 32) throw new IllegalArgumentException("parsimony weights need between 2 and 32 states");
        states = most;
        final int perWord = 64 / states;
        fieldMask = states == 64 ? -1L : (1L << states) - 1;
        long high = 0, low = 0;
        for (int f = 0; f < perWord; f++) {
            high |= 1L << (states * f + states - 1);
            low |= (fieldMask >>> 1) << (states * f);
        }
        highBits = high;
        lowBits = low;

        // the sites at which the tips do not all share a state; the others can never cost a change
        int kept = 0;
        double all = 0;
        final long[][][] sets = new long[data.size()][][];
        final boolean[][] keep = new boolean[data.size()][];
        for (int d = 0; d < data.size(); d++) {
            final Alignment alignment = data.get(d);
            final DataType type = alignment.getDataType();
            final int count = type.getStateCount();
            final long every = count == 64 ? -1L : (1L << count) - 1;
            final int patterns = alignment.getPatternCount();
            final int[] taxon = new int[n];
            for (int k = 0; k < n; k++) taxon[k] = alignment.getTaxonIndex(tree.getNode(k).getID());
            sets[d] = new long[n][patterns];
            keep[d] = new boolean[patterns];
            for (int site = 0; site < patterns; site++) {
                long common = every;
                for (int k = 0; k < n; k++) {
                    long set = 0;
                    if (taxon[k] >= 0) {
                        final int[] codes = type.getStatesForCode(alignment.getPattern(taxon[k], site));
                        if (codes != null) for (final int state : codes) if (state >= 0 && state < count) set |= 1L << state;
                    }
                    // a taxon with no character here, and a code that names no state, is any state
                    sets[d][k][site] = set == 0 ? fieldMask : set;
                    common &= sets[d][k][site];
                }
                keep[d][site] = common == 0;
                if (keep[d][site]) kept += alignment.getPatternWeight(site);
                all += alignment.getPatternWeight(site);
            }
        }
        sites = all;
        words = Math.max(1, (kept + perWord - 1) / perWord);

        dSet = new long[2 * n][words];
        uSet = new long[2 * n][words];
        bSet = new long[2 * n][words];
        d2 = new long[2 * n][words];
        u2 = new long[2 * n][words];
        tmp = new long[words];
        for (int k = 0; k < n; k++) {
            // every field starts as "any state"; the sites then overwrite their fields
            Arrays.fill(dSet[k], -1L);
            int field = 0;
            for (int d = 0; d < data.size(); d++) {
                final Alignment alignment = data.get(d);
                for (int site = 0; site < alignment.getPatternCount(); site++) {
                    if (!keep[d][site]) continue;
                    for (int w = 0; w < alignment.getPatternWeight(site); w++, field++) {
                        final int word = field / perWord, shift = states * (field % perWord);
                        dSet[k][word] = (dSet[k][word] & ~(fieldMask << shift)) | (sets[d][k][site] << shift);
                    }
                }
            }
        }
        dKeyL = new int[2 * n]; dKeyR = new int[2 * n]; dKeyVL = new int[2 * n]; dKeyVR = new int[2 * n]; verD = new int[2 * n];
        uKeyP = new int[2 * n]; uKeyS = new int[2 * n]; uKeyVP = new int[2 * n]; uKeyVS = new int[2 * n]; verU = new int[2 * n];
        bKeyD = new int[2 * n]; bKeyU = new int[2 * n]; dStamp = new int[2 * n];
        cost = new int[2 * n];
        Arrays.fill(dKeyL, -1); Arrays.fill(uKeyP, -1); Arrays.fill(bKeyD, -1);
        for (int k = 0; k < n; k++) verD[k] = 1;
    }

    /** The number of sites of the alignments, with their weights. */
    double siteCount() {
        return sites;
    }

    /** The cost of the branch above the node of this number, for the subtree of the last call of {@link #compute}. */
    int cost(final int nr) {
        return cost[nr];
    }

    /** Flags (at the high bit of each field) the sites whose set is empty. */
    private long emptySites(final long v) {
        return ~(((v & lowBits) + lowBits) | v) & highBits;
    }

    /** Fitch combination: the intersection where it is not empty, the union elsewhere. */
    private void fitch(final long[] a, final long[] b, final long[] out) {
        final int shift = states - 1;
        for (int k = 0; k < words; k++) {
            final long both = a[k] & b[k];
            out[k] = both | ((a[k] | b[k]) & ((emptySites(both) >>> shift) * fieldMask));
        }
    }

    private int changes(final long[] a, final long[] b) {
        int c = 0;
        for (int k = 0; k < words; k++) c += Long.bitCount(emptySites(a[k] & b[k]));
        return c;
    }

    /** Bring the sets from below up to date for the tree as it is now; only nodes whose children changed are redone. */
    private void refreshDown(final Node x) {
        if (x.isLeaf()) return;
        final Node left = x.getLeft(), right = x.getRight();
        refreshDown(left);
        refreshDown(right);
        final int nr = x.getNr(), a = left.getNr(), b = right.getNr();
        if (dKeyL[nr] == a && dKeyR[nr] == b && dKeyVL[nr] == verD[a] && dKeyVR[nr] == verD[b]) return;
        fitch(dSet[a], dSet[b], tmp);
        if (!Arrays.equals(tmp, dSet[nr])) { System.arraycopy(tmp, 0, dSet[nr], 0, words); verD[nr]++; }
        dKeyL[nr] = a; dKeyR[nr] = b; dKeyVL[nr] = verD[a]; dKeyVR[nr] = verD[b];
    }

    /** The same for the sets from above of the children of x. */
    private void refreshUp(final Node x) {
        if (x.isLeaf()) return;
        final int nr = x.getNr();
        for (int side = 0; side < 2; side++) {
            final Node child = side == 0 ? x.getLeft() : x.getRight(), other = side == 0 ? x.getRight() : x.getLeft();
            final int c = child.getNr(), b = other.getNr();
            if (!(uKeyP[c] == nr && uKeyS[c] == b && uKeyVP[c] == verU[nr] && uKeyVS[c] == verD[b])) {
                fitch(uSet[nr], dSet[b], tmp);
                if (!Arrays.equals(tmp, uSet[c])) { System.arraycopy(tmp, 0, uSet[c], 0, words); verU[c]++; }
                uKeyP[c] = nr; uKeyS[c] = b; uKeyVP[c] = verU[nr]; uKeyVS[c] = verD[b];
            }
            refreshUp(child);
        }
    }

    /**
     * Computes the cost of the branch above every node of the rest of the tree, for the subtree below i, which is
     * not the root: the rest of the tree is the tree without i and its parent, the sibling of i in the place of the
     * parent.
     */
    void compute(final Tree tree, final Node i) {
        final Node root = tree.getRoot(), p = i.getParent(), s = p.getLeft() == i ? p.getRight() : p.getLeft(), gp = p.getParent();
        refreshDown(root);
        final int rootNr = root.getNr();
        if (uKeyP[rootNr] != -2) { Arrays.fill(uSet[rootNr], -1L); verU[rootNr]++; uKeyP[rootNr] = -2; }
        refreshUp(root);
        stamp++;
        // sets from below change only on the path from gp to the root, and only until one comes out as before
        long[] childSet = dSet[s.getNr()];
        Node skip = p;
        for (Node a = gp; a != null; a = a.getParent()) {
            final int nr = a.getNr();
            final Node other = a.getLeft() == skip ? a.getRight() : a.getLeft();
            fitch(childSet, dSet[other.getNr()], d2[nr]);
            if (Arrays.equals(d2[nr], dSet[nr])) break;
            dStamp[nr] = stamp;
            childSet = d2[nr];
            skip = a;
        }
        final long[] sub = dSet[i.getNr()];
        if (gp == null) {
            Arrays.fill(u2[s.getNr()], -1L);
            restCosts(s, u2[s.getNr()], true, sub, p, s);
        } else {
            restCosts(root, uSet[rootNr], false, sub, p, s);
        }
        if (check) checkCosts(tree, i, p, s, gp);
    }

    private void restCosts(final Node x, final long[] up, final boolean upChanged, final long[] sub, final Node p, final Node s) {
        final int nr = x.getNr();
        final boolean downChanged = dStamp[nr] == stamp;
        final long[] branch;
        if (!upChanged && !downChanged) {
            if (bKeyD[nr] != verD[nr] || bKeyU[nr] != verU[nr]) {
                fitch(dSet[nr], uSet[nr], bSet[nr]);
                bKeyD[nr] = verD[nr]; bKeyU[nr] = verU[nr];
            }
            branch = bSet[nr];
        } else {
            fitch(downChanged ? d2[nr] : dSet[nr], up, tmp);
            branch = tmp;
        }
        cost[nr] = changes(sub, branch);
        if (x.isLeaf()) return;
        Node left = x.getLeft(), right = x.getRight();
        if (left == p) left = s;
        if (right == p) right = s;
        for (int side = 0; side < 2; side++) {
            final Node child = side == 0 ? left : right, other = side == 0 ? right : left;
            final int cn = child.getNr(), bn = other.getNr();
            if (!upChanged && dStamp[bn] != stamp && child != s && other != s) {
                // the set from above of the child is as cached
                restCosts(child, uSet[cn], false, sub, p, s);
            } else {
                fitch(up, dStamp[bn] == stamp ? d2[bn] : dSet[bn], u2[cn]);
                final boolean changed = !Arrays.equals(u2[cn], uSet[cn]);
                restCosts(child, changed ? u2[cn] : uSet[cn], changed, sub, p, s);
            }
        }
    }

    /** Recompute every cost from the tips and compare. */
    private void checkCosts(final Tree tree, final Node i, final Node p, final Node s, final Node gp) {
        final long[][] store = new long[dSet.length][];
        final long[] sub = plainDown(i, p, s, store);
        final Node restRoot = gp == null ? s : tree.getRoot();
        plainDown(restRoot, p, s, store);
        final long[] all = new long[words];
        Arrays.fill(all, -1L);
        plainUp(restRoot, all, sub, p, s, store);
    }

    private long[] plainDown(final Node x, final Node p, final Node s, final long[][] store) {
        if (x.isLeaf()) return store[x.getNr()] = dSet[x.getNr()];
        Node left = x.getLeft(), right = x.getRight();
        if (left == p) left = s;
        if (right == p) right = s;
        final long[] out = new long[words];
        fitch(plainDown(left, p, s, store), plainDown(right, p, s, store), out);
        return store[x.getNr()] = out;
    }

    private void plainUp(final Node x, final long[] up, final long[] sub, final Node p, final Node s, final long[][] store) {
        final int nr = x.getNr();
        final long[] branch = new long[words];
        fitch(store[nr], up, branch);
        final int c = changes(sub, branch);
        if (c != cost[nr]) throw new IllegalStateException("cached parsimony cost " + cost[nr] + " differs from " + c + " at node " + nr);
        if (x.isLeaf()) return;
        Node left = x.getLeft(), right = x.getRight();
        if (left == p) left = s;
        if (right == p) right = s;
        for (int side = 0; side < 2; side++) {
            final Node child = side == 0 ? left : right, other = side == 0 ? right : left;
            final long[] out = new long[words];
            fitch(up, store[other.getNr()], out);
            plainUp(child, out, sub, p, s, store);
        }
    }
}

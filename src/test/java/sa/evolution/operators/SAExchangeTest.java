package sa.evolution.operators;

import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeParser;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.Timeout;

import static org.junit.jupiter.api.Assertions.assertEquals;

public class SAExchangeTest {

    /**
     * A tree of two taxa has no narrow exchange: the move is refused. The search for a node below a child of
     * the root did not end on such a tree.
     */
    @Test
    @Timeout(10)
    public void narrowOnTwoTaxa() {
        Tree tree = new TreeParser("(A:1.0,B:0.5):0.0;", false, false, true, 0);
        SAExchange operator = new SAExchange();
        operator.initByName("tree", tree, "weight", 1.0);
        assertEquals(Double.NEGATIVE_INFINITY, operator.narrow(tree), 0.0);
        assertEquals(Double.NEGATIVE_INFINITY, operator.wide(tree), 0.0);
    }
}

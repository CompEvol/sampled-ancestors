package sa.evolution.speciation;

import beast.base.evolution.operator.TipDatesRandomWalker;
import beast.base.evolution.tree.Tree;
import beast.base.inference.Logger;
import beast.base.inference.MCMC;
import beast.base.inference.Operator;
import beast.base.inference.State;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import org.junit.jupiter.api.Test;
import sa.evolution.operators.SampledNodeDateRandomWalker;
import sa.util.ZeroBranchSATreeParser;

import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * An analysis of trees with sampled ancestors is refused when it has an operator that is wrong for them, and
 * not when the operator on the ages of the tips is the one of the package.
 */
public class SAOperatorCheckTest {

    private static final String TREE = "((a:1.0,b:0.5):0.5,(c:1.2,d:0.0):0.3):0.0";

    /** The model with this removal probability, in a chain that has the operator on the ages of tips. */
    private static SABirthDeathModel inChain(Operator operator, double removal) throws Exception {
        Tree tree = new ZeroBranchSATreeParser(TREE, false, true, 0);
        SABirthDeathModel model = new SABirthDeathModel();
        model.setInputValue("tree", tree);
        model.setInputValue("origin", new RealScalarParam<>(3.0, PositiveReal.INSTANCE));
        model.setInputValue("removalProbability", new RealScalarParam<>(removal, UnitInterval.INSTANCE));
        model.setInputValue("rho", new RealScalarParam<>(0.5, UnitInterval.INSTANCE));
        model.setInputValue("birthRate", new RealScalarParam<>(1.0, PositiveReal.INSTANCE));
        model.setInputValue("deathRate", new RealScalarParam<>(0.4, NonNegativeReal.INSTANCE));
        model.setInputValue("samplingRate", new RealScalarParam<>(0.3, NonNegativeReal.INSTANCE));
        model.initAndValidate();
        operator.initByName("tree", tree, "windowSize", 0.1, "weight", 1.0);
        operator.setID("ages");
        State state = new State();
        state.initByName("stateNode", tree);
        MCMC mcmc = new MCMC();
        Logger logger = new Logger();
        logger.initByName("logEvery", 1, "log", model);
        mcmc.initByName("chainLength", 1L, "state", state, "distribution", model, "operator", operator, "logger", logger);
        return model;
    }

    @Test
    public void theOperatorOnTheAgeOfATipAloneIsRefused() throws Exception {
        SABirthDeathModel model = inChain(new TipDatesRandomWalker(), 0.0);
        IllegalArgumentException e = assertThrows(IllegalArgumentException.class, model::calculateLogP);
        assertTrue(e.getMessage().contains("TipDatesRandomWalker (id=ages)"), e.getMessage());
        assertTrue(e.getMessage().contains("SampledNodeDateRandomWalker"), e.getMessage());
    }

    @Test
    public void theOperatorOfThePackageIsNotRefusedNorAnyWhenTheRemovalProbabilityIsOne() throws Exception {
        assertFalse(Double.isNaN(inChain(new SampledNodeDateRandomWalker(), 0.0).calculateLogP()));
        inChain(new TipDatesRandomWalker(), 1.0).calculateLogP();
    }
}

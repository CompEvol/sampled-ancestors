package sa.evolution.speciation;

import beast.base.inference.MCMC;
import beast.base.inference.Operator;
import beast.base.inference.StateNode;
import beast.base.core.BEASTInterface;
import beast.base.core.Citation;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.core.Log;
import beast.base.evolution.alignment.Taxon;
import beast.base.evolution.operator.Exchange;
import beast.base.evolution.operator.ScaleOperator;
import beast.base.evolution.operator.SubtreeSlide;
import beast.base.evolution.operator.TipDatesRandomWalker;
import beast.base.evolution.operator.Uniform;
import beast.base.evolution.operator.WilsonBalding;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.Real;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.type.IntScalar;
import beast.base.spec.type.RealScalar;
import beast.base.spec.domain.NonNegativeInt;
import sa.evolution.tree.TreeWOffset;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeDistribution;
import beast.base.evolution.tree.TreeInterface;

import java.util.List;

/**
 * @author Alexandra Gavryushkina
 */

//The tree density is from: Tanja Stadler et al. "Estimating the Basic Reproductive Number from Viral Sequence Data"

@Description("Calculate tree density under Birth Death Sampling Through Time Model for Epidemics " +
        "that is the BDM where an individual is sampled at a time with a constant rate psi" +
        " and where an individual becomes noninfectious immediately after the sampling" +
        "with a constant probability r")
@Citation(value = "Gavryushkina A, Welch D, Stadler T, Drummond AJ (2014) \n" +
        "Bayesian inference of sampled ancestor trees for epidemiology and fossil calibration. \n" +
        "PLoS Comput Biol 10(12): e1003919. doi:10.1371/journal.pcbi.1003919",
        year = 2014, firstAuthorSurname = "Gavryushkina", DOI="10.1371/journal.pcbi.1003919")
public class SABirthDeathModel extends TreeDistribution {

	public Input<TreeWOffset> treeWOffsetInput =
            new Input<>("treeWOffset", "Optional fully extinct tree", (TreeWOffset)null);

    //'direct' parameters
    public Input<RealScalar<? extends PositiveReal>> originInput =
            new Input<>("origin", "The time when the process started");
    public Input<RealScalar<? extends PositiveReal>> birthRateInput =
            new Input<>("birthRate", "Birth rate", Input.Validate.REQUIRED);
    public Input<RealScalar<? extends NonNegativeReal>> deathRateInput =
            new Input<>("deathRate", "Death rate", Input.Validate.REQUIRED);
    public Input<RealScalar<? extends NonNegativeReal>> samplingRateInput =
            new Input<>("samplingRate", "Sampling rate per individual", Input.Validate.REQUIRED);

    //transformed parameters:
    public Input<RealScalar<? extends PositiveReal>> expectedNInput =
            new Input<>("expectedN", "The expected-N-at-present parameterisation of T");
    public Input<RealScalar<? extends Real>> diversificationRateInput =
            new Input<>("diversificationRate", "Net diversification rate. Birth rate - death rate", Input.Validate.XOR, birthRateInput);
    public Input<RealScalar<? extends UnitInterval>> turnoverInput =
            new Input<>("turnover", "Turnover. Death rate/birth rate", Input.Validate.XOR, deathRateInput);
    public Input<RealScalar<? extends UnitInterval>> samplingProportionInput =
            new Input<>("samplingProportion", "The probability of sampling prior to death. Sampling rate/(sampling rate + death rate)", Input.Validate.XOR, samplingRateInput);


    // r parameter
    public Input<RealScalar<? extends UnitInterval>> removalProbability =
            new Input<>("removalProbability", "The probability that an individual is removed from the process after the sampling", Input.Validate.REQUIRED);

    public Input<RealScalar<? extends UnitInterval>> rhoProbability =
            new Input<>("rho", "Probability of an individual to be sampled at present");

    // if the tree likelihood is condition on sampling at least one individual then set to true one of the inputs:
    public Input<Boolean> conditionOnSamplingInput = new Input<>("conditionOnSampling", "the tree " +
            "likelihood is conditioned on sampling at least one individual if condition on origin or at least one individual on both sides of the root if condition on root", false);
    public Input<Boolean> conditionOnRhoSamplingInput = new Input<>("conditionOnRhoSampling", "the tree " +
            "likelihood is conditioned on sampling at least one individual in present if condition on origin or at lease one extant individual on both sides of the root if condition on root", false);

    public Input<Boolean> conditionOnRootInput = new Input<>("conditionOnRoot", "the tree " +
            "likelihood is conditioned on the root height otherwise on the time of origin", false);

    public Input<Boolean> conditionOnFossilAgesInput = new Input<>("conditionOnFossilAges", "the density is that of " +
            "the tree given the taxa and their ages: the tree prior. The extant taxa, the fossil taxa and the age " +
            "of every fossil are given; the topology, the branching times and which fossils are sampled ancestors " +
            "are random, and the density integrates to one over them, on labelled trees, a tree counted once " +
            "whichever of its children is stored on the left. The density does not include the probability of the " +
            "taxa or of their ages: for that, add SABirthDeathTaxaModel, and the two together are the density of " +
            "the tree and the taxa jointly. Do not sample the fossil ages under this density alone. Without " +
            "origin, expectedN and conditionOnRoot, the origin is integrated out under the improper uniform " +
            "prior on (0, infinity); with conditionOnRoot the density is given the root age (a branching with a " +
            "sample on each side); with origin or expectedN it is given the origin. Requires rho > 0, an extant " +
            "taxon, and conditionOnSampling and conditionOnRhoSampling false.", false);

    public Input<Taxon> taxonInput = new Input<>("taxon", "a name of the taxon for which to calculate the prior probability of" +
            "being sampled ancestor under the model", (Taxon) null);

    public final Input<IntScalar<? extends NonNegativeInt>> SATaxonInput = new Input<>("SAtaxon", "A binary parameter is equal to zero " +
            "if the taxon is not a sampled ancestor (that is, it does not have sampled descendants) and to one " +
            "if it is a sampled ancestor (that is, it has sampled descendants)");

    protected double r;
    protected double lambda;
    protected double mu;
    protected double psi;
    protected double c1;
    protected double c2;
    protected double origin;
    protected double rho;
    protected boolean transform; //is true if the model is parametrised through transformed parameters

    protected boolean transformT = false;
    protected boolean originSpecified;
    /** conditionOnFossilAges without an origin or a root condition: the origin integrated out */
    protected boolean originIntegrated;
    /** conditionOnFossilAges */
    protected boolean fossilAges;

    protected boolean lambdaExceedsMu = false;
    protected String taxonName;
    protected double taxonAge;
    
    protected TreeWOffset combinedTree;

    public void initAndValidate() {

        if (originInput.get() != null && expectedNInput.get() != null){
            throw new IllegalArgumentException("Only one of (origin, expectedN) inputs may be specified.");
        }

        originSpecified = originInput.get() != null || expectedNInput.get() != null;
        transformT = expectedNInput.get() != null;

        fossilAges = conditionOnFossilAgesInput.get();
        originIntegrated = fossilAges && !originSpecified && !conditionOnRootInput.get();

        if (fossilAges) {
            if (conditionOnSamplingInput.get() || conditionOnRhoSamplingInput.get()) {
                throw new IllegalArgumentException("conditionOnFossilAges replaces the other conditions: set " +
                        "conditionOnSampling and conditionOnRhoSampling to false.");
            }
            if (rhoProbability.get() == null || !(rhoProbability.get().get() > 0)) {
                throw new IllegalArgumentException("conditionOnFossilAges requires rho > 0.");
            }
            if (taxonInput.get() != null) {
                throw new IllegalArgumentException("conditionOnFossilAges is not available with the taxon input.");
            }
        }

        if (!originSpecified && !conditionOnRootInput.get() && !originIntegrated) {
            throw new IllegalArgumentException("Specify one of (origin, expectedN) inputs, set conditionOnRoot input to \"true\", " +
                    "or set conditionOnFossilAges to \"true\" to integrate the origin out");
        }

        if (originSpecified && conditionOnRootInput.get()) {
            throw new RuntimeException("Remove (origin/expectedN) input or set conditionOnRoot input to \"false\"");
        }

        if (conditionOnSamplingInput.get() && conditionOnRhoSamplingInput.get()){
            throw new IllegalArgumentException("Either set to \"true\" only one of conditionOnSampling and conditionOnRhoSampling inputs or don't specify both!");
        }

        if (birthRateInput.get() != null && deathRateInput.get() != null && samplingRateInput.get() != null) {

            transform = false;

        } else if (diversificationRateInput.get() != null && turnoverInput.get() != null && samplingProportionInput.get() != null) {

            transform = true;

        } else {
            throw new IllegalArgumentException("Either specify birthRate, deathRate and samplingRate OR specify diversificationRate, turnover and samplingProportion!");
        }
        
        combinedTree = treeWOffsetInput.get();
        if(combinedTree == null) {
        	combinedTree = new TreeWOffset();
        	combinedTree.setInputValue("tree", treeInput.get());
        	combinedTree.initAndValidate();
        }
        else if(treeInput.get() != null) {
        	System.err.println("Both tree and treeWOffset specified as inputs, using treeWOffset.");
        }
        double rootHeight = combinedTree.getTree().getRoot().getHeight();
        if (originSpecified && origin() < rootHeight){
            throw new IllegalArgumentException("Initial value of origin (" + origin() + ") should be greater than initial root height (" +rootHeight + ")");
        }

        if (conditionOnRootInput.get() && !conditionOnRhoSamplingInput.get() && !conditionOnSamplingInput.get() && !fossilAges) {
            throw new IllegalArgumentException("When conditioning on the root, we always assume that both sides of the initial bifurcation event are sampled. Please set either " +
                    "conditionOnSampling or conditionOnRhoSampling to true.");
        }


//        r = becomeNoninfectiousAfterSamplingProbability.get().getValue();
//        if (rhoProbability.get() != null ) {/home/rbou019/workspace/sampled-ancestors/dist/SA.v2.1.0.zip
//            rho = rhoProbability.get().getValue();
//        } else {
//            rho = 0.;
//        }
//        c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
//        c2 = -(lambda - mu - 2*lambda*rho - psi) / c1;
//        origin = originInput.get().getValue();
        
        // sanity check for sampled ancestor analysis
    	boolean isSAAnalysis = false;
    	if (removalProbability.get() != null && removalProbability.get().get() >= 1.0
    	        && removalProbability.get() instanceof StateNode sn && sn.isEstimatedInput.get()) {
    		// default parameters have estimated=true by default.
    		// check there is an operator on this parameter
    		for (BEASTInterface o : ((BEASTInterface) removalProbability.get()).getOutputs()) {
    			if (o instanceof Operator) {
    				isSAAnalysis = true;
    			}
    		}
    	}
        // with a removal probability below one, or one that is sampled, the tree may have sampled ancestors
        sampledAncestors = removalProbability.get() != null && removalProbability.get().get() < 1.0 || isSAAnalysis;
        // the operators are found here when the analysis is already built (BEAUti), and otherwise when the
        // density is first computed
        checkOperators();

        if (taxonInput.get() != null) {
    	    if (SATaxonInput == null) {
                throw new IllegalArgumentException("If the taxon input is specified SAInput also has to be specified");
            }
            if (conditionOnRootInput.get()) {
                throw new RuntimeException("Calculate the prior probability of a taxon is not implemented under the model" +
                        "with conditionOnTheRoot option!");
            }
    	    taxonName = taxonInput.get().getID();
    	    TreeInterface tree = treeInput.get();
    	    taxonAge = 0.0;
    	    for (int i=0; i<tree.getLeafNodeCount(); i++) {
    	        Node node=tree.getNode(i);
    	        if (taxonName.equals(node.getID())) {
    	            taxonAge = node.getHeight();
                }
            }
        }
    }

    private boolean sampledAncestors, operatorsChecked;

    /**
     * Refuses an analysis of trees with sampled ancestors that has an operator which is wrong for them: one that
     * moves the age of a tip alone, which makes a sampled ancestor a tip with nothing that makes a tip a sampled
     * ancestor, or an operator of trees without sampled ancestors on this tree. The chain of such an analysis
     * does not have the posterior as its stationary law.
     */
    private void checkOperators() {
        if (!sampledAncestors || operatorsChecked) {
            return;
        }
        List<Operator> operators = getOperators(this);
        if (operators == null) {
            return;
        }
        operatorsChecked = true;
        StringBuilder wrong = new StringBuilder();
        for (Operator op : operators) {
            boolean isOK = true;
            if (op.getClass().isAssignableFrom(TipDatesRandomWalker.class) ||
                    (op.getClass().isAssignableFrom(SubtreeSlide.class) && ((SubtreeSlide)op).treeInput.get() == treeInput.get()) ||
                    (op.getClass().isAssignableFrom(WilsonBalding.class) && ((WilsonBalding)op).treeInput.get() == treeInput.get()) ||
                    (op.getClass().isAssignableFrom(Uniform.class) && ((Uniform)op).treeInput.get() == treeInput.get()) ||
                    (op.getClass().isAssignableFrom(Exchange.class) && ((Exchange)op).treeInput.get() == treeInput.get())) {
                isOK = false;
            } else if (op.getClass().isAssignableFrom(ScaleOperator.class)
                    || op.getClass().getName().equals("beast.base.spec.evolution.operator.ScaleTreeOperator")) {
                // an operator that scales this tree is to be SAScaleOperator
                for (StateNode o : op.listStateNodes()) {
                    if (o == treeInput.get()) {
                        isOK = false;
                    }
                }
            }
            if (!isOK) {
                wrong.append("\n  ").append(op.getClass().getSimpleName()).append(" (id=").append(op.getID()).append(")");
            }
        }
        if (wrong.length() > 0) {
            throw new IllegalArgumentException("The analysis has operators that are not valid for trees with sampled ancestors:"
                    + wrong + "\nWith such an operator the chain does not sample the posterior. For the ages of tips, use "
                    + "sa.evolution.operators.SampledNodeDateRandomWalker in place of TipDatesRandomWalker: in BEAUti, add the "
                    + "prior on the tips as a 'Sampled Ancestors MRCA prior' and not as an 'MRCA prior' (in a script, "
                    + "mrca NAME tipsonly kind='Sampled Ancestors MRCA prior'). For the tree, use the operators of the "
                    + "package (SAScaleOperator, SAExchange, SAUniform, SAWilsonBalding, SAHeatBathSPR). If the tree has "
                    + "no sampled ancestors, fix the removal probability to 1.");
        }
    }

    private List<Operator> getOperators(BEASTInterface o) {
    	for (BEASTInterface out : o.getOutputs()) {		
    		if (out instanceof MCMC) {
    			return ((MCMC)out).operatorsInput.get();
    		} else {
    			List<Operator> list = getOperators(out);
    			if (list != null) {
    				return list;
    			}
    		}
    	}
		return null;
	}

    /**
     * c1 c2 = lambda (2 rho - 1) + mu + psi. The functions below are written in c1 and this product, and not
     * in c2, which is infinite at c1 = 0: with no sampling through time and the death rate equal to the birth
     * rate. Near that point c2 is large and the forms in c2 lose every digit to cancellation.
     */
    public static double c1c2(double lambda, double mu, double psi, double rho) {
        return -(lambda - mu - 2 * lambda * rho - psi);
    }

    /** tanh(y) / y, which is 1 at y = 0. */
    private static double tanhc(double y) {
        return Math.abs(y) < 1e-4 ? 1 - y * y / 3 : Math.tanh(y) / y;
    }

    /** sinh(y) / y, which is 1 at y = 0. */
    private static double sinhc(double y) {
        return Math.abs(y) < 1e-4 ? 1 + y * y / 6 : Math.sinh(y) / y;
    }

    /**
     * The probability that a lineage at age t leaves no sample,
     * (lambda + mu + psi - 2 B'(t)/B(t)) / (2 lambda), with B(t) = 2 cosh(c1 t/2) + c1 c2 t sinhc(c1 t/2):
     * the usual expression, finite at c1 = 0, where it is 1 - rho / (1 + lambda rho t).
     */
    public static double p0(double t, double lambda, double mu, double psi, double rho, double c1) {
        double a = c1c2(lambda, mu, psi, rho);
        double y = c1 * t / 2;
        return (lambda + mu + psi - 2 * (c1 * Math.tanh(y) + a) / (2 + a * t * tanhc(y))) / (2 * lambda);
    }

    /** q(t) = B(t)^2, the usual expression, finite at c1 = 0, where it is 4 (1 + lambda rho t)^2. */
    public static double q(double t, double lambda, double mu, double psi, double rho, double c1) {
        double a = c1c2(lambda, mu, psi, rho);
        double y = c1 * t / 2;
        double b = 2 * Math.cosh(y) + a * t * sinhc(y);
        return b * b;
    }

	private double p0s(double t, double c1, double c2) {
        return r + (1 - r) * p0(t, lambda, mu, psi, rho, c1);
    }

    protected double log_p0s(double t, double c1, double c2) {
        return Math.log(r + (1 - r) * p0(t, lambda, mu, psi, rho, c1));
    }

    protected double oneMinusP0(double t, double c1, double c2) {
        return 1 - p0(t, lambda, mu, psi, rho, c1);
    }

    protected double log_oneMinusP0(double t, double c1, double c2) {
        return Math.log(1 - p0(t, lambda, mu, psi, rho, c1));
    }

    /**
     * The probability that a lineage at age t leaves a sample at the present. A sampling with removal ends
     * the lineage, as a death does, so the number of extant samples is that of a birth-death process with the
     * death rate mu + r psi: with d = lambda - mu - r psi,
     * rho d / (lambda rho + (d - lambda rho) e^(-d t)), written so that it is finite at d = 0.
     */
    protected double oneMinusP0Hat(double t, double c1, double c2) {
        double d = lambda - mu - r * psi;
        double e = Math.exp(-d * t);
        // (1 - e^(-d t)) / d, which is t at d = 0
        double w = Math.abs(d * t) < 1e-8 ? t * (1 - d * t / 2) : -Math.expm1(-d * t) / d;
        return rho / (lambda * rho * w + e);
    }

    protected double log_oneMinusP0Hat(double t, double c1, double c2) {
        return Math.log(oneMinusP0Hat(t, c1, c2));
    }

    protected double pS(double t) {
        return psi*Math.exp((lambda - mu - psi*r) * t);
    }

    /**
     * log of the integral over the origin of g(T) = 1/q(T) above h:
     * &#8747;_h^&#8734; dT / q(T) = 1 / (c1 (1 + c2) ((1 - c2) + (1 + c2) e^(c1 h)))
     * (PhyloLean: integral_bdsG_Ioi).
     */
    protected double log_qTail(double h, double c1, double c2) {
        // 1 / ((c1 + c1 c2) e^(c1 h/2) B(h)), with q = B^2: finite at c1 = 0
        return -Math.log(c1 + c1c2(lambda, mu, psi, rho)) - c1 * h / 2 - Math.log(q(h, c1, c2)) / 2;
    }

    protected double q(double t, double c1, double c2) {
        return q(t, lambda, mu, psi, rho, c1);
    }

    protected double log_q(double t, double c1, double c2) {
        return Math.log(q(t, lambda, mu, psi, rho, c1));
    }

    /**
     * @return the current origin, regardless of parameterization
     */
    private double origin() {
        if (transformT) {
            double N = expectedNInput.get().get();
            return Math.log((1.0 - turnover())*N + turnover())/d();
        }
        return originInput.get().get();
    }

    /**
     * @return the current diversification rate, regardless of parametrization.
     */
    private double d() {
        if (transform) return diversificationRateInput.get().get();

        double lambda = birthRateInput.get().get();
        return lambda * (1.0 - turnover());
    }

    /**
     * @return the current turnover, regardless of parametrization.
     */
    private double turnover() {
        if (transform) return turnoverInput.get().get();

        double lambda = birthRateInput.get().get();
        double mu = deathRateInput.get().get();

        return mu/lambda;
    }

    private void transformParameters() {
        double d = diversificationRateInput.get().get();
        double r_turnover = turnoverInput.get().get();
        double s = samplingProportionInput.get().get();
        lambda = d/(1-r_turnover);
        mu = r_turnover*lambda;
        psi = mu*s/(1-s);
    }

    /**
     * The current rates, for an operator that draws from this prior: lambda, mu, psi, rho, the removal probability
     * and the origin, which is infinite if the model has none.
     */
    public double[] currentRates() {
        updateParameters();
        return new double[]{lambda, mu, psi, rho, r, origin};
    }

    protected void updateParameters() {

        if (transform) {
            transformParameters();
        } else {
            lambda = birthRateInput.get().get();
            mu = deathRateInput.get().get();
            psi = samplingRateInput.get().get();
        }

        r = removalProbability.get().get();
        if (rhoProbability.get() != null ) {
            rho = rhoProbability.get().get();
        } else {
            rho = 0.;
        }
        c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
        c2 = -(lambda - mu - 2*lambda*rho - psi) / c1;
        if (originSpecified){
            origin = origin();
        }  else {
            origin = Double.POSITIVE_INFINITY;
        }
    }

    @Override
    public double calculateLogP() {
        checkOperators();
    	Tree tree = combinedTree.getTree(); 
    	
        int nodeCount = tree.getNodeCount();
        updateParameters();
        if (lambdaExceedsMu && lambda <= mu) {
            return Double.NEGATIVE_INFINITY;
        }

        if (lambda < 0 || mu < 0 || psi < 0) {
            return Double.NEGATIVE_INFINITY;
        }

        //double x0 = tree.getRoot().getHeight() + origToRootDistance;
        double x0 = origin;

        if (taxonInput.get() != null) {

            if (taxonAge > origin) {
                return Double.NEGATIVE_INFINITY;
            }
            logP = 0.0;

            if (conditionOnSamplingInput.get()) {
                logP -= Math.log(oneMinusP0(x0, c1, c2));
            }

            if (conditionOnRhoSamplingInput.get()) {
                logP -= Math.log(oneMinusP0Hat(x0, c1, c2));
            }

            if (SATaxonInput.get().get() == 0) {
                logP += Math.log(1 - oneMinusP0(taxonAge, c1, c2));
            } else {
                logP += Math.log(oneMinusP0(taxonAge, c1, c2));
            }

            return logP;
        }

        double x1 = combinedTree.getHeightOfNode(tree.getRoot().getNr());

        if (x0 < x1 || r==1 && tree.getDirectAncestorNodeCount() > 0) {
            return Double.NEGATIVE_INFINITY;
        }
        
        logP = 0;
        if (fossilAges) {
            // the tree prior: the density over its integral over the trees with the same taxa and ages
            int m = extantSampleCount(tree);
            if (m == 0) {
                return Double.NEGATIVE_INFINITY;
            }
            if (conditionOnRootInput.get() && tree.getRoot().isFake()) {
                return Double.NEGATIVE_INFINITY;
            }
            double logZ = logFossilAgesNormaliser(m, fossilAgesOf(tree), normaliserAge(x0, x1));
            if (!Double.isFinite(logZ)) {
                return Double.NEGATIVE_INFINITY;
            }
            double base = originIntegrated ? log_qTail(x1, c1, c2)
                    : conditionOnRootInput.get() ? -Math.log(q(x1, c1, c2)) : -Math.log(q(x0, c1, c2));
            logP = base - logZ;
        } else if (!conditionOnRootInput.get()){
            logP = -Math.log(q(x0, c1, c2));
        } else {
            if (tree.getRoot().isFake()){ //when conditioning on the root we assume the process
                //starts at the time of the first branching event and
                //that means that the root can not be a sampled ancestor
                return Double.NEGATIVE_INFINITY;
            } else {
                logP = -Math.log(q(x1, c1, c2));
            }
        }

        if (conditionOnSamplingInput.get()) {
            if (conditionOnRootInput.get()) {
                logP -= Math.log(lambda*oneMinusP0(x1, c1, c2)* oneMinusP0(x1, c1, c2));
            } else {
                logP -= Math.log(oneMinusP0(x0, c1, c2));
            }

        }

        if (conditionOnRhoSamplingInput.get()) {
            if (conditionOnRootInput.get()) {
                logP -= Math.log(lambda*oneMinusP0Hat(x1, c1, c2)* oneMinusP0Hat(x1, c1, c2));
            }  else {
                logP -= Math.log(oneMinusP0Hat(x0, c1, c2));
            }
        }

        int internalNodeCount = tree.getLeafNodeCount() - tree.getDirectAncestorNodeCount() - 1;

        logP += internalNodeCount*Math.log(2);
        
        for (int i = 0; i < nodeCount; i++) {
            if (tree.getNode(i).isLeaf()) {
                if  (!tree.getNode(i).isDirectAncestor())  {
                    if (combinedTree.getHeightOfNode(i) > 0.000000000005 || rho == 0.) {
                        logP += Math.log(psi) + Math.log(q(combinedTree.getHeightOfNode(i), c1, c2)) + Math.log(p0s(combinedTree.getHeightOfNode(i), c1, c2));
                    } else {
                        logP += Math.log(4*rho);
                    }
                }
            } else {
                if (tree.getNode(i).isFake()) {
                    if (r == 1) {
                        System.out.println("r = 1 but there are sampled ancestors in the tree");
                        System.exit(0);
                    }
                    logP += Math.log(psi) + Math.log(1 - r);
                } else {
                    logP += Math.log(lambda) - Math.log(q(combinedTree.getHeightOfNode(i), c1, c2));
                }
            }
        }

        if (!fossilAges) {
            // the density given the taxa and their ages is normalised over the labelled trees as it stands
            logP -= logLabellings(tree.getLeafNodeCount());
        }

        return logP;
    }

    /** The age the normaliser is read at: infinite with the origin integrated out, else the root age or the origin. */
    protected double normaliserAge(double x0, double x1) {
        return originIntegrated ? Double.POSITIVE_INFINITY : conditionOnRootInput.get() ? x1 : x0;
    }

    /** The ages of the leaves (tips and sampled ancestors) above the present, sorted. */
    protected double[] fossilAgesOf(Tree tree) {
        int k = 0;
        double[] a = new double[tree.getLeafNodeCount()];
        for (int i = 0; i < tree.getNodeCount(); i++) {
            double h = combinedTree.getHeightOfNode(i);
            if (tree.getNode(i).isLeaf() && (h > 0.000000000005 || tree.getNode(i).isDirectAncestor())) {
                a[k++] = h;
            }
        }
        double[] ages = java.util.Arrays.copyOf(a, k);
        java.util.Arrays.sort(ages);
        return ages;
    }

    // cache of log Z given the fossil ages: it depends on the parameters, m and the ages, not on the topology
    private double[] fossilNormaliserKey;
    private double fossilNormaliserValue = Double.NaN;

    /** log of the normaliser given m extant samples and the fossil ages (FossilAgesNormaliser). */
    protected double logFossilAgesNormaliser(int m, double[] ages, double age) {
        double[] key = new double[ages.length + 7];
        key[0] = m; key[1] = lambda; key[2] = mu; key[3] = psi; key[4] = rho; key[5] = r; key[6] = age;
        System.arraycopy(ages, 0, key, 7, ages.length);
        if (!Double.isNaN(fossilNormaliserValue) && java.util.Arrays.equals(key, fossilNormaliserKey)) {
            return fossilNormaliserValue;
        }
        fossilNormaliserValue = Double.isInfinite(age) ? FossilAgesNormaliser.logZ(m, ages, lambda, mu, psi, rho, r)
                : conditionOnRootInput.get() ? FossilAgesNormaliser.logZRoot(m, ages, lambda, mu, psi, rho, r, age)
                : FossilAgesNormaliser.logZOrigin(m, ages, lambda, mu, psi, rho, r, age);
        fossilNormaliserKey = key;
        return fossilNormaliserValue;
    }

    /** The number of leaves that are not sampled ancestors, at the present (the threshold of the tip terms). */
    protected int extantSampleCount(Tree tree) {
        int m = 0;
        for (int i = 0; i < tree.getNodeCount(); i++) {
            if (tree.getNode(i).isLeaf() && !tree.getNode(i).isDirectAncestor()
                    && combinedTree.getHeightOfNode(i) <= 0.000000000005) {
                m++;
            }
        }
        return m;
    }

    /**
     * log n!, the number of ways of naming n samples. The process gives a tree whose samples carry no names,
     * and the product of the rates above, with the factor 2 for each branching, is its density with left and
     * right not recorded. The names are assigned to the samples uniformly at random, so the density of the
     * tree on named taxa is that product over n!: the density of a labelled tree, as the coalescent priors
     * and the labelled Yule and birth-death priors are.
     */
    static double logLabellings(int n) {
        double s = 0;
        for (int i = 2; i <= n; i++) {
            s += Math.log(i);
        }
        return s;
    }

    @Override
    protected boolean requiresRecalculation() {
        return true;
    }

}


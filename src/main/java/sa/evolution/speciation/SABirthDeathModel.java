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

    public Input<Boolean> conditionOnSampleCountInput = new Input<>("conditionOnSampleCount", "the tree " +
            "likelihood is also conditioned on the number of samples (the number of leaves, sampled ancestors " +
            "included). With conditionOnRoot and conditionOnSampling, the density is that of the tree " +
            "given the root age, the number of samples and at least one sample on each side of the root. " +
            "Without origin, expectedN and conditionOnRoot, and with conditionOnRhoSampling, the origin is " +
            "integrated out under the improper uniform prior on (0, infinity): the density is that of the tree " +
            "given the number of samples and at least one sample at the present (requires rho > 0)."
            + " The density integrates to one over labelled trees, a tree counted once whichever of its children is stored on the left: the trees the tree operators sample.", false);

    public Input<Boolean> conditionOnExtantCountInput = new Input<>("conditionOnExtantCount", "the tree " +
            "likelihood is conditioned on the number of extant samples (leaves at the present that are not sampled " +
            "ancestors); the fossils stay random. Requires rho > 0, and conditionOnSampleCount, conditionOnSampling " +
            "and conditionOnRhoSampling false (at least one extant sample is implied). Without origin, expectedN " +
            "and conditionOnRoot, the origin is integrated out under the improper uniform prior on (0, infinity). " +
            "With conditionOnRoot, the density is that of the tree given the root age, the number of extant samples " +
            "and at least one sample (of any kind) on each side of the root. With origin or expectedN, the density " +
            "is that of the tree given the origin and the number of extant samples. With the taxa fixed, as in BEAST, "
            + "the number of fossils is fixed too, so this density does not integrate to one over the trees the sampler "
            + "visits; use conditionOnExtantAndFossilCounts for that", false);

    public Input<Boolean> conditionOnFossilAgesInput = new Input<>("conditionOnFossilAges", "the tree " +
            "likelihood is conditioned on the samples: the number of extant samples, the number of fossils and the " +
            "fossil ages; the topology, the bifurcation times and which fossils are sampled ancestors stay random. " +
            "This is the law for an analysis with fixed fossil ages (do not use it if the fossil ages are sampled). " +
            "Without origin, expectedN and conditionOnRoot, the origin is integrated out under the improper uniform " +
            "prior on (0, infinity); with conditionOnRoot the density is given the root age (a bifurcation with a " +
            "sample on each side); with origin or expectedN it is given the origin. Requires rho > 0 and the other " +
            "condition inputs false."
            + " The density integrates to one over labelled trees, a tree counted once whichever of its children is stored on the left: the trees the tree operators sample.", false);

    public Input<Boolean> conditionOnExtantAndFossilCountsInput = new Input<>("conditionOnExtantAndFossilCounts",
            "the tree likelihood is conditioned on the number of extant samples and the number of fossils; the fossil " +
            "ages, the topology, the bifurcation times and which fossils are sampled ancestors stay random, so fixed " +
            "fossil ages are data and the density includes their likelihood. Without origin, expectedN and " +
            "conditionOnRoot, the origin is integrated out under the improper uniform prior on (0, infinity); with " +
            "conditionOnRoot the density is given the root age (a bifurcation with a sample on each side); with " +
            "origin or expectedN it is given the origin. Requires rho > 0 and the other condition inputs false."
            + " The density integrates to one over labelled trees, a tree counted once whichever of its children is stored on the left: the trees the tree operators sample.", false);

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
    /** conditionOnSampleCount or conditionOnExtantCount without an origin or a root condition: the origin integrated out */
    protected boolean originIntegrated;
    /** conditionOnExtantCount */
    protected boolean extantCount;
    /** conditionOnFossilAges */
    protected boolean fossilAges;
    /** conditionOnExtantAndFossilCounts */
    protected boolean fossilCount;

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

        extantCount = conditionOnExtantCountInput.get();
        fossilAges = conditionOnFossilAgesInput.get();
        fossilCount = conditionOnExtantAndFossilCountsInput.get();
        originIntegrated = !originSpecified && !conditionOnRootInput.get()
                && (conditionOnSampleCountInput.get() || extantCount || fossilAges || fossilCount);

        if (fossilAges && fossilCount) {
            throw new IllegalArgumentException("conditionOnFossilAges and conditionOnExtantAndFossilCounts cannot both be true.");
        }
        if (fossilAges || fossilCount) {
            String name = fossilAges ? "conditionOnFossilAges" : "conditionOnExtantAndFossilCounts";
            if (conditionOnSampleCountInput.get() || extantCount || conditionOnSamplingInput.get()
                    || conditionOnRhoSamplingInput.get()) {
                throw new IllegalArgumentException(name + " replaces the other conditions: set " +
                        "conditionOnSampleCount, conditionOnExtantCount, conditionOnSampling and conditionOnRhoSampling " +
                        "to false.");
            }
            if (rhoProbability.get() == null || !(rhoProbability.get().get() > 0)) {
                throw new IllegalArgumentException(name + " requires rho > 0.");
            }
            if (taxonInput.get() != null) {
                throw new IllegalArgumentException(name + " is not available with the taxon input.");
            }
        }

        if (!originSpecified && !conditionOnRootInput.get() && !originIntegrated) {
            throw new IllegalArgumentException("Specify one of (origin, expectedN) inputs, set conditionOnRoot input to \"true\", " +
                    "or set conditionOnExtantCount to \"true\" (or conditionOnSampleCount and conditionOnRhoSampling) " +
                    "to integrate the origin out");
        }

        if (extantCount) {
            if (conditionOnSampleCountInput.get()) {
                throw new IllegalArgumentException("conditionOnExtantCount and conditionOnSampleCount cannot both be true.");
            }
            if (conditionOnSamplingInput.get() || conditionOnRhoSamplingInput.get()) {
                throw new IllegalArgumentException("conditionOnExtantCount replaces conditionOnSampling and " +
                        "conditionOnRhoSampling: set both to false (with conditionOnRoot, a sample on each side of " +
                        "the root is part of the conditioning).");
            }
            if (rhoProbability.get() == null || !(rhoProbability.get().get() > 0)) {
                throw new IllegalArgumentException("conditionOnExtantCount requires rho > 0.");
            }
            if (taxonInput.get() != null) {
                throw new IllegalArgumentException("conditionOnExtantCount is not available with the taxon input.");
            }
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

        if (originIntegrated && !extantCount && !fossilAges && !fossilCount) {
            if (!conditionOnRhoSamplingInput.get() || conditionOnSamplingInput.get()) {
                throw new IllegalArgumentException("conditionOnSampleCount without origin or conditionOnRoot integrates the " +
                        "origin out and conditions on at least one sample at the present: set conditionOnRhoSampling " +
                        "to true and conditionOnSampling to false.");
            }
            if (rhoProbability.get() == null) {
                throw new IllegalArgumentException("conditionOnSampleCount without origin or conditionOnRoot requires rho > 0.");
            }
            if (taxonInput.get() != null) {
                throw new IllegalArgumentException("conditionOnSampleCount is not available with the taxon input.");
            }
        } else if (conditionOnSampleCountInput.get() && !(conditionOnRootInput.get() && conditionOnSamplingInput.get())) {
            throw new IllegalArgumentException("conditionOnSampleCount requires conditionOnRoot and conditionOnSampling " +
                    "to be true (conditioning on an extant sample on each side as well is not implemented), or no " +
                    "origin, no conditionOnRoot and conditionOnRhoSampling (the origin integrated out).");
        }

        if (conditionOnRootInput.get() && !conditionOnRhoSamplingInput.get() && !conditionOnSamplingInput.get() && !extantCount
                && !fossilAges && !fossilCount) {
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
        if (removalProbability.get() != null && removalProbability.get().get() < 1.0 || isSAAnalysis) {
        	// this is a sampled ancestor analysis
        	// check that there are no invalid operators in this analysis
        	List<Operator> operators = getOperators(this);
        	if (operators != null) {
        		for (Operator op : operators) {
        			boolean isOK = true;
        			if (op.getClass().isAssignableFrom(TipDatesRandomWalker.class) || 
                            (op.getClass().isAssignableFrom(SubtreeSlide.class) && ((SubtreeSlide)op).treeInput.get() == treeInput.get()) ||
                            (op.getClass().isAssignableFrom(WilsonBalding.class) && ((WilsonBalding)op).treeInput.get() == treeInput.get()) ||
                            (op.getClass().isAssignableFrom(Uniform.class) && ((Uniform)op).treeInput.get() == treeInput.get()) ||
                            (op.getClass().isAssignableFrom(Exchange.class) && ((Exchange)op).treeInput.get() == treeInput.get())) {

                                isOK = false;

        			} else if (op.getClass().isAssignableFrom(ScaleOperator.class)) {
        				// scale operators on Trees sho/home/rbou019/workspace/sampled-ancestors/dist/SA.v2.1.0.zipuld be replaced with SAScaleOperator
        				for (StateNode o : op.listStateNodes()) {
        					if (o == treeInput.get()) {
        						isOK = false;
        					}
        				}
        			}        		 	
        			if (!isOK) {
        				Log.err.println("ERROR: " + op.getClass().getSimpleName() + 
        						" is not a valid operator for a sampled ancestor analysis.\n" + 
        						"Either remove the operator (id=" + op.getID() + ") or fix the " +
        					    "removal probability to 1.0 so this is not a sampled ancestor " +
        					    "analysis any more. The current analysis is not valid.");
        			}
        		}
        	}
        }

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

	private double p0s(double t, double c1, double c2) {
        double p0 = (lambda + mu + psi - c1 * ((1 + c2) - Math.exp(-c1 * t) * (1 - c2)) / ((1 + c2) + Math.exp(-c1 * t) * (1 - c2))) / (2 * lambda);
        return r + (1 - r) * p0;
    }

    protected double log_p0s(double t, double c1, double c2) {
        double p0 = (lambda + mu + psi - c1 * ((1 + c2) - Math.exp(-c1 * t) * (1 - c2)) / ((1 + c2) + Math.exp(-c1 * t) * (1 - c2))) / (2 * lambda);
        return Math.log(r + (1 - r) * p0);
    }

    protected double oneMinusP0(double t, double c1, double c2) {
        return 1 - (lambda + mu + psi - c1 * ((1 + c2) - Math.exp(-c1 * t) * (1 - c2)) / ((1 + c2) + Math.exp(-c1 * t) * (1 - c2))) / (2 * lambda);
    }

    protected double log_oneMinusP0(double t, double c1, double c2) {
        return Math.log(1 - (lambda + mu + psi - c1 * ((1 + c2) - Math.exp(-c1 * t) * (1 - c2)) / ((1 + c2) + Math.exp(-c1 * t) * (1 - c2))) / (2 * lambda));
    }

    protected double oneMinusP0Hat(double t, double c1, double c2) {
        return rho*(lambda-mu)/(lambda*rho + (lambda*(1-rho) - mu)* Math.exp((mu-lambda) * t)) ;
    }

    protected double log_oneMinusP0Hat(double t, double c1, double c2) {
        return Math.log(rho) + Math.log(lambda-mu)- Math.log(lambda*rho + (lambda*(1-rho) - mu)* Math.exp((mu-lambda) * t)) ;
    }

    protected double pS(double t) {
        return psi*Math.exp((lambda - mu - psi*r) * t);
    }

    // cache of log Z_n(x1): it depends on the parameters, the root age and n, not on the topology
    private final double[] normaliserKey = new double[7];
    private double normaliserValue = Double.NaN;

    /**
     * log of the probability that the process started by a bifurcation at x1 leaves exactly n samples
     * with at least one on each side (SampleCountNormaliser).
     */
    protected double logSampleCountNormaliser(int n, double x1) {
        double[] key = {n, lambda, mu, psi, rho, r, x1};
        if (!Double.isNaN(normaliserValue) && java.util.Arrays.equals(key, normaliserKey)) {
            return normaliserValue;
        }
        normaliserValue = SampleCountNormaliser.logZ(n, lambda, mu, psi, rho, r, x1);
        System.arraycopy(key, 0, normaliserKey, 0, key.length);
        return normaliserValue;
    }

    // cache of log Z_n with the origin integrated out: it depends on the parameters and n only
    private final double[] extantNormaliserKey = new double[6];
    private double extantNormaliserValue = Double.NaN;

    /**
     * log of the integral over the origin T > 0 of the probability that the process leaves exactly n
     * samples with at least one at the present (ExtantSampleCountNormaliser).
     */
    protected double logExtantSampleCountNormaliser(int n) {
        double[] key = {n, lambda, mu, psi, rho, r};
        if (!Double.isNaN(extantNormaliserValue) && java.util.Arrays.equals(key, extantNormaliserKey)) {
            return extantNormaliserValue;
        }
        extantNormaliserValue = ExtantSampleCountNormaliser.logZ(n, lambda, mu, psi, rho, r);
        System.arraycopy(key, 0, extantNormaliserKey, 0, key.length);
        return extantNormaliserValue;
    }

    /**
     * log of the integral over the origin of g(T) = 1/q(T) above h:
     * &#8747;_h^&#8734; dT / q(T) = 1 / (c1 (1 + c2) ((1 - c2) + (1 + c2) e^(c1 h)))
     * (PhyloLean: integral_bdsG_Ioi).
     */
    protected double log_qTail(double h, double c1, double c2) {
        return -Math.log(c1) - Math.log(1 + c2) - c1 * h - Math.log((1 + c2) + (1 - c2) * Math.exp(-c1 * h));
    }

    protected double q(double t, double c1, double c2) {
        return Math.exp(c1 * t) * (1 + c2) * (1 + c2) + Math.exp(-c1 * t) * (1 - c2) * (1 - c2) + 2 * (1 - c2 * c2);
    }

    protected double log_q(double t, double c1, double c2) {
        return Math.log(Math.exp(c1 * t) * (1 + c2) * (1 + c2) + Math.exp(-c1 * t) * (1 - c2) * (1 - c2) + 2 * (1 - c2 * c2));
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
        int m = 0;
        if (extantCount) {
            m = extantSampleCount(tree);
            if (rho == 0 || m == 0) {
                return Double.NEGATIVE_INFINITY;
            }
        }
        if (fossilCount) {
            // the origin integrated out, and the density divided by its integral over the trees with the same
            // numbers of extant samples and fossils, their ages included: m! k! Z_{k,m}
            m = extantSampleCount(tree);
            if (m == 0) {
                return Double.NEGATIVE_INFINITY;
            }
            int k = fossilAgesOf(tree).length;
            if (conditionOnRootInput.get() && tree.getRoot().isFake()) {
                return Double.NEGATIVE_INFINITY;
            }
            double age = originIntegrated ? Double.POSITIVE_INFINITY : conditionOnRootInput.get() ? x1 : x0;
            double logZ = logFossilCountNormaliser(k, m, age);
            if (!Double.isFinite(logZ)) {
                return Double.NEGATIVE_INFINITY;
            }
            // integrated: m! k! Z_{k,m}; given the origin: m! k! P_T(k, m); given the root age: m! k! lambda Z_{k,m}(R)
            double base = originIntegrated ? log_qTail(x1, c1, c2)
                    : conditionOnRootInput.get() ? -Math.log(q(x1, c1, c2)) - Math.log(lambda) : -Math.log(q(x0, c1, c2));
            logP = base - logZ - logFactorial(m) - logFactorial(k);
        } else if (fossilAges) {
            // the origin integrated out, and the density divided by its integral over the trees with the same
            // samples: the same extant count and the same fossil ages
            m = extantSampleCount(tree);
            if (m == 0) {
                return Double.NEGATIVE_INFINITY;
            }
            if (conditionOnRootInput.get() && tree.getRoot().isFake()) {
                return Double.NEGATIVE_INFINITY;
            }
            double age = originIntegrated ? Double.POSITIVE_INFINITY : conditionOnRootInput.get() ? x1 : x0;
            double logZ = logFossilAgesNormaliser(m, fossilAgesOf(tree), age);
            if (!Double.isFinite(logZ)) {
                return Double.NEGATIVE_INFINITY;
            }
            double base = originIntegrated ? log_qTail(x1, c1, c2)
                    : conditionOnRootInput.get() ? -Math.log(q(x1, c1, c2)) : -Math.log(q(x0, c1, c2));
            logP = base - logZ;
        } else if (originIntegrated && extantCount) {
            // the origin integrated out: g(x0) becomes its integral above the root age, and the density
            // is divided by Z_m = integral over the origin of P(m extant samples)
            logP = log_qTail(x1, c1, c2) - ExtantCountNormaliser.logZ(m, lambda, mu + r * psi, rho);
        } else if (originIntegrated) {
            // the origin integrated out: g(x0) becomes its integral above the root age, and the
            // density is divided by Z_n; the tree must have a sample at the present
            if (rho == 0 || !hasExtantSample(tree)) {
                return Double.NEGATIVE_INFINITY;
            }
            double logZ = logExtantSampleCountNormaliser(tree.getLeafNodeCount());
            if (!Double.isFinite(logZ)) {
                return Double.NEGATIVE_INFINITY;
            }
            logP = log_qTail(x1, c1, c2) - logZ;
        } else if (!conditionOnRootInput.get()){
            logP = -Math.log(q(x0, c1, c2));
            if (extantCount) {
                double logZ = ExtantCountNormaliser.logProbability(m, lambda, mu + r * psi, rho, x0);
                if (!Double.isFinite(logZ)) {
                    return Double.NEGATIVE_INFINITY;
                }
                logP -= logZ;
            }
        } else {
            if (tree.getRoot().isFake()){ //when conditioning on the root we assume the process
                //starts at the time of the first branching event and
                //that means that the root can not be a sampled ancestor
                return Double.NEGATIVE_INFINITY;
            } else {
                logP = -Math.log(q(x1, c1, c2));
                if (extantCount) {
                    // P(m extant samples, a sample on each side | bifurcation at x1), in place of the
                    // (1 - p0(x1))^2 of conditionOnSampling, with the same factor lambda
                    double logZ = ExtantCountNormaliser.logZRoot(m, lambda, mu, psi, rho, r, x1);
                    if (!Double.isFinite(logZ)) {
                        return Double.NEGATIVE_INFINITY;
                    }
                    logP -= Math.log(lambda) + logZ;
                }
            }
        }

        if (conditionOnSamplingInput.get() && !originIntegrated) {
            if (conditionOnRootInput.get() && conditionOnSampleCountInput.get()) {
                // P(n samples, a sample on each side | bifurcation at x1), in place of (1 - p0(x1))^2
                double logZ = logSampleCountNormaliser(tree.getLeafNodeCount(), x1);
                if (!Double.isFinite(logZ)) {
                    return Double.NEGATIVE_INFINITY;
                }
                logP -= Math.log(lambda) + logZ;
            } else if (conditionOnRootInput.get()) {
                logP -= Math.log(lambda*oneMinusP0(x1, c1, c2)* oneMinusP0(x1, c1, c2));
            } else {
                logP -= Math.log(oneMinusP0(x0, c1, c2));
            }

        }

        if (conditionOnRhoSamplingInput.get() && !originIntegrated) {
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

        logP -= logSampledSpaceConstant(tree.getLeafNodeCount());

        return logP;
    }

    /**
     * The constant that makes the conditioned densities integrate to one over the space the tree operators
     * sample: labelled unoriented trees. A tree is stored with a left and a right child at each of its n - 1
     * internal nodes, the fake nodes of sampled ancestors included, but the operators do not make its 2^(n-1)
     * stored forms equally frequent: sampling the prior alone, the topologies and the numbers of sampled
     * ancestors have the frequencies of the density on unoriented trees. So there is no factor for
     * orientations. The densities conditioned on the taxa are normalised over unoriented labelled trees as
     * they stand; the density given the number of samples is divided by n!, the number of labellings (which
     * labels are extant, and their order). The density with no count conditioning is left unchanged.
     */
    protected double logSampledSpaceConstant(int n) {
        if (conditionOnSampleCountInput.get()) {
            return logFactorial(n);
        }
        return 0;
    }

    // cache of log Z_{k,m}: it depends on the parameters, k and m, not on the tree otherwise
    private final double[] fossilCountKey = new double[8];
    private double fossilCountValue = Double.NaN;

    /** log Z_{k,m}, the normaliser given k fossils and m extant samples (FossilCountNormaliser). */
    protected double logFossilCountNormaliser(int k, int m, double age) {
        double[] key = {k, m, lambda, mu, psi, rho, r, age};
        if (!Double.isNaN(fossilCountValue) && java.util.Arrays.equals(key, fossilCountKey)) {
            return fossilCountValue;
        }
        fossilCountValue = Double.isInfinite(age) ? FossilCountNormaliser.logZ(k, m, lambda, mu, psi, rho, r)
                : conditionOnRootInput.get() ? FossilCountNormaliser.logZRoot(k, m, lambda, mu, psi, rho, r, age)
                : FossilCountNormaliser.logZOrigin(k, m, lambda, mu, psi, rho, r, age);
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

    /** The ages of the leaves (tips and sampled ancestors) above the present, sorted. */
    private double[] fossilAgesOf(Tree tree) {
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
    private int extantSampleCount(Tree tree) {
        int m = 0;
        for (int i = 0; i < tree.getNodeCount(); i++) {
            if (tree.getNode(i).isLeaf() && !tree.getNode(i).isDirectAncestor()
                    && combinedTree.getHeightOfNode(i) <= 0.000000000005) {
                m++;
            }
        }
        return m;
    }

    /** A leaf that is not a sampled ancestor, at the present (the threshold of the tip terms below). */
    private boolean hasExtantSample(Tree tree) {
        return extantSampleCount(tree) > 0;
    }

    @Override
    protected boolean requiresRecalculation() {
        return true;
    }

}


package sa.evolution.speciation;

import sa.evolution.tree.TreeWOffset;
import sa.util.ZeroBranchSATreeParser;

import org.junit.jupiter.api.Test;

import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import beast.base.evolution.tree.Tree;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * @author Alexei Drummond
 */
public class SABirthDeathModelTest {

	@Test
	public void testLikelihoodCalculationSimple() throws Exception {

		Tree tree = new ZeroBranchSATreeParser("((3 : 1.5, 4 : 0.5) : 1 , (1 : 2, 2 : 1) : 3);", false, true, 0);

		SABirthDeathModel sabdm = new SABirthDeathModel();
		sabdm.setInputValue("tree", tree);
		sabdm.setInputValue("origin", new RealScalarParam<>(10.0, PositiveReal.INSTANCE));
		sabdm.setInputValue("removalProbability", new RealScalarParam<>(1.0, UnitInterval.INSTANCE));
		sabdm.setInputValue("conditionOnSampling", true);

		sabdm.setInputValue("birthRate", new RealScalarParam<>(2.25, PositiveReal.INSTANCE));
		sabdm.setInputValue("deathRate", new RealScalarParam<>(1.05, NonNegativeReal.INSTANCE));
		sabdm.setInputValue("samplingRate", new RealScalarParam<>(0.45, NonNegativeReal.INSTANCE));

		sabdm.initAndValidate();

		// the value calculated in beast on 23 May 2017, over the 4! ways of naming the samples
		assertEquals(-25.6651 - logFactorial(4), sabdm.calculateLogP(), 1e-4);


		TreeWOffset treewoffset = new TreeWOffset();
		treewoffset.setInputValue("tree", tree);
		treewoffset.initAndValidate();

		sabdm = new SABirthDeathModel();
		sabdm.setInputValue("treeWOffset", treewoffset);
		sabdm.setInputValue("origin", new RealScalarParam<>(10.0, PositiveReal.INSTANCE));
		sabdm.setInputValue("removalProbability", new RealScalarParam<>(1.0, UnitInterval.INSTANCE));
		sabdm.setInputValue("conditionOnSampling", true);

		sabdm.setInputValue("birthRate", new RealScalarParam<>(2.25, PositiveReal.INSTANCE));
		sabdm.setInputValue("deathRate", new RealScalarParam<>(1.05, NonNegativeReal.INSTANCE));
		sabdm.setInputValue("samplingRate", new RealScalarParam<>(0.45, NonNegativeReal.INSTANCE));

		sabdm.initAndValidate();

		// the value calculated in beast on 23 May 2017, over the 4! ways of naming the samples
		assertEquals(-25.6651 - logFactorial(4), sabdm.calculateLogP(), 1e-4);
	}

	@Test
	public void testLikelihoodCalculation1() throws Exception {
		ZeroBranchSATreeParser tree = new ZeroBranchSATreeParser("((1:1.0)2:1.0)3:0.0", true, false, 1);

		SABirthDeathModel sabd = new SABirthDeathModel();
		sabd.setInputValue("tree", tree);
		sabd.setInputValue("origin", new RealScalarParam<>(10.0, PositiveReal.INSTANCE));
		sabd.setInputValue("birthRate", new RealScalarParam<>(2.0, PositiveReal.INSTANCE));
		sabd.setInputValue("deathRate", new RealScalarParam<>(0.99, NonNegativeReal.INSTANCE));
		sabd.setInputValue("samplingRate", new RealScalarParam<>(0.5, NonNegativeReal.INSTANCE));
		sabd.setInputValue("removalProbability", new RealScalarParam<>(0.9, UnitInterval.INSTANCE));
		sabd.initAndValidate();

		// the values calculated with Mathematica, over the 3! ways of naming the samples
		assertEquals(-25.3707 - logFactorial(3), sabd.calculateLogP(), 1e-5); // likelihood conditioning only on parameters and origin time

		sabd.setInputValue("conditionOnSampling", true);
		sabd.initAndValidate();
		// the values calculated with Mathematica, over the 3! ways of naming the samples
		assertEquals(-24.92987 - logFactorial(3), sabd.calculateLogP(), 1e-5); // likelihood conditioning on at least one sampled individual

		TreeWOffset treewoffset = new TreeWOffset();
		treewoffset.setInputValue("tree", tree);
		treewoffset.initAndValidate();

		sabd = new SABirthDeathModel();
		sabd.setInputValue("treeWOffset", treewoffset);
		sabd.setInputValue("origin", new RealScalarParam<>(10.0, PositiveReal.INSTANCE));
		sabd.setInputValue("birthRate", new RealScalarParam<>(2.0, PositiveReal.INSTANCE));
		sabd.setInputValue("deathRate", new RealScalarParam<>(0.99, NonNegativeReal.INSTANCE));
		sabd.setInputValue("samplingRate", new RealScalarParam<>(0.5, NonNegativeReal.INSTANCE));
		sabd.setInputValue("removalProbability", new RealScalarParam<>(0.9, UnitInterval.INSTANCE));
		sabd.setInputValue("conditionOnSampling", true);
		sabd.initAndValidate();

		// the values calculated with Mathematica, over the 3! ways of naming the samples
		assertEquals(-24.92987 - logFactorial(3), sabd.calculateLogP(), 1e-5); // likelihood conditioning on at least one sampled individual

	}


	@Test
	public void testLikelihoodCalculation2() throws Exception {
		Tree tree = new ZeroBranchSATreeParser("((1:1.5,2:0.5):0.5)3:0.0", true, false, 1);

		SABirthDeathModel sabd = new SABirthDeathModel();
		sabd.setInputValue("tree", tree);
		sabd.setInputValue("origin", new RealScalarParam<>(10.0, PositiveReal.INSTANCE));
		sabd.setInputValue("birthRate", new RealScalarParam<>(2.0, PositiveReal.INSTANCE));
		sabd.setInputValue("deathRate", new RealScalarParam<>(0.99, NonNegativeReal.INSTANCE));
		sabd.setInputValue("samplingRate", new RealScalarParam<>(0.5, NonNegativeReal.INSTANCE));
		sabd.setInputValue("removalProbability", new RealScalarParam<>(0.9, UnitInterval.INSTANCE));
		sabd.setInputValue("conditionOnSampling", true);
		sabd.initAndValidate();

		// the value calculated with Mathematica, over the 3! ways of naming the samples
		assertEquals(-22.08332 - logFactorial(3), sabd.calculateLogP(), 1e-5); // likelihood conditioning on at least one sampled individual

		TreeWOffset treewoffset = new TreeWOffset();
		treewoffset.setInputValue("tree", tree);
		treewoffset.initAndValidate();

		sabd = new SABirthDeathModel();
		sabd.setInputValue("treeWOffset", treewoffset);
		sabd.setInputValue("origin", new RealScalarParam<>(10.0, PositiveReal.INSTANCE));
		sabd.setInputValue("birthRate", new RealScalarParam<>(2.0, PositiveReal.INSTANCE));
		sabd.setInputValue("deathRate", new RealScalarParam<>(0.99, NonNegativeReal.INSTANCE));
		sabd.setInputValue("samplingRate", new RealScalarParam<>(0.5, NonNegativeReal.INSTANCE));
		sabd.setInputValue("removalProbability", new RealScalarParam<>(0.9, UnitInterval.INSTANCE));
		sabd.setInputValue("conditionOnSampling", true);
		sabd.initAndValidate();

		// the value calculated with Mathematica, over the 3! ways of naming the samples
		assertEquals(-22.08332 - logFactorial(3), sabd.calculateLogP(), 1e-5); // likelihood conditioning on at least one sampled individual

	}

	private static double logFactorial(int n) {
		double s = 0;
		for (int i = 2; i <= n; i++) {
			s += Math.log(i);
		}
		return s;
	}

	/**
	 * The density is that of the tree on named taxa. The values are the densities of the tree and its sampling
	 * ages jointly, given a sample, from phylolean's reference programs, which are proved to compute the law of
	 * the process with the names assigned uniformly at random (CODEPhylo/phylolean#103).
	 */
	@Test
	public void testLabelledDensityAgainstReference() throws Exception {
		// newick, lambda, mu, psi, rho, origin (or 0: given the root age), log density of the tree given the
		// taxa and ages, log density of the taxa
		Object[][] cases = {
				{"((A:1.0,B:0.4):0.5,C:1.5);", 1.5, 0.5, 0.4, 0.7, 2.5, -3.4517000362829897, -5.913017018047985},
				{"((A:1.0,B:0.4):0.5,C:1.5);", 1.5, 0.5, 0.4, 0.7, 0.0, -2.2395097803067356, -5.582293502848219},
				{"((A:1.0,B:0.4):0.5,C:1.5);", 0.8, 1.1, 0.6, 1.0, 2.5, -3.9578913641903997, -5.904590715062189},
				{"((A:0.6,B:0.0):0.9,C:1.5);", 1.5, 0.5, 0.4, 0.7, 2.5, -2.5821754480012435, -5.913017018047985},
				{"((A:0.6,B:0.0):0.9,C:1.5);", 0.8, 1.1, 0.6, 1.0, 0.0, -1.2382320093052472, -4.810526861292272},
				{"(((A:0.5,B:0.3):0.4,C:0.9):0.6,D:0.7);", 1.0, 0.7, 0.3, 0.5, 2.5, -3.988375843932173, -6.398876947211618},
				{"(((A:0.3,B:0.3):0.4,C:0.0):0.5,(D:0.5,E:0.0):0.2);", 1.5, 0.5, 0.4, 0.7, 2.5, -3.6346254323372795, -9.09026180146823},
				{"(((A:0.3,B:0.3):0.4,C:0.0):0.5,(D:0.5,E:0.0):0.2);", 0.5, 1.5, 0.8, 0.2, 0.0, -3.3568015514396174, -7.804487946173539}};
		for (Object[] c : cases) {
			SABirthDeathModel sabd = new SABirthDeathModel();
			sabd.setInputValue("tree", new beast.base.evolution.tree.TreeParser((String) c[0], false));
			sabd.setInputValue("birthRate", new RealScalarParam<>((double) c[1], PositiveReal.INSTANCE));
			sabd.setInputValue("deathRate", new RealScalarParam<>((double) c[2], NonNegativeReal.INSTANCE));
			sabd.setInputValue("samplingRate", new RealScalarParam<>((double) c[3], NonNegativeReal.INSTANCE));
			sabd.setInputValue("removalProbability", new RealScalarParam<>(0.0, UnitInterval.INSTANCE));
			sabd.setInputValue("rho", new RealScalarParam<>((double) c[4], UnitInterval.INSTANCE));
			sabd.setInputValue("conditionOnSampling", true);
			if ((double) c[5] > 0) {
				sabd.setInputValue("origin", new RealScalarParam<>((double) c[5], PositiveReal.INSTANCE));
			} else {
				sabd.setInputValue("conditionOnRoot", true);
			}
			sabd.initAndValidate();
			assertEquals((double) c[6] + (double) c[7], sabd.calculateLogP(), 1e-10);
		}
	}
}

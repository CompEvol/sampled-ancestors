package sa.evolution.speciation;

import sa.util.ZeroBranchSATreeParser;

import org.junit.jupiter.api.Test;

import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import beast.base.evolution.tree.Tree;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * The probability of a sample at the present, used by conditionOnRhoSampling.
 */
public class ExtantSampleProbabilityTest {

	private static SABirthDeathModel model(double lambda, double mu, double psi, double rho, double r) throws Exception {
		Tree tree = new ZeroBranchSATreeParser("((1:1.5,2:0.5):0.5)3:0.0", true, false, 1);
		SABirthDeathModel sabd = new SABirthDeathModel();
		sabd.setInputValue("tree", tree);
		sabd.setInputValue("origin", new RealScalarParam<>(10.0, PositiveReal.INSTANCE));
		sabd.setInputValue("birthRate", new RealScalarParam<>(lambda, PositiveReal.INSTANCE));
		sabd.setInputValue("deathRate", new RealScalarParam<>(mu, NonNegativeReal.INSTANCE));
		sabd.setInputValue("samplingRate", new RealScalarParam<>(psi, NonNegativeReal.INSTANCE));
		sabd.setInputValue("removalProbability", new RealScalarParam<>(r, UnitInterval.INSTANCE));
		sabd.setInputValue("rho", new RealScalarParam<>(rho, UnitInterval.INSTANCE));
		sabd.initAndValidate();
		sabd.updateParameters();
		return sabd;
	}

	/**
	 * The probability of a sample at the present has the death rate mu + r psi. The values are from 200,000
	 * simulations of the process each (CompEvol/sampled-ancestors#32), given with three standard errors.
	 */
	@Test
	public void testExtantSampleProbabilityWithRemoval() throws Exception {
		double[][] cases = {
				// lambda, mu, psi, rho, r, t, closed form, simulated, standard error
				{1.5, 0.5, 1.0, 0.5, 0.5, 2.0, 0.379922, 0.379819, 0.000991},
				{1.0, 0.3, 2.0, 0.8, 1.0, 1.5, 0.074497, 0.073755, 0.000544},
				{2.0, 1.0, 0.5, 0.3, 0.25, 1.0, 0.367319, 0.366357, 0.000821},
				{1.2, 0.2, 1.5, 0.6, 0.9, 3.0, 0.089832, 0.089648, 0.000588}};
		for (double[] c : cases) {
			SABirthDeathModel sabd = model(c[0], c[1], c[2], c[3], c[4]);
			double p = sabd.oneMinusP0Hat(c[5], sabd.c1, sabd.c2);
			assertEquals(c[6], p, 1e-6);
			assertEquals(c[7], p, 3 * c[8]);
			assertEquals(Math.log(p), sabd.log_oneMinusP0Hat(c[5], sabd.c1, sabd.c2), 1e-14);
		}
	}

	/** With no removal the sampling rate does not enter, and the value is the one there was. */
	@Test
	public void testExtantSampleProbabilityWithoutRemoval() throws Exception {
		double lambda = 1.5, mu = 0.5, rho = 0.5, t = 2.0;
		SABirthDeathModel sabd = model(lambda, mu, 1.0, rho, 0.0);
		double old = rho * (lambda - mu) / (lambda * rho + (lambda * (1 - rho) - mu) * Math.exp((mu - lambda) * t));
		assertEquals(old, sabd.oneMinusP0Hat(t, sabd.c1, sabd.c2), 1e-15);
	}

	/** At lambda = mu + r psi the value is the limit rho / (1 + lambda rho t), where it was not a number. */
	@Test
	public void testExtantSampleProbabilityCritical() throws Exception {
		double lambda = 1.5, psi = 1.0, r = 0.5, rho = 0.5, t = 2.0;
		double limit = rho / (1 + lambda * rho * t);
		assertEquals(limit, model(lambda, lambda - r * psi, psi, rho, r).oneMinusP0Hat(t, 0, 0), 1e-15);
		assertEquals(limit, model(lambda, lambda - r * psi - 1e-10, psi, rho, r).oneMinusP0Hat(t, 0, 0), 1e-9);
		assertEquals(limit, model(lambda, lambda - r * psi + 1e-6, psi, rho, r).oneMinusP0Hat(t, 0, 0), 1e-6);
	}
}

package sa.evolution.speciation;

import org.junit.jupiter.api.Test;

import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * The density with no sampling through time at the death rate equal to the birth rate, where c1 = 0.
 */
public class CriticalRatesTest {

	private static SABirthDeathModel extant(String newick, double lambda, double mu, double rho, double origin) throws Exception {
		SABirthDeathModel sabd = new SABirthDeathModel();
		sabd.setInputValue("tree", new beast.base.evolution.tree.TreeParser(newick, false));
		sabd.setInputValue("birthRate", new RealScalarParam<>(lambda, PositiveReal.INSTANCE));
		sabd.setInputValue("deathRate", new RealScalarParam<>(mu, NonNegativeReal.INSTANCE));
		sabd.setInputValue("samplingRate", new RealScalarParam<>(0.0, NonNegativeReal.INSTANCE));
		sabd.setInputValue("removalProbability", new RealScalarParam<>(0.0, UnitInterval.INSTANCE));
		sabd.setInputValue("rho", new RealScalarParam<>(rho, UnitInterval.INSTANCE));
		sabd.setInputValue("conditionOnSampling", true);
		if (origin > 0) {
			sabd.setInputValue("origin", new RealScalarParam<>(origin, PositiveReal.INSTANCE));
		} else {
			sabd.setInputValue("conditionOnRoot", true);
		}
		sabd.initAndValidate();
		return sabd;
	}

	/**
	 * With no sampling through time and the death rate equal to the birth rate, c1 = 0 and c2 is infinite: the
	 * density was not a number. The values are the densities of the tree and the number of taxa jointly, given a
	 * sample, from phylolean's reference programs (CODEPhylo/phylolean#103). They are compared through the
	 * difference from the value on the same tree at the rates 2, 0.5 and rho = 0.5, which does not depend on a
	 * constant in the number of taxa.
	 */
	@Test
	public void testDeathRateEqualToBirthRate() throws Exception {
		// newick, lambda = mu, rho, origin (or 0: given the root age), log density at those rates, and at the
		// rates 2, 0.5 and rho = 0.5
		Object[][] cases = {
				{"((A:1.0,B:1.0):0.5,C:1.5);", 1.5, 1.0, 0.0, -2.158003864182938 - 2.031887592248664, -1.8364844358643972 - 3.2613740963064703},
				{"((A:1.0,B:1.0):0.5,C:1.5);", 1.5, 1.0, 2.25, -3.2654039573532687 - 1.9949289107797465, -2.7442953060160935 - 3.0900624655050777},
				{"((A:1.0,B:1.0):0.5,C:1.5);", 1.0, 0.5, 0.0, -1.7553918250571803 - 1.2733822556981034, -1.8364844358643972 - 3.2613740963064703},
				{"((A:1.0,B:1.0):0.5,C:1.5);", 1.0, 0.5, 2.25, -2.449943727875236 - 2.025749335816374, -2.7442953060160935 - 3.0900624655050777},
				{"((A:0.3,B:0.3):0.9,(C:0.7,D:0.7):0.5);", 1.0, 0.5, 0.0, -2.5015935020836513 - 1.8030534758468142, -2.431127682326592 - 2.369465535355475},
				{"(((A:0.2,B:0.2):0.3,C:0.5):0.6,(D:0.4,E:0.4):0.7);", 1.5, 1.0, 1.6500000000000001, -3.5687128994187614 - 2.6030108110011625, -3.2772499801258506 - 2.6273031131486357},
				{"(A:0.8,B:0.8);", 1.0, 0.5, 1.2000000000000002, -0.3852624007906449 - 1.450832882257462, -0.40953905002794266 - 1.734038912011793}};
		for (Object[] c : cases) {
			String newick = (String) c[0];
			double rate = (double) c[1], rho = (double) c[2], origin = (double) c[3];
			double expected = (double) c[4] - (double) c[5] + extant(newick, 2.0, 0.5, 0.5, origin).calculateLogP();
			assertEquals(expected, extant(newick, rate, rate, rho, origin).calculateLogP(), 1e-10);
			// and it is the limit of the values beside it
			assertEquals(expected, extant(newick, rate, rate + 1e-9, rho, origin).calculateLogP(), 1e-7);
			assertEquals(expected, extant(newick, rate + 1e-9, rate, rho, origin).calculateLogP(), 1e-7);
		}
	}

	/** Away from that point the functions are the ones there were. */
	@Test
	public void testFunctionsUnchanged() {
		double[][] rates = {{2.25, 1.05, 0.45, 0.0}, {2.0, 0.99, 0.5, 0.3}, {0.8, 1.1, 0.6, 1.0}, {1.5, 0.5, 0.0, 0.7}};
		for (double[] v : rates) {
			double lambda = v[0], mu = v[1], psi = v[2], rho = v[3];
			double c1 = Math.sqrt((lambda - mu - psi) * (lambda - mu - psi) + 4 * lambda * psi);
			double c2 = -(lambda - mu - 2 * lambda * rho - psi) / c1;
			for (double t : new double[]{0, 0.01, 0.7, 3, 12}) {
				double q = Math.exp(c1 * t) * (1 + c2) * (1 + c2) + Math.exp(-c1 * t) * (1 - c2) * (1 - c2) + 2 * (1 - c2 * c2);
				double p0 = (lambda + mu + psi - c1 * ((1 + c2) - Math.exp(-c1 * t) * (1 - c2))
						/ ((1 + c2) + Math.exp(-c1 * t) * (1 - c2))) / (2 * lambda);
				assertEquals(1, SABirthDeathModel.q(t, lambda, mu, psi, rho, c1) / q, 1e-12);
				assertEquals(p0, SABirthDeathModel.p0(t, lambda, mu, psi, rho, c1), 1e-13);
			}
		}
	}
}

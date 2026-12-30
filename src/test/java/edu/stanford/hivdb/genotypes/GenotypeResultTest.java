package edu.stanford.hivdb.genotypes;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;

/** Tests when the parent or the child of the closest genotype is reported */
public class GenotypeResultTest {

	private static final TestVirus virus = TestVirus.getInstance();
	// CRF01_AE is a recombinant of A1
	private static final String PARENT = "A1";
	private static final String CHILD = "X01";

	/** A match with a given distance; isClose tells if this is below the limit of the genotype */
	private static BoundGenotype<TestVirus> match(String genotype, double distance, boolean isClose) {
		return new BoundGenotype<>(
			virus.getGenotypeReferences().get(0), "ACGT", 2253, 2256, List.of(), virus
		) {
			@Override
			public Genotype<TestVirus> getGenotype() { return virus.getGenotype(genotype); }

			@Override
			public Double getDistance() { return distance; }

			@Override
			public Boolean checkDistance() { return isClose; }
		};
	}

	@SafeVarargs
	private static void assertBestMatch(int index, BoundGenotype<TestVirus>... matches) {
		assertSame(matches[index], new GenotypeResult<>(Arrays.asList(matches)).getBestMatch());
	}

	@Test
	public void testNoMatch() {
		GenotypeResult<TestVirus> result = new GenotypeResult<>(new ArrayList<>());
		assertNull(result.getFirstMatch());
		assertNull(result.getBestMatch());
		assertEquals(List.of(), result.getAllMatches());
	}

	@Test
	public void testFirstMatchIsClose() {
		assertBestMatch(0, match(CHILD, 0.04, true), match(PARENT, 0.041, true));
	}

	@Test
	public void testNoRelatedGenotype() {
		assertBestMatch(0, match(CHILD, 0.08, false), match("B", 0.081, true));
	}

	@Test
	public void testParent() {
		assertBestMatch(1, match(CHILD, 0.08, false), match(PARENT, 0.089, true));
		assertBestMatch(2, match(CHILD, 0.08, false), match("B", 0.081, true), match(PARENT, 0.082, true));
	}

	@Test
	public void testChild() {
		assertBestMatch(1, match(PARENT, 0.08, false), match(CHILD, 0.089, true));
	}

	@Test
	public void testFallbackIsTooFar() {
		// the limit of the test virus is 0.01 more than the first match
		assertBestMatch(0, match(CHILD, 0.08, false), match(PARENT, 0.091, true));
		assertBestMatch(0, match(PARENT, 0.08, false), match(CHILD, 0.091, true));
	}

	@Test
	public void testParentAndChild() {
		BoundGenotype<TestVirus> first = match("B", 0.08, false);
		BoundGenotype<TestVirus> closeParent = match(PARENT, 0.085, true);
		BoundGenotype<TestVirus> closeChild = match(CHILD, 0.083, true);
		// both are below their limits: the one with the smaller distance
		assertSame(closeChild, first.useOrFallbackTo(closeParent, closeChild));
		assertSame(closeParent, first.useOrFallbackTo(closeParent, match(CHILD, 0.086, true)));
		// only the parent is below its limit
		assertSame(closeParent, first.useOrFallbackTo(closeParent, match(CHILD, 0.083, false)));
		// only the child is below its limit
		assertSame(closeChild, first.useOrFallbackTo(match(PARENT, 0.085, false), closeChild));
	}

	@Test
	public void testDisplayParentsOfDistantRecombinant() {
		assertEquals("CRF01_AE", match(CHILD, 0.04, true).getDisplayWithoutDistance());
		assertEquals("A1", match(CHILD, 0.08, false).getDisplayWithoutDistance());
	}

	@Test
	public void testSequenceWithoutNAs() {
		BoundGenotype<TestVirus> match = new BoundGenotype<>(
			virus.getGenotypeReferences().get(0), "NNNN", 2253, 2256, List.of(), virus);
		assertEquals(1., match.getDistance(), 0);
	}

}

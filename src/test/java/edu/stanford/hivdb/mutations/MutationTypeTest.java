package edu.stanford.hivdb.mutations;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;

public class MutationTypeTest {

	private static final TestVirus virus = TestVirus.getInstance();

	@Test
	public void testLoadWithoutOther() {
		Exception exc = assertThrows(
			IllegalStateException.class,
			() -> MutationType.loadJson("[{\"name\": \"Major\", \"ordinal\": 0}]", virus));
		assertEquals("Required but lack of \"Other\" mutation type.", exc.getMessage());
	}

	@Test
	public void testFullName() {
		assertEquals("PR Other", virus.getMutationType("Other").getFullName(virus.getDrugClass("PI")));
		assertEquals("PI Major", virus.getMutationType("Major").getFullName(virus.getDrugClass("PI")));
		assertEquals("NRTI", virus.getMutationType("NRTI").getFullName(virus.getDrugClass("NRTI")));
	}

	@Test
	public void testIsOther() {
		assertTrue(virus.getMutationType("Other").isOther());
		assertFalse(virus.getMutationType("Major").isOther());
		assertEquals("Major", virus.getMutationType("Major").toString());
	}

	@Test
	public void testMutationTypePair() {
		MutationTypePair<TestVirus> pair = virus.getMutationTypePairs().stream()
			.filter(p -> p.getAbstractGene().equals("RT") && p.getPosition() == 41)
			.findFirst().get();
		assertEquals(virus.getMainStrain(), pair.getStrain());
		assertEquals(new GenePosition<>(virus.getGene("HIV1RT"), 41), pair.getGenePosition());
		assertEquals(virus.getDrugClass("NRTI"), pair.getDrugClass());
		assertEquals(virus.getMutationType("NRTI"), pair.getMutationType());
		assertEquals("L", pair.getTriggeredAAs());
		assertFalse(pair.isUnusual());
		assertEquals("HIV1RT_POS41L_NRTI", pair.toString());
		assertTrue(pair.isMutationMatched(virus.parseMutationString("RT:M41L")));
		assertFalse(pair.isMutationMatched(virus.parseMutationString("RT:M41I")));
	}

}

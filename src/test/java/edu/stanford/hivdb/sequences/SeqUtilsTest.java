package edu.stanford.hivdb.sequences;

import static org.junit.Assert.assertEquals;

import org.junit.Test;

public class SeqUtilsTest {

	@Test
	public void testAmbiguousNAs() {
		assertEquals(2, SeqUtils.numRYMWKS("ACRTYN"));
		assertEquals(1, SeqUtils.numBDHVN("ACRTYN"));
		assertEquals(2. / 6, SeqUtils.calcMixtureRate("ACRTYN"), 1e-9);
	}

	@Test
	public void testReplaceCodon() {
		assertEquals("AAATTTCCC", SeqUtils.replaceCodon("AAAGGGCCC", 3, "TTT"));
	}

	@Test
	public void testTrim() {
		assertEquals("AAAGGG", SeqUtils.trimDownstreamNAs("AAAGGGCC"));
		assertEquals("AAAGGG", SeqUtils.trimDownstreamNAs("AAAGGG"));
		assertEquals("AGGGCC", SeqUtils.trimUpstreamNAs("AAAGGGCC"));
		assertEquals("AAAGGG", SeqUtils.trimUpstreamNAs("AAAGGG"));
	}

}

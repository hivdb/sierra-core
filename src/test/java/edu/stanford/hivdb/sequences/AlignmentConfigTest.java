package edu.stanford.hivdb.sequences;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;

public class AlignmentConfigTest {

	private static void assertInvalidRefRanges(String message, String refRanges) {
		Exception exc = assertThrows(
			IllegalArgumentException.class,
			() -> AlignmentConfig.loadJson(
				"{\"method\": \"PostAlign\", \"fragmentConfig\": [" +
				"{\"fragmentName\": \"PR\", \"geneName\": \"HIV1PR\", \"refRanges\": " + refRanges + "}]}",
				TestVirus.getInstance()));
		assertEquals(message, exc.getMessage());
	}

	@Test
	public void testInvalidRefRanges() {
		assertInvalidRefRanges(
			"Parameter `refRanges` contains start position < 1 (fragment PR)", "[[0, 297]]");
		assertInvalidRefRanges(
			"Parameter `refRanges` contains a range 1-2 is too short to include at least one codon (fragment PR)",
			"[[1, 2]]");
		assertInvalidRefRanges("Parameter `refRanges` is illegal (fragment PR)", "[[1]]");
	}

}

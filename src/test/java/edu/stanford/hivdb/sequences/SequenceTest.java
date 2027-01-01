package edu.stanford.hivdb.sequences;

import static org.junit.Assert.assertEquals;

import java.util.Locale;
import java.util.Random;
import java.util.TreeSet;
import java.util.stream.Collectors;

import org.junit.Test;

public class SequenceTest {

	@Test
	public void testSanitizeSequence() {
		Sequence seq = new Sequence("header", "NNNNNNACGT");
		assertEquals(6, seq.getRemovedLeadingNs());
		assertEquals(0, seq.getRemovedTrailingNs());
		assertEquals("ACGT", seq.getSequence());
	}

	/** Sequence once did this with regular expressions */
	@Test
	public void testSanitizeSequenceSameAsPattern() {
		Random random = new Random(7);
		String chars = "NNNNACGTRYMWSKBDHVn-*X. ";
		for (int i = 0; i < 2000; i ++) {
			String text = random.ints(random.nextInt(12), 0, chars.length())
				.mapToObj(idx -> chars.substring(idx, idx + 1))
				.collect(Collectors.joining());
			String upper = text.toUpperCase(Locale.ROOT);
			String noLeading = upper.replaceAll("^N+", "");
			String trimmed = noLeading.replaceAll("N+$", "");
			Sequence seq = new Sequence("header", text);
			assertEquals(text, trimmed.replaceAll("[^ACGTRYMWSKBDHVN]", ""), seq.getSequence());
			assertEquals(text, upper.length() - noLeading.length(), seq.getRemovedLeadingNs());
			assertEquals(text, noLeading.length() - trimmed.length(), seq.getRemovedTrailingNs());
			assertEquals(
				text,
				upper.replaceAll("[ACGTRYMWSKBDHVN]", "").chars().mapToObj(c -> (char) c)
					.collect(Collectors.toCollection(TreeSet::new)),
				seq.removedInvalidChars());
		}
	}

}

package edu.stanford.hivdb.viruses;

import static org.junit.Assert.assertEquals;

import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;

import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.testutils.SampleReads;
import edu.stanford.hivdb.testutils.TestVirus;

public class DefaultSequenceReadsValidatorTest {

	private static List<String> validate(SequenceReads<TestVirus> seqReads, String... genes) {
		return seqReads.getValidationResults(List.of(genes)).stream()
			.map(Object::toString)
			.collect(Collectors.toList());
	}

	@Test
	public void testCompleteGene() {
		assertEquals(List.of(), validate(new SampleReads("PR").build(), "PR"));
	}

	@Test
	public void testNoGeneFound() {
		assertEquals(
			List.of("CRITICAL: There were no RT and IN genes found, refuse to process."),
			validate(new SampleReads("PR").build(), "RT", "IN"));
	}

	@Test
	public void testStopCodons() {
		assertEquals(
			List.of("WARNING: There is one stop codon in PR: W42*."),
			validate(new SampleReads("PR").set(42, "TAG", 1000).build(), "PR"));
		assertEquals(
			List.of("WARNING: There are 2 stop codons in PR: W6*, W42*."),
			validate(
				new SampleReads("PR").set(6, "TAG", 1000).set(42, "TAG", 1000).build(),
				"PR"));
	}

	@Test
	public void testLowReadDepth() {
		assertEquals(
			List.of(
				"WARNING: 1 (1.0%) PR position with below-minimum read depth (<100) has been trimmed: 42.",
				"NOTE: One non-drug-resistance position was not sequenced or aligned: PR 42."),
			validate(new SampleReads("PR").set(42, "TGG", 99).build(), "PR"));
		assertEquals(
			List.of(
				"WARNING: 3 (3.0%) PR positions with below-minimum read depth (<100) have been trimmed: 6 and 41-42.",
				"WARNING: 3 positions were not sequenced or aligned: PR 6, 41-42. " +
				"However, none is at drug-resistance position."),
			validate(
				new SampleReads("PR").set(6, "TGG", 99).set(41, "AGA", 99).set(42, "TGG", 99).build(),
				"PR"));
	}

	@Test
	public void testMixtureRateTooHigh() {
		SampleReads reads = new SampleReads("PR");
		for (int pos = 40; pos < 50; pos ++) {
			reads.set(pos, "AAA", 500, "AAG", 500);
		}
		assertEquals(List.of(
				"SEVERE_WARNING: The nuecleotide mixture rate of this sequence at current threshold set " +
				"is too high (3.4%) and may result in sequence artifacts. " +
				"Consider choosing a higher mutation detection threshold or a lower nucleotide mixture threshold."), validate(reads.maxMixtureRate(1).build(), "PR"));
	}

}

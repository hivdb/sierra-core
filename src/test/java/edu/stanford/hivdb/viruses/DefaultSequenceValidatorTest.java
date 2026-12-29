package edu.stanford.hivdb.viruses;

import static org.junit.Assert.assertEquals;

import java.util.Collection;
import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;

import com.google.common.base.Strings;

import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.sequences.Aligner;
import edu.stanford.hivdb.sequences.Sequence;
import edu.stanford.hivdb.testutils.SampleSequence;
import edu.stanford.hivdb.testutils.TestVirus;

public class DefaultSequenceValidatorTest {

	private static final TestVirus virus = TestVirus.getInstance();
	private static final List<String> ALL_GENES = List.of("PR", "RT", "IN");

	private static AlignedSequence<TestVirus> align(Sequence seq) {
		return Aligner.getInstance(virus).align(seq);
	}

	private static List<String> validate(AlignedSequence<TestVirus> seq, Collection<String> genes) {
		return virus.validateSequence(seq, genes).stream()
			.map(Object::toString)
			.collect(Collectors.toList());
	}

	/** Replaces the codons which start at the given positions */
	private static SampleSequence sample(String gene, String codon, int... positions) {
		SampleSequence sample = new SampleSequence();
		for (int pos : positions) {
			replace(sample, gene, pos, pos, codon);
		}
		return sample;
	}

	private static void replace(SampleSequence sample, String gene, int firstAA, int lastAA, String nas) {
		sample.addSubstitutionRule(virus.getGene("HIV1" + gene), (firstAA - 1) * 3, lastAA * 3, nas);
	}

	private static List<String> validate(SampleSequence sample) {
		return validate(align(sample.getSequence()), ALL_GENES);
	}

	@Test
	public void testCompleteSequence() {
		assertEquals(List.of(), validate(new SampleSequence()));
	}

	@Test
	public void testNoGeneFound() {
		AlignedSequence<TestVirus> seq = align(new Sequence("PR", new SampleSequence().getPR()));
		assertEquals(
			List.of("CRITICAL: There were no RT and IN genes found, refuse to process."),
			validate(seq, List.of("RT", "IN")));
	}

	@Test
	public void testReverseComplement() {
		assertEquals(
			List.of("WARNING: This report was derived from the reverse complement of input sequence."),
			validate(align(new SampleSequence().getReversedCompliment()), ALL_GENES));
	}

	@Test
	public void testInvalidNAs() {
		Sequence seq = new Sequence("test", "!" + new SampleSequence().getSampleString());
		assertEquals(
			List.of("NOTE: Non-NA character(s) \"!\" were found and removed from the sequence."),
			validate(align(seq), ALL_GENES));
	}

	@Test
	public void testOneStopCodon() {
		assertEquals(
			List.of("NOTE: There is one stop codon in RT: W88*."),
			validate(sample("RT", "TAG", 88)));
	}

	@Test
	public void testManyStopCodons() {
		assertEquals(
			List.of("SEVERE_WARNING: There are 2 stop codons in RT: W71*, W88*."),
			validate(sample("RT", "TAG", 71, 88)));
	}

	@Test
	public void testOneMissingPosition() {
		assertEquals(
			List.of("NOTE: One non-drug-resistance position was not sequenced or aligned: RT 88."),
			validate(sample("RT", "NNN", 88)));
	}

	@Test
	public void testManyMissingPositions() {
		assertEquals(
			List.of(
				"WARNING: 2 positions were not sequenced or aligned: RT 86, 88. " +
				"However, none is at drug-resistance position."),
			validate(sample("RT", "NNN", 86, 88)));
	}

	@Test
	public void testOneMissingDRP() {
		assertEquals(
			List.of("NOTE: One drug-resistance position was not sequenced or aligned: RT 184."),
			validate(sample("RT", "NNN", 184)));
	}

	@Test
	public void testOneOfTheMissingPositionsIsDRP() {
		assertEquals(
			List.of(
				"WARNING: 2 positions were not sequenced or aligned: RT 88, 184. " +
				"Of them, one is at drug-resistance position: RT 184."),
			validate(sample("RT", "NNN", 88, 184)));
	}

	@Test
	public void testManyMissingDRPs() {
		assertEquals(
			List.of(
				"WARNING: 2 positions were not sequenced or aligned: RT 181, 184. " +
				"Of them, 2 are at drug-resistance positions: RT 181, 184."),
			validate(sample("RT", "NNN", 181, 184)));
	}

	@Test
	public void testMissingGene() {
		Sequence seq = new Sequence("PR", new SampleSequence().getPR());
		// the positions after the last sequenced gene are not reported
		assertEquals(List.of(), validate(align(seq), ALL_GENES));
	}

	@Test
	public void testOneFrameshift() {
		SampleSequence sample = new SampleSequence();
		replace(sample, "RT", 88, 88, "TGGA");
		assertEquals(
			List.of("WARNING: The RT gene has a frameshift: 88ins1bp_A."),
			validate(sample));
	}

	@Test
	public void testManyFrameshifts() {
		SampleSequence sample = new SampleSequence();
		replace(sample, "RT", 88, 88, "TGGA");
		replace(sample, "RT", 250, 250, "GA");
		assertEquals(List.of("SEVERE_WARNING: The RT gene has 2 frameshifts: 88ins1bp_A, 249del1bp."), validate(sample));
	}

	@Test
	public void testOneUnusualInsertion() {
		SampleSequence sample = new SampleSequence();
		replace(sample, "RT", 88, 88, "TGGCCCCCC");
		assertEquals(List.of("WARNING: The RT gene has an unusual indel: W88ins."), validate(sample));
	}

	@Test
	public void testManyUnusualIndels() {
		SampleSequence sample = new SampleSequence();
		replace(sample, "RT", 250, 250, "");
		replace(sample, "RT", 88, 88, "TGGCCCCCC");
		assertEquals(List.of("SEVERE_WARNING: The RT gene has 2 unusual indels: W88ins, D250del."), validate(sample));
	}

	@Test
	public void testUnusualIndelAndFrameshift() {
		SampleSequence sample = new SampleSequence();
		replace(sample, "RT", 250, 250, "GACA");
		replace(sample, "RT", 88, 88, "TGGCCCCCC");
		assertEquals(List.of(
				"SEVERE_WARNING: The RT gene has 2 unusual indels and/or frameshifts. " +
				"The indels include W88ins. The frameshifts include 250ins1bp_A."), validate(sample));
	}

	@Test
	public void testLongInsertion() {
		SampleSequence sample = new SampleSequence();
		replace(sample, "RT", 88, 88, "TGG" + Strings.repeat("CCC", 21));
		assertEquals(List.of(
				"CRITICAL: This sequence has critical potentially correctable errors. " +
				"It has a large sequence gap, defined as an insertion or deletion of >60 bps. " +
				"One possible cause of this error is that the input sequence was concatenated from multiple partial sequences. " +
				"Adding 'N's in place of the missing sequence will allow the sequence to be processed.",
				"WARNING: The RT gene has an unusual indel: W88ins."), validate(sample));
	}

}

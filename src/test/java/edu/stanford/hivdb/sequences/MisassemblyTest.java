package edu.stanford.hivdb.sequences;

import static org.junit.Assert.*;

import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collection;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Consumer;

import org.junit.Test;

import com.google.gson.reflect.TypeToken;

import edu.stanford.hivdb.testutils.SampleSequence;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.utilities.Json;

/** Tests sequences of which parts are reverse complements or in the wrong order */
public class MisassemblyTest {

	private static final TestVirus virus = TestVirus.getInstance();
	private static final String SAMPLE = new SampleSequence().getSampleString();

	/** Counts the runs of postalign */
	private static class CountingAligner extends PostAlignAligner<TestVirus> {
		private final List<Boolean> runs = new ArrayList<>();

		private CountingAligner(AlignmentConfig<TestVirus> config) {
			super(virus, config);
		}

		@Override
		protected Map<String, List<Map<String, ?>>> execute(Collection<Sequence> sequences, boolean reversingSequence) {
			runs.add(reversingSequence);
			return super.execute(sequences, reversingSequence);
		}
	}

	/** Changes the alignment configuration of the test virus */
	private static AlignmentConfig<TestVirus> config(Consumer<List<Map<String, Object>>> change) {
		try (InputStream stream = MisassemblyTest.class.getClassLoader()
				.getResourceAsStream("testvirus/hiv1/alignment-config.json")) {
			String raw = new String(stream.readAllBytes(), StandardCharsets.UTF_8);
			Map<String, Object> config = Json.loads(raw, new TypeToken<LinkedHashMap<String, Object>>(){});
			@SuppressWarnings("unchecked")
			List<Map<String, Object>> fragments = (List<Map<String, Object>>) config.get("fragmentConfig");
			change.accept(fragments);
			return AlignmentConfig.loadJson(Json.dumps(config), virus);
		} catch (IOException e) {
			throw new UncheckedIOException(e);
		}
	}

	private static CountingAligner aligner(boolean fixMisassembly) {
		return new CountingAligner(config(fragments -> fragments.get(0).put("fixMisassembly", fixMisassembly)));
	}

	private static String reverse(String text) {
		return new Sequence("", text).reverseCompliment().getSequence();
	}

	private static List<String> validate(AlignedSequence<TestVirus> seq) {
		return virus.validateSequence(seq, List.of("PR", "RT", "IN")).stream().map(Object::toString).toList();
	}

	/** Checks that a sequence gives the same results as the sample sequence */
	private static AlignedSequence<TestVirus> assertRepaired(String text, String... warnings) {
		CountingAligner aligner = aligner(true);
		Sequence input = new Sequence("test", text);
		AlignedSequence<TestVirus> seq = aligner.align(input);
		assertEquals(List.of(false), aligner.runs);
		assertEquals(input, seq.getInputSequence());
		assertEquals(SAMPLE, seq.getInputSequence().getSequence());
		assertEquals(List.of(warnings), validate(seq));
		assertEquals(List.of(), seq.getAlignmentMessages());
		AlignedSequence<TestVirus> expected = Aligner.getInstance(virus).align(new SampleSequence().getSequence());
		assertEquals(expected.getAvailableGenes(), seq.getAvailableGenes());
		assertEquals(expected.getMutations(), seq.getMutations());
		assertEquals(expected.getNumMatchedNAs(), seq.getNumMatchedNAs());
		assertEquals(expected.getAssembledAlignment(true), seq.getAssembledAlignment(true));
		return seq;
	}

	@Test
	public void testCorrectSequence() {
		AlignedSequence<TestVirus> seq = assertRepaired(SAMPLE);
		assertFalse(seq.isReverseComplement());
		assertEquals(List.of(), seq.getInputSequence().getRepairedParts());
	}

	@Test
	public void testReversedPart() {
		AlignedSequence<TestVirus> seq = assertRepaired(
			SAMPLE.substring(0, 1500) + reverse(SAMPLE.substring(1500)),
			"WARNING: Parts of the input sequence were not joined correctly: " +
			"bases 1501-2841 are a reverse complement. " +
			"This report was derived from the repaired sequence.");
		assertFalse(seq.isReverseComplement());
		assertEquals(
			List.of(new SequencePart(1, 1500, false), new SequencePart(1501, 2841, true)),
			seq.getInputSequence().getRepairedParts());
	}

	@Test
	public void testPositionsIncludeLeadingNs() {
		assertRepaired(
			"NNNNN" + SAMPLE.substring(0, 1500) + reverse(SAMPLE.substring(1500)),
			"WARNING: Parts of the input sequence were not joined correctly: " +
			"bases 1506-2846 are a reverse complement. " +
			"This report was derived from the repaired sequence.");
	}

	@Test
	public void testTwoReversedParts() {
		assertRepaired(
			reverse(SAMPLE.substring(0, 900)) + SAMPLE.substring(900, 1800) + reverse(SAMPLE.substring(1800)),
			"WARNING: Parts of the input sequence were not joined correctly: " +
			"bases 1-900 and 1801-2841 are reverse complements. " +
			"This report was derived from the repaired sequence.");
	}

	@Test
	public void testWrongOrder() {
		assertRepaired(
			SAMPLE.substring(1500) + SAMPLE.substring(0, 1500),
			"WARNING: Parts of the input sequence were not joined correctly: " +
			"the correct order is 1342-2841, 1-1341. " +
			"This report was derived from the repaired sequence.");
	}

	@Test
	public void testWrongOrderAndReversedPart() {
		assertRepaired(
			SAMPLE.substring(1500) + reverse(SAMPLE.substring(0, 1500)),
			"WARNING: Parts of the input sequence were not joined correctly: " +
			"bases 1342-2841 are a reverse complement; the correct order is 1342-2841, 1-1341. " +
			"This report was derived from the repaired sequence.");
	}

	@Test
	public void testWholeSequenceReversed() {
		AlignedSequence<TestVirus> seq = assertRepaired(
			reverse(SAMPLE),
			"WARNING: This report was derived from the reverse complement of input sequence.");
		assertTrue(seq.isReverseComplement());
	}

	/** The positions in the result can be used with the input sequence, as VISTAS does */
	@Test
	public void testInputSequenceMatchesPositions() {
		String expectedSHA512 = new Sequence("", SAMPLE).getSHA512();
		Sequence joined = new Sequence("test", SAMPLE.substring(1500) + reverse(SAMPLE.substring(0, 1500)));
		Sequence reversed = new Sequence("test", reverse(SAMPLE));
		for (AlignedSequence<TestVirus> seq : List.of(
			aligner(true).align(joined),
			aligner(true).align(reversed),
			// has always been turned around
			aligner(false).align(reversed)
		)) {
			AlignedGeneSeq<TestVirus> gene = seq.getAlignedGeneSequence("RT");
			assertEquals(
				new SampleSequence().getRT(),
				seq.getInputSequence().getSequence().substring(gene.getFirstNA() - 1, gene.getLastNA()));
			assertEquals(expectedSHA512, seq.getInputSequence().getSHA512());
		}
	}

	@Test
	public void testSecondRun() {
		// RT and IN are missing, which does not need a second run
		CountingAligner aligner = aligner(true);
		AlignedSequence<TestVirus> seq = aligner.align(new Sequence("PR", new SampleSequence().getPR()));
		assertNotNull(seq.getAlignedGeneSequence("PR"));
		assertNull(seq.getAlignedGeneSequence("RT"));
		assertEquals(List.of(false), aligner.runs);

		aligner = aligner(false);
		seq = aligner.align(new Sequence("PR", new SampleSequence().getPR()));
		assertNotNull(seq.getAlignedGeneSequence("PR"));
		assertEquals(List.of(false, true), aligner.runs);

		// nothing was aligned
		aligner = aligner(true);
		assertTrue(aligner.align(new Sequence("nothing", "ACCA".repeat(50))).isEmpty());
		assertEquals(List.of(false, true), aligner.runs);
	}

	@Test
	public void testMoreThanOneReference() {
		AlignmentConfig<TestVirus> config = config(fragments -> {
			Map<String, Object> other = new LinkedHashMap<>(fragments.get(0));
			other.put("fragmentName", "other");
			fragments.get(0).put("fixMisassembly", true);
			fragments.stream()
				.filter(fragment -> "HIV1RT".equals(fragment.get("geneName")))
				.forEach(fragment -> fragment.put("fromFragment", "other"));
			fragments.add(other);
		});
		Exception exc = assertThrows(IllegalArgumentException.class, () -> new CountingAligner(config));
		assertTrue(exc.getMessage(), exc.getMessage().startsWith("Parameter `fixMisassembly` is not supported"));
	}

	@Test
	public void testRepairedSequenceEqualsInput() {
		Sequence input = new Sequence("test", "NACGTTTTAN!");
		Sequence repaired = input.repair(List.of(new SequencePart(5, 8, true), new SequencePart(1, 4, false)));
		assertEquals("TAAAACGT", repaired.getSequence());
		assertEquals(input, repaired);
		assertEquals(repaired, input);
		assertEquals(input.hashCode(), repaired.hashCode());
		assertEquals(input.removedInvalidChars(), repaired.removedInvalidChars());
		assertEquals(input.getRemovedLeadingNs(), repaired.getRemovedLeadingNs());
		assertNotEquals(new Sequence("test", "TAAAACGT"), repaired);
	}

}

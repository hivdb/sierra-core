package edu.stanford.hivdb.sequences;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.function.Consumer;

import org.junit.Test;

import edu.stanford.hivdb.testutils.SampleSequence;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.utilities.Json;

/** Tests alignments which are discarded, and failures of postalign */
public class AlignmentFailureTest {

	private static final TestVirus virus = TestVirus.getInstance();

	/** Aligns the sample sequence after its postalign output was changed */
	private static AlignedSequence<TestVirus> align(Consumer<Map<String, Object>> change) {
		return new PostAlignAligner<>(virus) {
			@Override
			protected Map<String, List<Map<String, ?>>> execute(Collection<Sequence> sequences, boolean reversingSequence) {
				Map<String, List<Map<String, ?>>> output = new TreeMap<>(super.execute(sequences, reversingSequence));
				output.values().forEach(results -> results.forEach(result -> {
					@SuppressWarnings("unchecked")
					Map<String, Object> changeable = (Map<String, Object>) result;
					change.accept(changeable);
				}));
				return output;
			}
		}.align(new SampleSequence().getSequence());
	}

	/** Changes the report of RT */
	private static AlignedSequence<TestVirus> alignWithRTReport(Map<String, Object> changes) {
		return align(result -> {
			for (Object item : (List<?>) result.get("GeneReports")) {
				Map<?, ?> geneReport = (Map<?, ?>) item;
				if (geneReport.get("Gene").equals("HIV1RT")) {
					@SuppressWarnings("unchecked")
					Map<String, Object> report = (Map<String, Object>) geneReport.get("Report");
					report.putAll(changes);
				}
			}
		});
	}

	private static void assertDiscarded(String message, AlignedSequence<TestVirus> seq) {
		assertEquals(Map.of(virus.getGene("HIV1RT"), message), seq.getDiscardedGenes());
		assertEquals(null, seq.getAlignedGeneSequence("RT"));
		// the other genes are kept
		assertEquals(99, seq.getAlignedGeneSequence("PR").getSize());
	}

	@Test
	public void testShortAlignment() {
		assertDiscarded(
			"Alignment of gene HIV1RT was discarded since the length of alignment was too short (< 50).",
			alignWithRTReport(Map.of("FirstAA", 10., "LastAA", 58.)));
	}

	@Test
	public void testOnlyGaps() {
		assertDiscarded(
			"Alignment of gene RT is discarded since the List of 'alignedSites' is empty or contains only gaps.",
			alignWithRTReport(Map.of("AlignedSites", List.of())));
	}

	@Test
	public void testHighDiscordance() {
		List<Object> mutations = new ArrayList<>();
		for (int pos = 1; pos <= 280; pos ++) {
			mutations.add(Json.loads(String.format(
				"{\"Position\": %d, \"RefAminoAcidText\": \"%s\", \"CodonText\": \"TGG\", \"AminoAcidText\": \"W\", " +
				"\"InsertedCodonsText\": \"\", \"InsertedAminoAcidsText\": \"\", " +
				"\"IsInsertion\": false, \"IsDeletion\": false, \"IsPartial\": false}",
				pos, virus.getGene("HIV1RT").getRefChar(pos)), Map.class));
		}
		assertDiscarded(
			"Alignment of gene RT is discarded since the discordance rate is too high (48.4% > 40%).",
			alignWithRTReport(Map.of("Mutations", mutations)));
	}

	@Test
	public void testMessages() {
		AlignedSequence<TestVirus> seq = align(result -> result.put(
			"Messages", List.of(Map.of("level", "WARNING", "message", "something is odd"))));
		assertEquals("[WARNING: something is odd]", seq.getAlignmentMessages().toString());
	}

	@Test
	public void testPostAlignFails() {
		Exception exc = assertThrows(
			RuntimeException.class,
			// the program for the tests fails for this sequence
			() -> Aligner.getInstance(virus).align(new Sequence("test", "ACGTACGTACGT")));
		assertTrue(exc.getMessage(), exc.getMessage().contains("postalign failed on purpose"));
	}

}

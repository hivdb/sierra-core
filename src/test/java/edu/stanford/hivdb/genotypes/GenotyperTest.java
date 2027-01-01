package edu.stanford.hivdb.genotypes;

import static org.junit.Assert.*;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Random;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestSequencesFiles;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TwoStrainVirus;
import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.sequences.Aligner;
import edu.stanford.hivdb.sequences.Sequence;
import edu.stanford.hivdb.utilities.CodonUtils;

public class GenotyperTest {

	private static final TestVirus hiv = TestVirus.getInstance();

	@Test
	public void testCompareAll() {
		TestSequence seqX51 = TestSequence.loadResource("X51_full.json");
		GenotypeResult<TestVirus> result = hiv.getGenotyper().compareAll(
			seqX51.sequence, seqX51.firstNA, seqX51.lastNA);
		BoundGenotype<TestVirus> primary = result.getFirstMatch();
		assertEquals("X51", primary.getGenotype().getIndexName());
		assertEquals("KJ485697", primary.getReference().getAccession());
		assertEquals(65.0 / 2841, primary.getDistance(), 1e-10);
		assertEquals("B", result.getParentFallbackMatch(primary).getGenotype().getIndexName());

		GenotypeResult<TestVirus> result2 = hiv.getGenotyper().compareAll(
				seqX51.sequence,
				seqX51.firstNA);

		BoundGenotype<TestVirus> primary2 = result.getFirstMatch();
		assertEquals("X51", primary2.getGenotype().getIndexName());
		assertEquals("KJ485697", primary2.getReference().getAccession());
		assertEquals(65.0 / 2841, primary2.getDistance(), 1e-10);
		assertEquals("B", result2.getParentFallbackMatch(primary).getGenotype().getIndexName());


		// test boundary cases
		StringBuffer buf = new StringBuffer(seqX51.sequence);
		buf.setCharAt(0, 'A');
		buf.setCharAt(2840, 'C');
		result = hiv.getGenotyper().compareAll(
			buf.toString(), seqX51.firstNA, seqX51.lastNA);
		assertEquals(67.0 / 2841,result.getFirstMatch().getDistance(), 1e-10);
	}

	@Test
	public void testGetDisplayGenotype() {
		TestSequence seqX51 = TestSequence.loadResource("X51_no_integrase.json");
		GenotypeResult<TestVirus> result = hiv.getGenotyper().compareAll(
			seqX51.sequence, seqX51.firstNA, seqX51.lastNA);
		BoundGenotype<TestVirus> primary = result.getFirstMatch();
		assertEquals("X51", primary.getGenotype().getIndexName());
		assertEquals("B", primary.getDisplayWithoutDistance());

		seqX51 = TestSequence.loadResource("X51_full.json");
		result = hiv.getGenotyper().compareAll(
			seqX51.sequence, seqX51.firstNA, seqX51.lastNA);
		primary = result.getFirstMatch();
		assertEquals("X51", primary.getGenotype().getIndexName());
		assertEquals("CRF51_01B", primary.getDisplayWithoutDistance());
	}

	@Test
	public void testRegionOfUnknown() {
		TestSequence seqX10 = TestSequence.loadResource("X10_U_region.json");
		GenotypeResult<TestVirus> result = hiv.getGenotyper().compareAll(
			seqX10.sequence, seqX10.firstNA, seqX10.lastNA);
		BoundGenotype<TestVirus> best = result.getBestMatch();
		assertEquals("Unknown", best.getDisplayWithoutDistance());
		assertEquals("Unknown", best.getDisplay());
	}

	@Test
	public void testSDRMs() {
		TestSequence seqB = TestSequence.loadResource("B_SDRMs.json");
		GenotypeResult<TestVirus> result = hiv.getGenotyper().compareAll(
			seqB.sequence, seqB.firstNA, seqB.lastNA);
		BoundGenotype<TestVirus> primary = result.getFirstMatch();
		assertEquals("B", primary.getGenotype().getIndexName());
		assertEquals("KJ704787", primary.getReference().getAccession());
		/* removed 7 ambiguities and 4 SDRMs:
		 *   RT67N:GAC=>AAC (2748); RT70R:AAA=>AGA (2758);
		 *   RT184V:ATG=>GTG (3099); RT219Q:AAA=>CAA (3204)
		 */

		assertFalse(primary.getDiscordanceList().contains(2748));
		assertFalse(primary.getDiscordanceList().contains(2758));
		assertFalse(primary.getDiscordanceList().contains(3099));
		assertFalse(primary.getDiscordanceList().contains(3204));

		assertEquals(37.0 / 1174, primary.getDistance(), 1e-10);
	}

	@Test
	public void testDQ366663() {
		Sequence seq = TestSequencesFiles.readSequence("DQ366663");
		AlignedSequence<TestVirus> alignedSeq = Aligner.getInstance(hiv).align(seq);
		assertEquals(
			alignedSeq.getBestMatchingSubtype().getDisplayGenotypes().get(0),
			hiv.getGenotype("X53")
		);
	}

	/** Compares with M87138, which has data for only 706 of the 2853 positions */
	private static double getDistanceToPartialReference(int numCovered) {
		TwoStrainVirus hiv2 = TwoStrainVirus.getInstance();
		GenotypeReference<TwoStrainVirus> ref = hiv2.getGenotypeReferences().stream()
			.filter(r -> r.getAccession().equals("M87138")).findFirst().get();
		// the same sequence, with bases where the reference has none
		String sequence = ref.getSequence().replace('.', 'A');
		int firstCovered = ref.getSequence().lastIndexOf('.', 1800) + 1;
		sequence = sequence.substring(0, firstCovered + numCovered);
		return hiv2.getGenotyper().compareAll(sequence, ref.getFirstNA()).getAllMatches().stream()
			.filter(match -> match.getReference() == ref).findFirst().get()
			.getDistance();
	}

	@Test
	public void testReferenceWithoutDataForSomePositions() {
		// these positions were counted as differences
		assertEquals(0, getDistanceToPartialReference(500), 1e-10);
		assertEquals(0, getDistanceToPartialReference(100), 1e-10);
		// too few bases left to compare
		assertEquals(1, getDistanceToPartialReference(99), 1e-10);
	}

	/** The search tree must find the same as comparing each base with each reference */
	@Test
	public void testDiscordanceOfEachReference() {
		Random random = new Random(11);
		String bases = "ACGTACGTACGTRYMWSKBDHVN.-";
		List<GenotypeReference<TestVirus>> refs = hiv.getGenotypeReferences();
		// no surveillance drug resistance mutation is within these positions of IN
		int offset = refs.get(0).getSequence().length() - 60;
		StringBuilder seq = new StringBuilder();
		for (int i = 0; i < 60; i ++) {
			seq.append(bases.charAt(random.nextInt(bases.length())));
		}
		int seqFirstNA = refs.get(0).getFirstNA() + offset;
		Map<Integer, List<Integer>> found = hiv.getGenotyper()
			.compareWithSearchTree(seq.toString(), seqFirstNA, seqFirstNA + 59);
		for (int refIdx = 0; refIdx < refs.size(); refIdx ++) {
			GenotypeReference<TestVirus> ref = refs.get(refIdx);
			List<Integer> expected = new ArrayList<>();
			for (int i = 0; i < 60; i ++) {
				int refOffset = seqFirstNA + i - ref.getFirstNA();
				char na = seq.charAt(i);
				if ("N.-".indexOf(na) > -1 || refOffset < 0 || refOffset >= ref.getSequence().length()) {
					continue;
				}
				char refNA = ref.getSequence().toUpperCase(Locale.ROOT).charAt(refOffset);
				String shared = CodonUtils.expandAmbiguityNA(refNA);
				if (refNA != '.' && CodonUtils.expandAmbiguityNA(na).chars().allMatch(c -> shared.indexOf(c) < 0)) {
					expected.add(seqFirstNA + i);
				}
			}
			assertEquals(expected, found.getOrDefault(refIdx, List.of()));
		}
	}

}

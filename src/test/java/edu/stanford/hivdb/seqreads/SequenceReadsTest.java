package edu.stanford.hivdb.seqreads;

import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.*;

import edu.stanford.hivdb.viruses.UntranslatedRegion;
import edu.stanford.hivdb.testutils.SampleSequence;
import edu.stanford.hivdb.testutils.SampleReads;
import com.google.common.collect.Lists;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;
import java.util.stream.Collectors;

import org.junit.Test;

import edu.stanford.hivdb.genotypes.BoundGenotype;
import edu.stanford.hivdb.genotypes.GenotypeResult;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.mutations.PositionCodonReads;


public class SequenceReadsTest {
	
	private final static TestVirus hiv = TestVirus.getInstance();
	
	@Test
	public void testFromCodonReadsTable() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertNotNull(seqReads);
		
		
		seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., -1.0, 0L, 1L);
		assertNotNull(seqReads);
		
		seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 0L);
		assertNotNull(seqReads);
		
		PositionCodonReads<TestVirus> posCodonReads2 = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 103, 1000, allCodonReads);
		allReads.add(posCodonReads2);
		seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 0L);
		assertNotNull(seqReads);
	}
	
	@Test
	public void testGetCodonReadsCoverage() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertFalse(seqReads.getCodonReadsCoverage(List.of("PR", "RT", "IN")).isEmpty());
	}
	
	@Test
	public void testGetSize() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertEquals(seqReads.getSize(), Integer.valueOf(0));
	}
	
	@Test
	public void testGetProportionTrimmedPositions() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertEquals(seqReads.getProportionTrimmedPositions(), Double.valueOf(0));
	}
	
	@Test
	public void testGetName() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertEquals(seqReads.getName(), "test");
	}
	
	@Test
	public void testGetStrain() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertEquals(seqReads.getStrain(), hiv.getStrain("HIV1"));
	}
	
	@Test
	public void testIsEmpty() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertFalse(seqReads.isEmpty());
	}
	
	@Test
	public void testGetMinPrevalence() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertEquals(seqReads.getMinPrevalence(), 0.01, 0.01);
	}
	
	@Test
	public void testGetMinReadDepth() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertEquals(seqReads.getMinPositionReads().longValue(), 1000L);
	}
	
	@Test
	public void testGetValidationResults() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertFalse(seqReads.getValidationResults().isEmpty());
	}
	
	@Test
	public void testDescriptiveStatistics() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertTrue(seqReads.getReadDepthStats() instanceof DescriptiveStatistics);
	}
	
	@Test
	public void testGetAllGeneSequenceReads() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertFalse(seqReads.getAllGeneSequenceReads().isEmpty());
	}
	
	@Test
	public void testGetGeneSequenceReads() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertTrue(seqReads.getGeneSequenceReads(hiv.getGene("HIV1RT")) instanceof GeneSequenceReads);
	}
	
	@Test
	public void testGetAvailableGenes() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertFalse(seqReads.getAvailableGenes().isEmpty());
	}
	
	@Test
	public void testGetConcatenatedSeq() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertTrue(seqReads.getConcatenatedSeq().startsWith("....."));
		assertTrue(seqReads.getConcatenatedSeq().contains("AGW"));
	}
	
	@Test
	public void testGetAssembledUnambiguousConsensusForSubtyping() {
		
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		assertTrue(seqReads.getAssembledUnambiguousConsensus(true).startsWith("NNNNN"));
		assertTrue(seqReads.getAssembledUnambiguousConsensus(true).contains("NNN"));
	}
	
	@Test
	public void testGetHistogram() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		SequenceReadsHistogram<TestVirus> histogram = seqReads.getHistogram(
				0.01, 0.1, 2, true, SequenceReadsHistogram.AggregationOption.Codon);
		
		assertNotNull(histogram);
		
	}
	
	@Test
	public void testGetHistogram2() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		SequenceReadsHistogram<TestVirus> histogram = seqReads.getHistogram(
				0.01, 0.1, new Double[] {Double.valueOf(0.1), Double.valueOf(0.01)},
				true, SequenceReadsHistogram.AggregationOption.Codon);
		
		assertNotNull(histogram);
		
	}
	
	@Test
	public void testGetMutations() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		
		assertTrue(seqReads.getMutations(0.01, 0L) instanceof MutationSet);
		
	}
	
	@Test
	public void testGetMutations2() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		
		assertTrue(seqReads.getMutations() instanceof MutationSet);
		
	}
	
	@Test
	public void testGetSubtypeResult() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		
		assertTrue(seqReads.getSubtypeResult() instanceof GenotypeResult);
		
	}
	
	@Test
	public void testGetBestMatchingSubtype() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		
		assertTrue(seqReads.getBestMatchingSubtype() instanceof BoundGenotype);
		
	}
	
	@Test
	public void testGetSubtypeText() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		
		assertEquals(seqReads.getSubtypeText(), "Unknown");
		
	}
	
	@Test
	public void testGetMixtureRate() {
		Map<String, Long> allCodonReads = new TreeMap<>();
		allCodonReads.put("AGT", Long.valueOf(12));
		allCodonReads.put("AGA", Long.valueOf(12));
		
		PositionCodonReads<TestVirus> posCodonReads = new PositionCodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, 1000, allCodonReads);
		
		List<PositionCodonReads<TestVirus>> allReads = new ArrayList<>();
		allReads.add(posCodonReads);
		
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
				"test", hiv.getStrain("HIV1"), allReads, Collections.emptyList(), 1., 0.01, 0L, 1000L);
		
		
		assertEquals(seqReads.getMixtureRate(), 0.333, 3);
		
	}

	@Test
	public void testAssembledConsensus() {
		SequenceReads<TestVirus> seqReads = new SampleReads("PR")
			.set(42, "TGG", 700, "TAG", 300)
			.build();
		String nas = new SampleSequence().getPR();
		String before = nas.substring(0, 41 * 3);
		String after = nas.substring(42 * 3);
		assertEquals(before + "TRG" + after, seqReads.getAssembledConsensus());
		assertEquals(before + "TGG" + after, seqReads.getAssembledUnambiguousConsensus());
		String aligned = seqReads.getAssembledConsensus(true);
		assertTrue(aligned.length() > 8000);
		assertEquals(before + "TRG" + after, aligned.replaceAll("^N+|N+$", ""));
	}

	@Test
	public void testUntranslatedRegions() {
		UntranslatedRegion utr = new UntranslatedRegion("pre-gag", 1L, 789L, "ACG".repeat(263));
		SequenceReads<TestVirus> seqReads = new SampleReads("PR").utrs(utr).build();
		assertEquals(Collections.singletonMap("pre-gag", utr), seqReads.getUntranslatedRegionLookup());
		assertTrue(seqReads.getAssembledConsensus(true).startsWith("ACG".repeat(263) + "NNN"));
	}

	@Test
	public void testPartialUntranslatedRegion() {
		// must not move the genes, because the subtype is found by position
		SequenceReads<TestVirus> plain = new SampleReads("PR").build();
		for (int[] range : new int[][] {{101, 789}, {1, 600}, {101, 600}, {1, 900}}) {
			int size = range[1] - range[0] + 1;
			SequenceReads<TestVirus> seqReads = new SampleReads("PR").utrs(
				new UntranslatedRegion("pre-gag", (long) range[0], (long) range[1], "A".repeat(size))
			).build();
			String expected = (
				"N".repeat(range[0] - 1) +
				"A".repeat(Math.min(range[1], 789) - range[0] + 1) +
				plain.getAssembledConsensus(true).substring(Math.min(range[1], 789)));
			assertEquals(expected, seqReads.getAssembledConsensus(true));
			assertEquals(plain.getSubtypeText(), seqReads.getSubtypeText());
		}
	}

	@Test
	public void testCutoffs() {
		SequenceReads<TestVirus> seqReads = new SampleReads("PR").maxMixtureRate(1).minPrevalence(0.2).build();
		assertEquals(1, seqReads.getMaxMixtureRate(), 0);
		assertEquals(0.2, seqReads.getMinPrevalence(), 0);
		// every position has only one codon
		assertEquals(1, seqReads.getActualMinPrevalence(), 0);
		assertEquals(Long.valueOf(1), seqReads.getMinCodonReads());
		assertFalse(seqReads.getCutoffKeyPoints().isEmpty());
	}

	@Test
	public void testReadDepthOfDRPs() {
		SequenceReads<TestVirus> seqReads = new SampleReads("PR")
			.set(42, "TGG", 5000)  // not a drug-resistance position
			.set(90, "TTG", 3000)
			.build();
		assertEquals(5000, seqReads.getReadDepthStats().getMax(), 0);
		assertEquals(3000, seqReads.getReadDepthStatsDRP().getMax(), 0);
		assertEquals(1000, seqReads.getReadDepthStatsDRP().getMin(), 0);
	}

	@Test
	public void testReadDepthWithoutDRPs() {
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
			"test", hiv.getMainStrain(),
			// not a drug-resistance position
			new SampleReads("PR").getPositionCodonReads().stream().filter(pcr -> pcr.getPosition() == 42)
				.collect(Collectors.toList()),
			Collections.emptyList(), 0.02, 0.1, 0L, 100L);
		assertEquals(1000, seqReads.getReadDepthStats().getMax(), 0);
		// these were NaN
		assertEquals(0, seqReads.getReadDepthStatsDRP().getMean(), 0);
		assertEquals(0, seqReads.getReadDepthStatsDRP().getMax(), 0);
	}

	@Test
	public void testMutationCounts() {
		SequenceReads<TestVirus> seqReads = new SampleReads("PR")
			.set(90, "ATG", 1000)
			.set(42, "TAG", 1000)
			.remove(50)
			.build();
		long count = new SampleReads("PR").build().getMutationCount();
		assertEquals(Long.valueOf(count + 2), seqReads.getMutationCount());
		assertEquals(Long.valueOf(1), seqReads.getUnusualMutationCount());
		GeneSequenceReads<TestVirus> pr = seqReads.getGeneSequenceReads(hiv.getGene("HIV1PR"));
		assertEquals(Long.valueOf(count + 2), pr.getMutationCount());
		assertEquals(Long.valueOf(1), pr.getUnusualMutationCount());
		assertEquals("PR 50", pr.getUnsequencedRegions().toString());
	}

	@Test
	public void testGetGeneSequenceReadsByNames() {
		SequenceReads<TestVirus> seqReads = new SampleReads("PR").build();
		assertEquals(
			seqReads.getAllGeneSequenceReads(),
			seqReads.getAllGeneSequenceReads(Lists.newArrayList("RT", "PR")));
		assertEquals(Collections.emptyList(), seqReads.getAllGeneSequenceReads(Lists.newArrayList("RT")));
	}

	@Test
	public void testNoReads() {
		SequenceReads<TestVirus> seqReads = SequenceReads.fromCodonReadsTable(
			"test", hiv.getMainStrain(), new ArrayList<>(), Collections.emptyList(), 0.02, 0.1, 0L, 100L);
		assertTrue(seqReads.isEmpty());
		assertEquals(0, seqReads.getReadDepthStats().getMax(), 0);
		assertEquals(0, seqReads.getReadDepthStatsDRP().getMax(), 0);
		assertTrue(seqReads.getMutations().isEmpty());
		assertNull(seqReads.getBestMatchingSubtype());
		assertEquals("NA", seqReads.getSubtypeText());
	}

}

package edu.stanford.hivdb.seqreads;

import static org.junit.Assert.assertEquals;

import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;

import edu.stanford.hivdb.seqreads.SequenceReadsHistogram.AggregationOption;
import edu.stanford.hivdb.seqreads.SequenceReadsHistogramByCodonReads.HistogramByCodonReadsBin;
import edu.stanford.hivdb.testutils.SampleReads;
import edu.stanford.hivdb.testutils.TestVirus;

public class SequenceReadsHistogramByCodonReadsTest {

	private static final Long[] CUTOFFS = {50L, 200L};

	// The sample is identical to the reference at the positions below.
	private static SequenceReadsHistogramByCodonReads<TestVirus> histogram(AggregationOption option) {
		return new SampleReads("RT")
			// usual DRMs: two codons of the same amino acid, and another amino acid
			.set(184, "ATG", 500, "GTG", 300, "GTA", 100, "ATA", 60)
			// unusual, not APOBEC
			.set(100, "TTA", 900, "TGG", 100)
			// APOBEC stop codon
			.set(88, "TGG", 700, "TAG", 300)
			.build()
			.getHistogramByCodonReads(CUTOFFS, option);
	}

	private static List<Integer> counts(List<HistogramByCodonReadsBin> bins) {
		assertEquals(List.of(CUTOFFS), bins.stream().map(bin -> bin.getCutoff()).collect(Collectors.toList()));
		return bins.stream().map(bin -> bin.getCount()).collect(Collectors.toList());
	}

	@Test
	public void testByPosition() {
		var hist = histogram(AggregationOption.Position);
		assertEquals(List.of(1, 1), counts(hist.getDrmSites()));
		assertEquals(List.of(2, 1), counts(hist.getUnusualSites()));
		assertEquals(List.of(1, 1), counts(hist.getUnusualApobecSites()));
		assertEquals(List.of(1, 0), counts(hist.getUnusualNonApobecSites()));
	}

	@Test
	public void testByAminoAcid() {
		var hist = histogram(AggregationOption.AminoAcid);
		assertEquals(List.of(2, 1), counts(hist.getDrmSites()));
		assertEquals(List.of(2, 1), counts(hist.getUnusualSites()));
		assertEquals(List.of(1, 1), counts(hist.getUnusualApobecSites()));
		assertEquals(List.of(1, 0), counts(hist.getUnusualNonApobecSites()));
	}

	@Test
	public void testByCodon() {
		var hist = histogram(AggregationOption.Codon);
		assertEquals(List.of(3, 1), counts(hist.getDrmSites()));
		assertEquals(List.of(2, 1), counts(hist.getUnusualSites()));
		assertEquals(List.of(1, 1), counts(hist.getUnusualApobecSites()));
		assertEquals(List.of(1, 0), counts(hist.getUnusualNonApobecSites()));
	}

	@Test
	public void testUsualSites() {
		assertEquals(List.of(1, 1), counts(histogram(AggregationOption.Position).getUsualSites()));
		assertEquals(List.of(2, 1), counts(histogram(AggregationOption.AminoAcid).getUsualSites()));
		assertEquals(List.of(3, 1), counts(histogram(AggregationOption.Codon).getUsualSites()));
	}

	@Test
	public void testApobecAndStopCodons() {
		var hist = histogram(AggregationOption.Codon);
		assertEquals(List.of(1, 1), counts(hist.getApobecSites()));
		// M184I
		assertEquals(List.of(1, 0), counts(hist.getApobecDrmSites()));
		assertEquals(List.of(1, 1), counts(hist.getStopCodonSites()));
	}

	@Test
	public void testNumPositions() {
		assertEquals(Integer.valueOf(560), histogram(AggregationOption.Codon).getNumPositions());
	}

}

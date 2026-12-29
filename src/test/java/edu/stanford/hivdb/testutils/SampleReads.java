package edu.stanford.hivdb.testutils;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import edu.stanford.hivdb.mutations.PositionCodonReads;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.UntranslatedRegion;

/** Reads which cover one gene with 1000 copies of the sample sequence */
public class SampleReads {

	private static final TestVirus virus = TestVirus.getInstance();

	private final Gene<TestVirus> gene;
	private final Map<Integer, Map<String, Long>> reads = new TreeMap<>();
	private List<UntranslatedRegion> utrs = Collections.emptyList();
	private double maxMixtureRate = 0.02;
	private double minPrevalence = 0.1;

	public SampleReads(String abstractGene) {
		gene = virus.getMainStrain().getGene(abstractGene);
		String nas = new SampleSequence().getByGene(gene);
		for (int pos = 1; pos <= gene.getAASize(); pos ++) {
			set(pos, nas.substring(pos * 3 - 3, pos * 3), 1000);
		}
	}

	/** Replaces the reads of a position by pairs of a codon and its number */
	public SampleReads set(int position, Object... codonsAndNumbers) {
		Map<String, Long> codons = new TreeMap<>();
		for (int i = 0; i < codonsAndNumbers.length; i += 2) {
			codons.put((String) codonsAndNumbers[i], ((Number) codonsAndNumbers[i + 1]).longValue());
		}
		reads.put(position, codons);
		return this;
	}

	public SampleReads remove(int position) {
		reads.remove(position);
		return this;
	}

	public SampleReads utrs(UntranslatedRegion... utrs) {
		this.utrs = List.of(utrs);
		return this;
	}

	public SampleReads maxMixtureRate(double rate) {
		maxMixtureRate = rate;
		return this;
	}

	public SampleReads minPrevalence(double prevalence) {
		minPrevalence = prevalence;
		return this;
	}

	public List<PositionCodonReads<TestVirus>> getPositionCodonReads() {
		List<PositionCodonReads<TestVirus>> result = new ArrayList<>();
		reads.forEach((pos, codons) -> result.add(new PositionCodonReads<>(
			gene, pos, codons.values().stream().mapToLong(n -> n).sum(), codons)));
		return result;
	}

	public SequenceReads<TestVirus> build() {
		return SequenceReads.fromCodonReadsTable(
			"test", virus.getMainStrain(), getPositionCodonReads(), utrs,
			maxMixtureRate, minPrevalence, 0L, 100L);
	}

}

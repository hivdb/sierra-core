package edu.stanford.hivdb.mutations;

import static org.junit.Assert.assertEquals;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.TreeMap;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;


public class MultiCodonsMutationTest {

	private static final TestVirus hiv = TestVirus.getInstance();

	private static final String DEL = "---";
	private static final String ALA = "GCC";
	private static final String ALA_INS = "GCCGGG";

	/** Text of RT position 70 (K), with the reads evenly split over the codons */
	private static String textOf(String... codons) {
		Map<String, Long> allCodonReads = new TreeMap<>();
		for (String codon : codons) {
			allCodonReads.put(codon, 100L);
		}
		PositionCodonReads<TestVirus> reads = new PositionCodonReads<>(
			hiv.getGene("HIV1RT"), 70, 100L * codons.length, allCodonReads);
		return MultiCodonsMutation.fromPositionCodonReads(reads, 0.1, 1).getHumanFormat();
	}

	@Test
	public void testPureIndelsHaveNoSlash() {
		assertEquals("K70del", textOf(DEL));
		assertEquals("K70ins", textOf(ALA_INS));
		assertEquals("K70ins/del", textOf(DEL, ALA_INS));
	}

	@Test
	public void testMixturesWithIndelsKeepSlash() {
		assertEquals("K70A/del", textOf(ALA, DEL));
		assertEquals("K70A/ins", textOf(ALA, ALA_INS));
		assertEquals("K70A/ins/del", textOf(ALA, ALA_INS, DEL));
	}

	@Test
	public void testAminoAcidReads() {
		Map<String, Long> codons = new LinkedHashMap<>();
		codons.put("ATG", 600L);
		codons.put("GTG", 300L);
		codons.put("GTA", 100L);
		MultiCodonsMutation<TestVirus> mut = MultiCodonsMutation.fromPositionCodonReads(
			new PositionCodonReads<>(TestVirus.getInstance().getGene("HIV1RT"), 184, 1000, codons), 0.01, 0);
		assertEquals(Long.valueOf(1000), mut.getTotalReads());
		assertEquals("RTR", mut.getTriplet());
		assertEquals("", mut.getInsertedNAs());
		assertEquals(2, mut.getAllAAReads().size());
		MultiCodonsMutation.AAReads v = mut.getAllAAReads().get(1);
		assertEquals(Character.valueOf('V'), v.getAminoAcid());
		assertEquals(Long.valueOf(400), v.getNumReads());
		assertEquals(40, v.getPercent(), 1e-9);
	}

}

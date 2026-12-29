package edu.stanford.hivdb.viruses;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import java.util.ArrayList;
import java.util.List;

import org.junit.Test;

import edu.stanford.hivdb.sequences.SequenceAssemblyRegion;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.viruses.AssemblyRegion.AssemblyRegionType;

public class AssemblyRegionTest {

	private static AssemblyRegion<TestVirus, ?, ?> utrRegion() {
		return new SequenceAssemblyRegion<TestVirus>(
			"utr", AssemblyRegionType.UNTRANS_REGION, 11L, 20L, null, null);
	}

	private static UntranslatedRegion utr(long start, long end, String consensus) {
		return new UntranslatedRegion("utr", start, end, consensus);
	}

	@Test
	public void testAssembleMissingUTR() {
		assertEquals("NNNNNNNNNN", utrRegion().assemble(null, true));
	}

	@Test
	public void testAssembleFullUTR() {
		assertEquals("ACGTACGTAC", utrRegion().assemble(utr(11, 20, "ACGTACGTAC"), true));
		assertEquals("ACGTACGTAC", utrRegion().assemble(utr(11, 20, "ACGTACGTAC"), false));
	}

	@Test
	public void testUTRForGeneRegion() {
		var region = new SequenceAssemblyRegion<TestVirus>(
			"PR", AssemblyRegionType.GENE, null, null, TestVirus.getInstance().getGene("HIV1PR"), null);
		Exception exc = assertThrows(
			RuntimeException.class, () -> region.assemble(utr(1, 3, "ACG"), true));
		assertEquals("UntranslatedRegion object passed to Non-UTR AssemblyRegion PR", exc.getMessage());
	}

	@Test
	public void testTrimCodonList() {
		var region = new SequenceAssemblyRegion<TestVirus>(
			"PR", AssemblyRegionType.GENE, null, null, TestVirus.getInstance().getGene("HIV1PR"),
			List.of(9L, 1L, 5L));
		assertEquals(
			List.of("CT", "AG", "AT", "GGG"),
			region.trimCodonList(new ArrayList<>(List.of("ACT", "ATG", "ATCCCC", "GGG"))));
	}

}

package edu.stanford.hivdb.utilities;

import static org.junit.Assert.assertEquals;

import java.util.List;

import org.junit.Test;

import edu.stanford.hivdb.mutations.CodonMutation;
import edu.stanford.hivdb.mutations.FrameShift;
import edu.stanford.hivdb.mutations.Mutation;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.viruses.Gene;

public class PrettyPairwiseTest {

	private static final Gene<TestVirus> RT = TestVirus.getInstance().getGene("HIV1RT");

	private static PrettyPairwise<TestVirus> create(
		String nas, int firstAA, List<Mutation<TestVirus>> muts, List<FrameShift<TestVirus>> frameShifts
	) {
		return new PrettyPairwise<>(RT, nas, firstAA, new MutationSet<>(muts), frameShifts);
	}

	@Test
	public void testInsertion() {
		var pairwise = create("GATAGTAAA", 68, List.of(
			new CodonMutation<TestVirus>(RT, 69, "S_SG", "AGT", "AGTGGT")
		), List.of());
		assertEquals(List.of("68 ", "69 ", "   ", "   ", "70 "), pairwise.getPositionLine());
		assertEquals(List.of(" S ", " T ", "   ", "   ", " K "), pairwise.getRefAALine());
		assertEquals(List.of("GAT", "AGT", "AGT", "GGT", "AAA"), pairwise.getAlignedNAsLine());
		assertEquals(List.of(" - ", " S ", " S ", " G ", " - "), pairwise.getMutationLine());
	}

	@Test
	public void testDeletionAndMixtures() {
		var pairwise = create("---RTGRYG", 183, List.of(
			new CodonMutation<TestVirus>(RT, 183, "-", "---"),
			new CodonMutation<TestVirus>(RT, 184, "MV", "RTG"),
			new CodonMutation<TestVirus>(RT, 185, "MTVA", "RYG")
		), List.of());
		assertEquals(List.of("183", "184", "185"), pairwise.getPositionLine());
		assertEquals(List.of("Del", "MV ", "AMTV"), pairwise.getMutationLine());
	}

	@Test
	public void testFrameShift() {
		var pairwise = create("ATGGAT", 184, List.of(), List.of(
			FrameShift.createInsertion(RT, 184, 4, "ACGT"),
			FrameShift.createDeletion(RT, 185, 1)));
		assertEquals(List.of("184", "      ", "185"), pairwise.getPositionLine());
		assertEquals(List.of("ATG", "ACGT  ", "GAT"), pairwise.getAlignedNAsLine());
		assertEquals(List.of(" - ", "^^^^  ", " - "), pairwise.getMutationLine());
	}

}

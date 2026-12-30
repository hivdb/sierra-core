package edu.stanford.hivdb.mutations;

import edu.stanford.hivdb.sequences.AlignedSite;
import java.util.stream.Collectors;
import java.util.ArrayList;
import org.apache.commons.lang3.tuple.Pair;
import org.junit.Test;

import com.google.common.collect.Lists;

import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TwoStrainVirus;
import edu.stanford.hivdb.mutations.StrainModifier.CIGARFlag;
import edu.stanford.hivdb.mutations.StrainModifier.PosModifier;
import edu.stanford.hivdb.viruses.Gene;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.*;

import java.util.List;
import java.util.Map;

public class StrainModifierTest {
	
	
	private final static TestVirus hiv = TestVirus.getInstance();
	private final static TwoStrainVirus hiv2 = TwoStrainVirus.getInstance();
	
	@Test
	public void testConstructor() {
		Gene<TwoStrainVirus> gene = hiv2.getGene("HIV2BIN");
		
		StrainModifier strainModifier = gene.getTargetStrainModifier("HIV2A");
				
		assertNotNull(strainModifier);
	}
	
	@Test
	public void testGetTargetStrain() {
		Gene<TwoStrainVirus> gene = hiv2.getGene("HIV2BIN");
		StrainModifier strainModifier = gene.getTargetStrainModifier("HIV2A");		
		
		assertEquals("HIV2A", strainModifier.getTargetStrain());
	}
	
	@Test
	public void testGetCIGARCase1() {
		Gene<TwoStrainVirus> gene = hiv2.getGene("HIV2BIN");
		StrainModifier strainModifier = gene.getTargetStrainModifier("HIV2A");		
		Pair<Integer, CIGARFlag> mod = strainModifier.getCIGAR().get(0);
		
		assertEquals(293, (int) mod.getLeft());
		assertEquals(CIGARFlag.M, mod.getRight());
	}

	@Test
	public void testGetCIGARCase2() {
		Gene<TwoStrainVirus> gene = hiv2.getGene("HIV2BIN");
		StrainModifier strainModifier = gene.getTargetStrainModifier("HIV1");		
		List<Pair<Integer, CIGARFlag>> cigarList = strainModifier.getCIGAR();
		
		assertEquals(Lists.newArrayList(
			Pair.of(272, CIGARFlag.M),
			Pair.of(2, CIGARFlag.D),
			Pair.of(11, CIGARFlag.M),
			Pair.of(1, CIGARFlag.D),
			Pair.of(5, CIGARFlag.M),
			Pair.of(5, CIGARFlag.D)
		), cigarList);
	}

	@Test
	public void testGetCIGARCase3() {
		Gene<TwoStrainVirus> gene = hiv2.getGene("HIV2ART");
		StrainModifier strainModifier = gene.getTargetStrainModifier("HIV1");		
		List<Pair<Integer, CIGARFlag>> cigarList = strainModifier.getCIGAR();
		
		assertEquals(Lists.newArrayList(
			Pair.of(345, CIGARFlag.M),
			Pair.of(1, CIGARFlag.I),
			Pair.of(214, CIGARFlag.M)
		), cigarList);
	}
	
	@Test
	public void testGetPosModifiersCase1() {
		StrainModifier strainModifier = new StrainModifier("HIV1", "272M2D11M1D5M5D");
		Map<Integer, PosModifier> posMods = strainModifier.getPosModifiers();
		assertEquals(posMods, strainModifier.getPosModifiers());
		// 272M
		for (int i = 1; i <= 272; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(i, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.M, posMod.getFlag());
		}
		// 2D
		for (int i = 273; i <= 274; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(272, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.D, posMod.getFlag());
		}
		// 11M
		for (int i = 275; i <= 285; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(i - 2, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.M, posMod.getFlag());
		}
		// 1D
		for (int i = 286; i <= 286; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(283, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.D, posMod.getFlag());
		}
		// 5M
		for (int i = 287; i <= 291; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(i - 3, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.M, posMod.getFlag());
		}
		// 5D
		for (int i = 292; i <= 296; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(288, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.D, posMod.getFlag());
		}
	}

	@Test
	public void testGetPosModifiersCase2() {
		StrainModifier strainModifier = new StrainModifier("HIV1", "345M1I214M");
		Map<Integer, PosModifier> posMods = strainModifier.getPosModifiers();
		// 345M
		for (int i = 1; i <= 344; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(i, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.M, posMod.getFlag());
		}
		// 1I
		for (int i = 345; i <= 345; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(345, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.I, posMod.getFlag());
		}
		// 214M
		for (int i = 346; i <= 559; i ++) {
			PosModifier posMod = posMods.get(i);
			assertEquals(i + 1, (int) posMod.getTargetPos());
			assertEquals(1, (int) posMod.getSize());
			assertEquals(CIGARFlag.M, posMod.getFlag());
		}
	}
	
	@Test
	public void testModifyMutationsCase1() {
		Gene<TwoStrainVirus> srcGene = hiv2.getGene("HIV2ART");
		Gene<TestVirus> tgtGene = hiv.getGene("HIV1RT");
		StrainModifier strainModifier = srcGene.getTargetStrainModifier("HIV1");
		MutationSet<TwoStrainVirus> mutations = MutationSet.parseString(
			hiv2,
			"RT:345A, RT:346C"
		);
		assertEquals(
			MutationSet.parseString(hiv, "RT:345A, RT346-, RT347C"),
			strainModifier.modifyMutationSet(srcGene, tgtGene, mutations)
		);
	}

	@Test
	public void testModifyMutationCase2() {
		Gene<TwoStrainVirus> srcGene = hiv2.getGene("HIV2BIN");
		Gene<TwoStrainVirus> tgtGene = hiv2.getGene("HIV2AIN");
		StrainModifier strainModifier = srcGene.getTargetStrainModifier("HIV2A");
		MutationSet<TwoStrainVirus> mutations = new MutationSet<>(
			new AAMutation<>(srcGene, 293, 'C'),
			new AAMutation<>(srcGene, 294, 'Q'),
			new AAMutation<>(srcGene, 295, 'S'),
			new AAMutation<>(srcGene, 296, 'N')
		);
		assertEquals(
			MutationSet.parseString(hiv2, "IN:293C"),
			strainModifier.modifyMutationSet(srcGene, tgtGene, mutations)
		);
	}

	@Test
	public void testModifyMutationCase3() {
		Gene<TwoStrainVirus> srcGene = hiv2.getGene("HIV2AIN");
		Gene<TwoStrainVirus> tgtGene = hiv2.getGene("HIV2BIN");
		StrainModifier strainModifier = srcGene.getTargetStrainModifier("HIV2B");
		MutationSet<TwoStrainVirus> mutations = new MutationSet<>(
			new AAMutation<>(srcGene, 293, 'C')
		);
		assertEquals(
			new MutationSet<>(
				new AAMutation<>(tgtGene, 293, 'C'),
				new AAMutation<>(tgtGene, 294, '-'),
				new AAMutation<>(tgtGene, 295, '-'),
				new AAMutation<>(tgtGene, 296, '-')
			),
			strainModifier.modifyMutationSet(srcGene, tgtGene, mutations)
		);
	}

	@Test
	public void testModifyMutationsCase4() {
		Gene<TwoStrainVirus> srcGene = hiv2.getGene("HIV2AIN");
		Gene<TestVirus> tgtGene = hiv.getGene("HIV1IN");
		StrainModifier strainModifier = srcGene.getTargetStrainModifier("HIV1");
		MutationSet<TwoStrainVirus> mutations = MutationSet.parseString(
			hiv2,
			"IN:272A, IN:273C, IN:274D, IN:275E, IN:276F"
		);
		assertEquals(
			MutationSet.parseString(hiv, "IN:272A, IN:273E, IN:274F"),
			strainModifier.modifyMutationSet(srcGene, tgtGene, mutations)
		);
	}

	@Test
	public void testModifyAlignedSites() {
		StrainModifier modifier = new StrainModifier("HIV1", "2M1I1M1D1M");
		List<AlignedSite> sites = new ArrayList<>();
		for (int pos = 1; pos <= 5; pos ++) {
			sites.add(new AlignedSite(pos, pos * 3 - 2, 3));
		}
		List<AlignedSite> modified = modifier.modifyAlignedSites(sites);
		assertEquals(
			List.of(1, 2, 3, 4, 5),
			modified.stream().map(AlignedSite::getPosAA).collect(Collectors.toList()));
		assertEquals(
			// position 3 is inserted, and position 4 also has the deleted codon
			List.of(3, 3, 0, 6, 3),
			modified.stream().map(AlignedSite::getLengthNA).collect(Collectors.toList()));
	}

	@Test
	public void testModifyAlignedSitesNotContinuous() {
		StrainModifier modifier = new StrainModifier("HIV1", "2M1D1M");
		List<AlignedSite> sites = List.of(new AlignedSite(1, 1, 3), new AlignedSite(3, 7, 3));
		Exception exc = assertThrows(
			IllegalArgumentException.class, () -> modifier.modifyAlignedSites(sites));
		assertEquals("Argument alignedSites is not continuous around position 2", exc.getMessage());
	}

}

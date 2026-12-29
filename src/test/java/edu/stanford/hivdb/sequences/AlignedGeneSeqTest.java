/*

    Copyright (C) 2017 Stanford HIVDB team

    Sierra is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Sierra is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

package edu.stanford.hivdb.sequences;

import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertEquals;

import edu.stanford.hivdb.testutils.TwoStrainVirus;
import edu.stanford.hivdb.testutils.TestSequencesFiles;
import edu.stanford.hivdb.testutils.SampleSequence;
import java.util.Arrays;
import java.util.Collections;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;

public class AlignedGeneSeqTest {

	final static TestVirus hiv = TestVirus.getInstance();
	// private AlignedGeneSeq getAlignedGeneSeq() {
	// 	Sequence seq = new Sequence(
	// 		"SmallFSIns4_LargeFSdel17-18",
	// 		"CCTCAAATCACCTCTTTGGCAACGACCCATCGTCACAATAAAGATAGGGAGCTAARGGAAGCTCTATTAGATACAGGAGCAGATGATACAGTATTAGAAGATATAAATTTGCCAGGAAGATGGACACCAAAAATKATAGTGGGAATTGGAGGTTTTACCAAAGTAAGACAGTATGATCAGATACCTGTAGAAATTTGTGGACATAAAGCTATAGGTACAGTRTTAGTAGGACCTACACCTGCCAACATAATTGGAAGAAATCTGTTGACYCAGATTGGTTGCACTTTAAATTTTCCCATTAGTCCTATTGACACTGTACCAGTAAAATTAAAGCCAGGAATGGATGGCCCAAAAGTTAAACAATGGCCATTGACAGAAGAAAAAATAAAAGCATTAGTAGAAATTTGTGCAGAATTGGAASAGGACGGGAAAATTTCAAAAATTGGGCCTGAAAATCCATACAATACTCCAGTATTTGCCATAAAGAAAAAGAACAGYGATAAATGGAGAAAATTAGTAGATTTCAGAGAACTTAATAAGAGAACTCAAGACTTCTGGGAAGTTCAATTAGGAATACCACATCCCGGAGGGTTAAAAAAGAACAAATCAGTAACAGTACTGGATGTGGGTGATGCATATTTTTCARTTCCCTTAGATGAAGACTTCAGGAAGTATACTGCATTTACCATACCTAGTATAAACAATGAGACACCAGGGACTAGATATCAGTACAATGTGCTTCCACAGGGATGGAAAGGATCACCAGCAATATTCCAAAGTAGCATGACAAGAATCTTAGAACCTTTTAGAAAACAGAATCCAGACATAGTTATCTGTCAATAYGTGGATGATTTGTATGTAGGATCTGACTTAGAAATAGAGMAGCATAGAACAAAAGTAGAGGAACTGAGACAACATTTGTGGAAGTGGGGNTTTTACACACCAGACAAMAAACATCAGAAAGAACCTCCATTCCTTTGGATGGGTTATGAACTCCATCCTGATAAATGGACA");
	// 	AlignedGeneSeq alignedGeneSeq = new AlignedGeneSeq(
	// 		seq, Gene.PR, /* int firstAA */1, /* int lastAA */99,
	// 		/* int firstNA */1, /* int lastNA */294, /* int pcnt */84,
	// 		/* String originalAlignedNAs	*/"CCTCAAATCACCTCTTTGGCAACGACCCATCGTCACAATAAAGATAGGG	AGCTAARGGAAGCTCTATTAGATACAGGAGCAGATGATACAGTATTAGAAGATATAAATTTGCCAGGAAGATGGACACCAAAAATKATAGTGGGAATTGGAGGTTTTACCAAAGTAAGACAGTATGATCAGATACCTGTAGAAATTTGTGGACATAAAGCTATAGGTACAGTRTTAGTAGGACCTACACCTGCCAACATAATTGGAAGAAATCTGTTGACYCAGATTGGTTGCACTTTAAATTTT",
	// 		/* String originalControlLine   */"::::::::::::-::::::::::::::: ..::::::::::::::::::----..:::. .::::::::::::::::::::::::::::::::::::::::::.. .. ::::::::::::::::::. .::::::.. :::. .:::::::::::::::. .::::::::::::::::::::::::. . ..::::::::::::::::::::::::::::::...::::::::::::::::::. .::::::::::::::::::::::::...::::::::::::::::::::::::",
	// 		/* String originalAATripletLine */"ProGlnIleThr LeuTrpGlnArgProLeuValThrIleLysIleGlyGlyGlnLeuLysGluAlaLeuLeuAspThrGlyAlaAspAspThrValLeuGluGluMetAsnLeuProGlyArgTrpLysProLysMetIleGlyGlyIleGlyGlyPheIleLysValArgGlnTyrAspGlnIleLeuIleGluIleCysGlyHisLysAlaIleGlyThrValLeuValGlyProThrProValAsnIleIleGlyArgAsnLeuLeuThrGlnIleGlyCysThrLeuAsnPhe");
	// 	return alignedGeneSeq;
	// }

	// @Test
	// public void testConstructor() {
	// 	getAlignedGeneSeq();
	// }


	@Test
	public void testReversedSeqGetAlignedNAs() {
		Sequence revSeq = new Sequence("ReversedSeq", "CCAAAGAGTGATTTGAGG", true);
		
		// AlignedGeneSeq shouldn't handle reversed compliment
		AlignedGeneSeq<TestVirus> alignedGeneSeq = new AlignedGeneSeq<TestVirus>(
			revSeq, hiv.getGene("HIV1PR"),
			1, 6, 1, 18, Arrays.asList(
				new AlignedSite(1, 1, 3),
				new AlignedSite(2, 4, 3),
				new AlignedSite(3, 7, 3),
				new AlignedSite(4, 10, 3),
				new AlignedSite(5, 13, 3),
				new AlignedSite(6, 16, 3)
			),
			Collections.emptyList(), Collections.emptyList());
		assertEquals("CCAAAGAGTGATTTGAGG", alignedGeneSeq.getAlignedNAs());
	}

	@Test
	public void testReversedSeqGetAlignedAAs() {
		Sequence revSeq = new Sequence("ReversedSeq", "CCAAAGAGTGATTTGAGG", true);

		// AlignedGeneSeq shouldn't handle reversed compliment
		AlignedGeneSeq<TestVirus> alignedGeneSeq = new AlignedGeneSeq<TestVirus>(
			revSeq, hiv.getGene("HIV1PR"),
			1, 6, 1, 18, Arrays.asList(
				new AlignedSite(1, 1, 3),
				new AlignedSite(2, 4, 3),
				new AlignedSite(3, 7, 3),
				new AlignedSite(4, 10, 3),
				new AlignedSite(5, 13, 3),
				new AlignedSite(6, 16, 3)
			),
			Collections.emptyList(), Collections.emptyList());
		assertEquals("PKSDLR", alignedGeneSeq.getAlignedAAs());
	}

	/** Replaces the codons at pairs of an RT position and a codon */
	private static AlignedSequence<TestVirus> alignRT(Object... positionsAndCodons) {
		SampleSequence sample = new SampleSequence();
		for (int i = positionsAndCodons.length - 2; i >= 0; i -= 2) {
			int pos = (Integer) positionsAndCodons[i];
			sample.addSubstitutionRule(
				hiv.getGene("HIV1RT"), pos * 3 - 3, pos * 3, (String) positionsAndCodons[i + 1]);
		}
		return Aligner.getInstance(hiv).align(sample.getSequence());
	}

	@Test
	public void testMutationGroups() {
		AlignedGeneSeq<TestVirus> plain = alignRT().getAlignedGeneSequence("RT");
		AlignedGeneSeq<TestVirus> rt = alignRT(
			41, "TTG", 88, "TAG", 100, "TGG", 184, "GTG", 250, "VAT"
		).getAlignedGeneSequence("RT");
		assertEquals("RT", rt.getAbstractGene());
		assertEquals("test", rt.getSequence().getHeader());
		assertEquals(560, rt.getAlignedSites().size());
		assertEquals("W88*", rt.getStopCodons().join());
		assertEquals("M41L,M184V", rt.getSdrms().join());
		assertEquals("L100W", rt.getUnusualMutationsAtDrugResistancePositions().join());
		assertEquals(rt.getSequencedMutations().getUnusualMutations(), rt.getUnusualMutations());
		assertEquals("D250DHN", rt.getHighlyAmbiguousCodons().join());

		assertEquals("M41L,M184V", rt.getMutationsByMutType(hiv.getMutationType("NRTI")).join());
		assertEquals("None", rt.getMutationsByMutType(hiv.getMutationType("Major")).join());
		assertEquals(
			rt.getSequencedMutations().size(),
			rt.groupMutationsByMutType().values().stream().mapToInt(muts -> muts.size()).sum());
		assertEquals("None", plain.getSdrms().join());
	}

	@Test
	public void testNonDrmTsms() {
		AlignedGeneSeq<TestVirus> rt = alignRT(184, "GTG").getAlignedGeneSequence("RT");
		assertEquals(
			hiv.getRxSelectedMutations(hiv.getDrugClass("NRTI")).intersectsWith(rt.getMutations()),
			rt.getNonDrmTsms().get(hiv.getDrugClass("NRTI")));
		assertFalse(rt.getNonDrmTsms().containsKey(hiv.getDrugClass("PI")));
	}

	@Test
	public void testAlignedCodons() {
		AlignedGeneSeq<TestVirus> rt = alignRT(88, "TGGCCCCCC").getAlignedGeneSequence("RT");
		assertEquals(560, rt.getAlignedCodons(true).size());
		assertEquals("TGG", rt.getAlignedCodons(true).get(87));
		assertEquals("TGGCCCCCC", rt.getAlignedCodons(false).get(87));
	}

	@Test
	public void testUnsequencedRegions() {
		AlignedGeneSeq<TestVirus> rt = alignRT(88, "NNN").getAlignedGeneSequence("RT");
		assertEquals("RT 88", rt.getUnsequencedRegions().toString());
		assertEquals("RT 88", rt.getUnsequencedRegions(rt.getGene()).toString());
		assertNull(rt.getUnsequencedRegions(hiv.getGene("HIV1PR")));
	}

	@Test
	public void testAdjustToOtherStrain() {
		TwoStrainVirus hiv2 = TwoStrainVirus.getInstance();
		Sequence seq = TestSequencesFiles.readSequence("L07625");
		AlignedGeneSeq<TwoStrainVirus> pr = Aligner.getInstance(hiv2).align(seq).getAlignedGeneSequence("PR");
		// both strains have the same numbering in PR
		assertEquals(pr.getAlignedNAs(), pr.getAdjustedAlignedNAs());
		assertEquals(pr.getAlignedNAs(), pr.getAdjustedAlignedNAs("HIV2A"));
		assertEquals(pr.getAlignedAAs(), pr.getAdjustedAlignedAAs());
		assertEquals(pr.getAlignedAAs(), pr.getAdjustedAlignedAAs("HIV2B"));
	}

}

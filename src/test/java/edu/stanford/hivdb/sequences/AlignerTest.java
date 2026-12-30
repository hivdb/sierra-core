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

import static org.junit.Assert.*;

import java.io.BufferedReader;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.lang.reflect.Type;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.junit.Assert;
import org.junit.Test;

import com.google.gson.reflect.TypeToken;

import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TwoStrainVirus;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.mutations.FrameShift;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.testutils.TestSequencesFiles;
import edu.stanford.hivdb.testutils.TestSequencesFiles.TestSequencesProperties;
import edu.stanford.hivdb.utilities.Json;
import edu.stanford.hivdb.utilities.FastaUtils;

public class AlignerTest {
	private static final Logger LOGGER = LogManager.getLogger();
	private static final TestVirus hiv = TestVirus.getInstance();
	private static final TwoStrainVirus hiv2 = TwoStrainVirus.getInstance();
	
	@Test
	public void testHIV2Alignment1() {
		Sequence seq = TestSequencesFiles.readSequence("FJ442006");
		PostAlignAligner<TwoStrainVirus> aligner = Aligner.getInstance(hiv2);
		AlignedSequence<TwoStrainVirus> alignedSeq = aligner.align(seq);
		assertEquals(List.of(hiv2.getGene("HIV2BIN")), alignedSeq.getAvailableGenes());
		AlignedGeneSeq<TwoStrainVirus> geneSeq = alignedSeq.getAlignedGeneSequence("IN");
		assertEquals(1, geneSeq.getFirstAA());
		assertEquals(296, geneSeq.getLastAA());
	}

	@Test
	public void testHIV2Alignment2() {
		Sequence seq = TestSequencesFiles.readSequence("KJ131139");
		PostAlignAligner<TwoStrainVirus> aligner = Aligner.getInstance(hiv2);
		AlignedSequence<TwoStrainVirus> alignedSeq = aligner.align(seq);
		assertEquals(List.of(hiv2.getGene("HIV2APR")), alignedSeq.getAvailableGenes());
		AlignedGeneSeq<TwoStrainVirus> geneSeq = alignedSeq.getAlignedGeneSequence("PR");
		assertEquals(1, geneSeq.getFirstAA());
		// The last codon TTT is too far from ref CTA
		assertEquals(99, geneSeq.getLastAA());
	}

}

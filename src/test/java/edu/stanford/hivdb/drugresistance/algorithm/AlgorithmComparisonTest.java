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

package edu.stanford.hivdb.drugresistance.algorithm;

import static org.junit.Assert.*;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import org.junit.Test;

import edu.stanford.hivdb.drugresistance.GeneDR;
import edu.stanford.hivdb.drugs.Drug;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.mutations.MutationSet;


public class AlgorithmComparisonTest {
	
	private static final TestVirus hiv1 = TestVirus.getInstance();
	private static final List<DrugResistanceAlgorithm<TestVirus>> algos = new ArrayList<>();
	private static final DrugResistanceAlgorithm<TestVirus> hivdbAlgo9 = hiv1.getDrugResistAlgorithm("HIVDB_9.2");
	private static final DrugResistanceAlgorithm<TestVirus> anrsAlgo34 = hiv1.getDrugResistAlgorithm("ANRS_34");
	private static final DrugResistanceAlgorithm<TestVirus> regaAlgo10 = hiv1.getDrugResistAlgorithm("Rega_10.0");
	
	static {
		algos.add(hivdbAlgo9);
		algos.add(anrsAlgo34);
		algos.add(regaAlgo10);
	}
	
	@Test
	public void testConstructor() {
		MutationSet<TestVirus> mutations = MutationSet.parseString(hiv1,
				"PR46I,PR54V,PR73T,RT103N,RT41L,RT215E,RT181C,RT190A,IN66I");
		
		AlgorithmComparison<TestVirus> algoCompare = new AlgorithmComparison<TestVirus>(mutations, algos);
		
		assertNotNull(algoCompare);
	}

	@Test
	public void testGetGene() {
		List<DrugResistanceAlgorithm<TestVirus>> hivdbAlgo = new ArrayList<>();
		hivdbAlgo.add(hiv1.getLatestDrugResistAlgorithm("HIVDB"));

		MutationSet<TestVirus> mutationSets = MutationSet.parseString(hiv1.getGene("HIV1RT"), "RT184V");
		AlgorithmComparison<TestVirus> algorithmComparison = new AlgorithmComparison<TestVirus>(mutationSets, hivdbAlgo);
		GeneDR<TestVirus> geneDR = algorithmComparison.getGeneDR(hiv1.getGene("HIV1RT")).get(0);
		assertEquals(hiv1.getGene("HIV1RT"), geneDR.getGene());


		MutationSet<TestVirus> mutationSets2 = MutationSet.parseString(hiv1.getGene("HIV1PR"), "PR24I,PR46L,PR54V");
		AlgorithmComparison<TestVirus> algorithmComparison2 = new AlgorithmComparison<TestVirus>(mutationSets2, hivdbAlgo);
		GeneDR<TestVirus> geneDR2 = algorithmComparison2.getGeneDR(hiv1.getGene("HIV1PR")).get(0);
		assertEquals(hiv1.getGene("HIV1PR"), geneDR2.getGene());


		MutationSet<TestVirus> mutationSets3 = MutationSet.parseString(hiv1.getGene("HIV1IN"), "IN140S,IN148H");
		AlgorithmComparison<TestVirus> algorithmComparison3 = new AlgorithmComparison<TestVirus>(mutationSets3, hivdbAlgo);
		GeneDR<TestVirus> geneDR3 = algorithmComparison3.getGeneDR(hiv1.getGene("HIV1IN")).get(0);
		assertEquals(hiv1.getGene("HIV1IN"), geneDR3.getGene());
	}
	
	@Test
	public void testASIDrugSusc() {
		ASIDrugSusc<TestVirus> drugSusc = new ASIDrugSusc<TestVirus>(
			hiv1.getDrug("ABC"),
			hiv1.getDrugResistAlgorithm("HIVDB_9.2"),
			/* score */ 90.,
			/* level */ 5,
			/* levelText */ "LevelText",
			/* SIR */ SIREnum.R,
			/* partialScores */ Collections.emptyMap(),
			/* statement */ "Statement",
			/* triggered */ true
		);
		assertNotNull(drugSusc);
		
		assertEquals(drugSusc.getDrug(), hiv1.getDrug("ABC"));
		assertEquals(drugSusc.getAlgorithm(), "HIVDB_9.2");
		assertEquals(drugSusc.getSIR(), SIREnum.R);
		assertEquals(drugSusc.getInterpretation(), "LevelText");
		assertEquals(drugSusc.getExplanation(), "Statement (LevelText)");
		assertEquals(drugSusc.toString(), "ABC (HIVDB_9.2): R, LevelText, 90.0");
	
		ASIDrugSusc<TestVirus> compDrugScoreOther = new ASIDrugSusc<TestVirus>(
			hiv1.getDrug("ABC"),
			hiv1.getDrugResistAlgorithm("HIVDB_9.2"),
			/* score */ 90.,
			/* level */ 5,
			/* levelText */ "LevelText",
			/* SIR */ SIREnum.R,
			/* partialScores */ Collections.emptyMap(),
			/* statement */ "Statement",
			/* triggered */ true
		);
		assertEquals(drugSusc, compDrugScoreOther);
		assertEquals(drugSusc.hashCode(), compDrugScoreOther.hashCode());
		
		assertEquals(drugSusc, drugSusc);
		assertNotEquals(drugSusc, null);
		assertNotEquals(drugSusc, Integer.valueOf(1));
		
		compDrugScoreOther = new ASIDrugSusc<TestVirus>(
			hiv1.getDrug("EFV"),
			hiv1.getDrugResistAlgorithm("HIVDB_9.2"),
			/* score */ 90.,
			/* level */ 5,
			/* levelText */ "LevelText",
			/* SIR */ SIREnum.R,
			/* partialScores */ Collections.emptyMap(),
			/* statement */ "Statement",
			/* triggered */ true
		);
		assertNotEquals(drugSusc, compDrugScoreOther);
		
		compDrugScoreOther = new ASIDrugSusc<TestVirus>(
			hiv1.getDrug("ABC"),
			hiv1.getDrugResistAlgorithm("HIVDB_9.8"),
			/* score */ 90.,
			/* level */ 5,
			/* levelText */ "LevelText",
			/* SIR */ SIREnum.R,
			/* partialScores */ Collections.emptyMap(),
			/* statement */ "Statement",
			/* triggered */ true
		);
		assertNotEquals(drugSusc, compDrugScoreOther);
		
		compDrugScoreOther = new ASIDrugSusc<TestVirus>(
			hiv1.getDrug("ABC"),
			hiv1.getDrugResistAlgorithm("HIVDB_9.2"),
			/* score */ 90.,
			/* level */ 5,
			/* levelText */ "LevelText",
			/* SIR */ SIREnum.I,
			/* partialScores */ Collections.emptyMap(),
			/* statement */ "Statement",
			/* triggered */ true
		);
		assertNotEquals(drugSusc, compDrugScoreOther);
		
		compDrugScoreOther = new ASIDrugSusc<TestVirus>(
			hiv1.getDrug("ABC"),
			hiv1.getDrugResistAlgorithm("HIVDB_9.2"),
			/* score */ 90.,
			/* level */ 5,
			/* levelText */ "LevelTextOther",
			/* SIR */ SIREnum.R,
			/* partialScores */ Collections.emptyMap(),
			/* statement */ "Statement",
			/* triggered */ true
		);
		assertNotEquals(drugSusc, compDrugScoreOther);
		
		compDrugScoreOther = new ASIDrugSusc<TestVirus>(
			hiv1.getDrug("ABC"),
			hiv1.getDrugResistAlgorithm("HIVDB_9.2"),
			/* score */ 90.,
			/* level */ 5,
			/* levelText */ "LevelText",
			/* SIR */ SIREnum.R,
			/* partialScores */ Collections.emptyMap(),
			/* statement */ "StatementOther",
			/* triggered */ true
		);
		assertNotEquals(drugSusc, compDrugScoreOther);
	}
	

	@Test
	public void testGetComparisonResults() {
		MutationSet<TestVirus> mutations = MutationSet.parseString(hiv1, "PR46I,PR54V,PR73T,RT103N,RT41L,RT215E,RT181C,RT190A,IN66I");

		AlgorithmComparison<TestVirus> algoCompare = new AlgorithmComparison<TestVirus>(mutations, algos);
		
		List<ASIDrugSusc<TestVirus>> result = algoCompare.getComparisonResults();
		
		assertFalse(result.isEmpty());
		
		assertEquals(SIREnum.I, getDrugSusc(result, hiv1.getDrug("ABC"), anrsAlgo34).getSIR());
		assertEquals("Possible resistance", getDrugSusc(result, hiv1.getDrug("ABC"), anrsAlgo34).getInterpretation());

		
		assertEquals(SIREnum.R, getDrugSusc(result, hiv1.getDrug("EFV"), anrsAlgo34).getSIR());
		assertEquals("Resistance", getDrugSusc(result, hiv1.getDrug("EFV"), anrsAlgo34).getInterpretation());
		
		assertEquals(SIREnum.R, getDrugSusc(result, hiv1.getDrug("EFV"), hivdbAlgo9).getSIR());
		assertEquals("High-Level Resistance", getDrugSusc(result, hiv1.getDrug("EFV"), hivdbAlgo9).getInterpretation());
		
		assertEquals(SIREnum.R, getDrugSusc(result, hiv1.getDrug("EFV"), regaAlgo10).getSIR());
		assertEquals("Resistant GSS 0", getDrugSusc(result, hiv1.getDrug("EFV"), regaAlgo10).getInterpretation());
	}

	private ASIDrugSusc<TestVirus> getDrugSusc(
			List<ASIDrugSusc<TestVirus>> list, Drug<TestVirus> drug, DrugResistanceAlgorithm<TestVirus> alg) {
		return list
			.stream()
			.filter(ds -> ds.getDrug() == drug && ds.getAlgorithmObj() == alg).findFirst().get();
	}


	@Test
	public void testGetAsiList() {
		
		MutationSet<TestVirus> mutations = MutationSet.parseString(hiv1, "PR46I,PR54V,PR73T,RT103N,RT41L,RT215E,RT181C,RT190A,IN66I");

		AlgorithmComparison<TestVirus> algoCompare = new AlgorithmComparison<TestVirus>(mutations, algos);
		
		List<GeneDR<TestVirus>> asiResults = algoCompare.getGeneDR(hiv1.getGene("HIV1PR"));
		assertEquals(asiResults.size(), 3);
	}
	
	@Test
	public void tsetGetAlgorithms() {
		MutationSet<TestVirus> mutations = MutationSet.parseString(hiv1, "PR46I,PR54V,PR73T,RT103N,RT41L,RT215E,RT181C,RT190A,IN66I");

		AlgorithmComparison<TestVirus> algoCompare = new AlgorithmComparison<TestVirus>(mutations, algos);
		
		assertEquals(algoCompare.getAlgorithms().size(), 3);
		
	}
}

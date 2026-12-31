package edu.stanford.hivdb.drugs;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.*;

import java.util.ArrayList;
import java.util.List;

public class DrugClassTest {

	private static final TestVirus hiv = TestVirus.getInstance();

	@Test
	public void testLoadJSON() {
		assertEquals(5, hiv.getDrugClasses().size());
	}

	@Test
	public void testDrugClass() {

		// WARNING: DrugClass Private Constructor is for GSON
	}

	@Test
	public void testGetSynonyms() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(drugClass.getSynonyms().size(), 0);
	}

	@Test
	public void testGetDrugs() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(drugClass.getDrugs().size(), 6);
	}

	@Test
	public void testGetName() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(drugClass.getName(), "NNRTI");
	}

	@Test
	public void testName() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(drugClass.name(), drugClass.getName());
	}

	@Test
	public void testGetFullName() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(drugClass.getFullName(), "Non-nucleoside Reverse Transcriptase Inhibitor");
	}

	@Test
	public void testGetAbstractGene() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(drugClass.getAbstractGene(), "RT");
	}

	@Test
	public void testGetStrains() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertTrue(drugClass.getStrains().contains(hiv.getStrain("HIV1")));

		// INFO: strainObjs is cached
		assertTrue(drugClass.getStrains().contains(hiv.getStrain("HIV1")));
	}

	@Test
	public void testSupportStrain() {
		// INFO: Using NRTI instead of NNRTI to test strainObj is not cached
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NRTI");
		assertTrue(drugClass.supportStrain(hiv.getStrain("HIV1")));

		// INFO: strainObjs is cached
		assertTrue(drugClass.supportStrain(hiv.getStrain("HIV1")));
	}

	@Test
	public void testGetMutationTypes() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(2, drugClass.getMutationTypes().size());

		// mutationTypeObjects is cached: the second call returns the same list
		assertSame(drugClass.getMutationTypes(), drugClass.getMutationTypes());
	}

	@Test
	public void testToString() {
		DrugClass<TestVirus> drugClass = hiv.getDrugClass("NNRTI");
		assertEquals(drugClass.toString(), drugClass.getName());

	}

	@Test
	public void testEquals() {
		assertTrue(hiv.getDrugClass("NNRTI").equals(hiv.getDrugClass("NNRTI")));

		assertFalse(hiv.getDrugClass("NNRTI").equals(hiv.getDrugClass("NRTI")));

		assertFalse(hiv.getDrugClass("NNRTI").equals(null));
	}

	@Test
	public void testHashCode() {
		assertEquals(hiv.getDrugClass("NNRTI").hashCode(), hiv.getDrugClass("NNRTI").hashCode());
		assertFalse(hiv.getDrugClass("NNRTI").hashCode() == hiv.getDrugClass("NRTI").hashCode());
		assertFalse(hiv.getDrugClass("NNRTI").hashCode() == hiv.getDrugClass("NRTI").hashCode());
	}

	@Test
	public void testCompareTo() {
		assertEquals(hiv.getDrugClass("NNRTI").compareTo(hiv.getDrugClass("NRTI")), 1);
		assertEquals(hiv.getDrugClass("NNRTI").compareTo(hiv.getDrugClass("NNRTI")), 0);
	}

	// INFO: Start of Full DrugClass Test
	@Test
	public void testGetAbstractGeneFullDrugClass() {
		assertEquals(hiv.getDrugClass("PI").getAbstractGene(), "PR");
		assertEquals(hiv.getDrugClass("NRTI").getAbstractGene(), "RT");
		assertEquals(hiv.getDrugClass("NNRTI").getAbstractGene(), "RT");
		assertEquals(hiv.getDrugClass("INSTI").getAbstractGene(), "IN");
	}

	@Test
	public void testGetFullNameFullDrugClass() {
		assertEquals(
			"Protease Inhibitor",
			hiv.getDrugClass("PI").getFullName()
		);
		assertEquals(
			"Nucleoside Reverse Transcriptase Inhibitor",
			hiv.getDrugClass("NRTI").getFullName()
		);
		assertEquals(
			"Non-nucleoside Reverse Transcriptase Inhibitor",
			hiv.getDrugClass("NNRTI").getFullName()
		);
		assertEquals(
			"Integrase Strand Transfer Inhibitor",
			hiv.getDrugClass("INSTI").getFullName()
		);
	}

	@Test
	public void testGetDrugsFullDrugClass() {

		List<Drug<TestVirus>> PIDrugs = new ArrayList<>();
		PIDrugs.add(hiv.getDrug("ATV"));
		PIDrugs.add(hiv.getDrug("DRV"));
		PIDrugs.add(hiv.getDrug("FPV"));
		PIDrugs.add(hiv.getDrug("IDV"));
		PIDrugs.add(hiv.getDrug("LPV"));
		PIDrugs.add(hiv.getDrug("NFV"));
		PIDrugs.add(hiv.getDrug("SQV"));
		PIDrugs.add(hiv.getDrug("TPV"));

		final DrugClass<TestVirus> PI = hiv.getDrugClass("PI");
		assertEquals(PIDrugs, new ArrayList<Drug<TestVirus>>(PI.getDrugs()));

		List<Drug<TestVirus>> NRTIDrugs = new ArrayList<>();
		NRTIDrugs.add(hiv.getDrug("ABC"));
		NRTIDrugs.add(hiv.getDrug("AZT"));
		NRTIDrugs.add(hiv.getDrug("D4T"));
		NRTIDrugs.add(hiv.getDrug("DDI"));
		NRTIDrugs.add(hiv.getDrug("FTC"));
		NRTIDrugs.add(hiv.getDrug("ISL"));
		NRTIDrugs.add(hiv.getDrug("LMV"));
		NRTIDrugs.add(hiv.getDrug("TDF"));

		final DrugClass<TestVirus> NRTI = hiv.getDrugClass("NRTI");
		assertEquals(NRTIDrugs, new ArrayList<Drug<TestVirus>>(NRTI.getDrugs()));

		List<Drug<TestVirus>> NNRTIDrugs = new ArrayList<>();
		NNRTIDrugs.add(hiv.getDrug("DOR"));
		NNRTIDrugs.add(hiv.getDrug("DPV"));
		NNRTIDrugs.add(hiv.getDrug("EFV"));
		NNRTIDrugs.add(hiv.getDrug("ETR"));
		NNRTIDrugs.add(hiv.getDrug("NVP"));
		NNRTIDrugs.add(hiv.getDrug("RPV"));

		final DrugClass<TestVirus> NNRTI = hiv.getDrugClass("NNRTI");

		assertEquals(NNRTIDrugs, new ArrayList<Drug<TestVirus>>(NNRTI.getDrugs()));

		List<Drug<TestVirus>> INSTIDrugs = new ArrayList<>();

		INSTIDrugs.add(hiv.getDrug("BIC"));
		INSTIDrugs.add(hiv.getDrug("CAB"));
		INSTIDrugs.add(hiv.getDrug("DTG"));
		INSTIDrugs.add(hiv.getDrug("EVG"));
		INSTIDrugs.add(hiv.getDrug("RAL"));

		final DrugClass<TestVirus> INSTI = hiv.getDrugClass("INSTI");
		assertEquals(INSTIDrugs, new ArrayList<Drug<TestVirus>>(INSTI.getDrugs()));
	}

	@Test
	public void testMutationLists() {
		DrugClass<TestVirus> nrti = hiv.getDrugClass("NRTI");
		assertTrue(nrti.hasDrugResistMutations());
		assertTrue(nrti.hasSurveilDrugResistMutations());
		assertTrue(nrti.hasRxSelectedMutations());
		assertEquals(hiv.getDrugResistMutations(nrti), nrti.getDrugResistMutations());
		assertEquals(hiv.getSurveilDrugResistMutations(nrti), nrti.getSurveilDrugResistMutations());
		assertEquals(hiv.getRxSelectedMutations(nrti), nrti.getRxSelectedMutations());
	}

}

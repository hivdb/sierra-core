package edu.stanford.hivdb.mutations;

import static org.junit.Assert.*;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;


public class MutationPrevalenceTest {
	
	
	final static private TestVirus hiv = TestVirus.getInstance();
	
	@Test
	public void testConstructor() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		new MutationPrevalence<TestVirus>("B", naive, art);
	}
	
	@Test
	public void testGetMutation() {
		
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertEquals(mutPrev.getMutation().getHumanFormat(), "P1A");
		
	}
	
	@Test
	public void testGetSubType() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertEquals(mutPrev.getSubtype(), "B");
	}
	
	@Test
	public void testGetTotalNaive() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertNotNull(mutPrev.getTotalNaive());
	}
	
	@Test
	public void testGetTotalTreated() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertNotNull(mutPrev.getTotalTreated());
	}
	
	@Test
	public void testGetFrequencyNaive() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertNotNull(mutPrev.getFrequencyNaive());
	}
	
	@Test
	public void testGetPercentageNaive() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertNotNull(mutPrev.getFrequencyNaive());
	}
	
	@Test
	public void testGetPercentageTreated() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertNotNull(mutPrev.getFrequencyTreated());
	}
	
	@Test
	public void testGetAAs() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertEquals(mutPrev.getAA(), "A");
	}
	
	@Test
	public void testToString() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertTrue(mutPrev.toString().startsWith("P1A"));
	}

	@Test
	public void testIsRare() {
		AminoAcidPercent<TestVirus> naive = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "naive", "B").get().get(0);
		AminoAcidPercent<TestVirus> art = hiv.getAminoAcidPercents(hiv.getStrain("HIV1"), "art", "B").get().get(0);
		
		MutationPrevalence<TestVirus> mutPrev = new MutationPrevalence<TestVirus>("B", naive, art);
		assertTrue(mutPrev.isRare());
	}
}
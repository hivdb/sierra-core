package edu.stanford.hivdb.mutations;

import static org.junit.Assert.*;
import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;


public class CodonReadsTest {
	
	private final static TestVirus hiv = TestVirus.getInstance();
	
	public void testNormalizeCodon() {
		assertEquals(CodonReads.normalizeCodon("ADK O"), "ADKO");
		assertEquals(CodonReads.normalizeCodon("ADK,O"), "ADKO");
		assertEquals(CodonReads.normalizeCodon("ADK;O"), "ADKO");
		assertEquals(CodonReads.normalizeCodon("ADK:O"), "ADKO");
		assertEquals(CodonReads.normalizeCodon("ADK-O"), "ADKO");
	}
	
	@Test
	public void testConstructor() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertNotNull(codonReads);
		
	}
	
	@Test
	public void testGetCodon() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getCodon(), "CGT");
		
	}
	
	@Test
	public void testGetReads() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getReads(), Long.valueOf(33));
	}
	
	@Test
	public void testGetTotalReads() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getTotalReads(), Long.valueOf(1000));
	}
	
	@Test
	public void testGetStrain() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getStrain(), hiv.getStrain("HIV1"));
	}
	
	@Test
	public void testGetGene() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getGene(), hiv.getGene("HIV1RT"));
	}
	
	@Test
	public void testGetAbstractGene() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getAbstractGene(), "RT");
	}
	
	@Test
	public void testGetRefAminoAcid() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getRefAminoAcid(), Character.valueOf('T'));
	}
	
	@Test
	public void testGetAminoAcid() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(Character.valueOf('R'), codonReads.getAminoAcid());
		
		codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "VVV", 33, 1000);
		assertEquals(Character.valueOf('X'), codonReads.getAminoAcid());
		
		codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "AAAAAA", 33, 1000);
		assertEquals(Character.valueOf('_'), codonReads.getAminoAcid());
		
		codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "-AA", 33, 1000);
		assertEquals(Character.valueOf('X'), codonReads.getAminoAcid());
		
		codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "---", 33, 1000);
		assertEquals(Character.valueOf('-'), codonReads.getAminoAcid());
	}
	
	
	@Test
	public void testGetProportion() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getProportion(), Double.valueOf(0.033));
	}
	
	@Test
	public void testGetCodonPercent() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertEquals(codonReads.getCodonPercent(), Double.valueOf(0.0));
		assertEquals(codonReads.getCodonPercent(), Double.valueOf(0.0));
		
		codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGTGGG", 33, 1000);
		assertNotNull(codonReads.getCodonPercent());
		
		codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CG", 33, 1000);
		assertNotNull(codonReads.getCodonPercent());
		
	}
	
	@Test
	public void testGetAAPercent() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertTrue(codonReads.getAAPercent() > 0.0);
	}
	
	@Test
	public void testIsReference() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertFalse(codonReads.isReference());
	}
	
	@Test
	public void testIsApobecMutation() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertFalse(codonReads.isApobecMutation());
	}
	
	@Test
	public void testIsApobecDRM() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertFalse(codonReads.isApobecDRM());
	}
	
	@Test
	public void testHasStop() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertFalse(codonReads.hasStop());
	}
	
	@Test
	public void testIsUnusual() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertTrue(codonReads.isUnusual());
	}
	
	@Test
	public void testIsUnusualByCodon() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertTrue(codonReads.isUnusualByCodon());
	}
	
	@Test
	public void testIsDRM() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		
		assertFalse(codonReads.isDRM());
	}
	
	@Test
	public void testExtMap() {
		CodonReads<TestVirus> codonReads= new CodonReads<TestVirus>(
				hiv.getGene("HIV1RT"), 215, "CGT", 33, 1000);
		assertNotNull(codonReads.extMap());
		
	}
}
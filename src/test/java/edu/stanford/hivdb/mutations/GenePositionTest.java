package edu.stanford.hivdb.mutations;


import static org.junit.Assert.*;

import java.util.HashSet;
import java.util.Set;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.ExpectedException;

import com.google.common.collect.Sets;

import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TwoStrainVirus;


public class GenePositionTest {
	static final int MAX_PR_POS = 99;
	static final int MAX_RT_POS = 560;
	static final int MAX_IN_POS = 288;
	static final int TOTAL_POS = MAX_PR_POS + MAX_RT_POS + MAX_IN_POS;

	static final TestVirus hiv = TestVirus.getInstance();
	static final TwoStrainVirus hiv2 = TwoStrainVirus.getInstance();

	@Rule
	public ExpectedException expectedEx = ExpectedException.none();

    @SuppressWarnings("unchecked")
	@Test
    public void testGetGenePositionsBetween() {
    	assertEquals(
            Sets.newHashSet(
                new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 97),
                new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 98),
                new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 99),
                new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 1),
                new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 2)
                ),
    	    GenePosition.getGenePositionsBetween(
                new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 97),
                new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 2)
            ));

    	Set<GenePosition<TestVirus>> gps1 = GenePosition.getGenePositionsBetween(
    			new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 50),
    			new GenePosition<TestVirus>(hiv.getGene("HIV1IN"), 50)
    		);
    	assertEquals(660, gps1.size());

    	Set<GenePosition<TwoStrainVirus>> gps2 = GenePosition.getGenePositionsBetween(
    			new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2APR"), 50),
    			new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2AIN"), 50)
    		);
    	assertEquals(659, gps2.size());

    	Set<GenePosition<TestVirus>> gps3 = GenePosition.getGenePositionsBetween(
    			new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 50),
    			new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 95)
    		);
    	assertEquals(46, gps3.size());

    	Set<GenePosition<TwoStrainVirus>> gps4 = GenePosition.getGenePositionsBetween(
    			new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2BPR"), 50),
    			new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2BRT"), 50)
    		);
    	assertEquals(100, gps4.size());

    }
   
	@Test
	public void testGetGenePositionsBetweenMismatchedStrain() {
	 	expectedEx.expect(IllegalArgumentException.class);
	 	expectedEx.expectMessage("Virus strain of `start` and `end` positions must be the same.");
	 	GenePosition.getGenePositionsBetween(
	 		new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2BPR"), 50),
	 		new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2AIN"), 50)
	 	);
	}
    
    @Test
    public void testGetDRGenePositions() {
    	Set<GenePosition<TestVirus>> gps1 = GenePosition.getDRGenePositionsBetween(
    			new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 1),
    			new GenePosition<TestVirus>(hiv.getGene("HIV1IN"), 288)
    		);
    	assertEquals(93, gps1.size());
    }
	
	
	// Potential issues:
	// 1. Doesn't throw out of bounds exceptions.
    @Test
    public void testGetInstance_int() {

    	GenePosition<TestVirus> prGP = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), MAX_PR_POS);
    	assertEquals(prGP.getGene(), hiv.getGene("HIV1PR"));
    	assertEquals(prGP.getPosition(), Integer.valueOf(MAX_PR_POS));

    	GenePosition<TestVirus> rtGP = new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), MAX_RT_POS);
    	assertEquals(rtGP.getGene(), hiv.getGene("HIV1RT"));
    	assertEquals(rtGP.getPosition(), Integer.valueOf(MAX_RT_POS));

    	GenePosition<TestVirus> inGP = new GenePosition<TestVirus>(hiv.getGene("HIV1IN"), MAX_IN_POS);
    	assertEquals(inGP.getGene(), hiv.getGene("HIV1IN"));
    	assertEquals(inGP.getPosition(), Integer.valueOf(MAX_IN_POS));

    	GenePosition<TestVirus> inGPMin = new GenePosition<TestVirus>(hiv.getGene("HIV1IN"), Integer.MIN_VALUE);
    	assertEquals(inGPMin.getGene(), hiv.getGene("HIV1IN"));
    	assertEquals(inGPMin.getPosition(), Integer.valueOf(Integer.MIN_VALUE));

    	GenePosition<TestVirus> inGPMax = new GenePosition<TestVirus>(hiv.getGene("HIV1IN"), Integer.MAX_VALUE);
    	assertEquals(inGPMax.getGene(), hiv.getGene("HIV1IN"));
    	assertEquals(inGPMax.getPosition(), Integer.valueOf(Integer.MAX_VALUE));

    }

	@Test
	public void testGetInstance_Integer() {
		GenePosition<TestVirus> prGP = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), Integer.valueOf(MAX_PR_POS));
    	assertEquals(prGP.getGene(), hiv.getGene("HIV1PR"));
    	assertEquals(prGP.getPosition(), Integer.valueOf(MAX_PR_POS));
	}
	
	@Test
	public void testGetPosition() {
		GenePosition<TestVirus> prGP = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), MAX_PR_POS);
		assertEquals(prGP.getPosition(), Integer.valueOf(99));
	}

    @Test
	public void testGetAbsoluteNAPosition() {
		assertEquals(2253, (int) new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 1).getAbsoluteNAPosition());
		assertEquals(2550, (int) new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 1).getAbsoluteNAPosition());
		assertEquals(4230, (int) new GenePosition<TestVirus>(hiv.getGene("HIV1IN"), 1).getAbsoluteNAPosition());
		assertEquals(1585, (int) new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2ART"), 345).getAbsoluteNAPosition());
		assertEquals(1588, (int) new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2ART"), 346).getAbsoluteNAPosition());
		assertEquals(2227, (int) new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2ART"), 559).getAbsoluteNAPosition());
		assertEquals(2230, (int) new GenePosition<TwoStrainVirus>(hiv2.getGene("HIV2AIN"), 1).getAbsoluteNAPosition());
	}

	@Test(expected = NullPointerException.class)
	public void testCompareToException() {
		final GenePosition<TestVirus> gp = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 1);
		assertEquals(gp.compareTo(null), 1);
	}
	
	@Test
	public void  testIsDrugResistancePosition() {
		GenePosition<TestVirus> gp = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 1);
		assertFalse(gp.isDrugResistancePosition());
		
		gp = new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 184);
		assertTrue(gp.isDrugResistancePosition());
	}
	
	@Test
	public void testGetGene() {
		GenePosition<TestVirus> gp = new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 184);
		
		assertEquals(hiv.getGene("HIV1RT"), gp.getGene());
	}
	
	@Test
	public void testGetStrain() {
		GenePosition<TestVirus> gp = new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 184);
		assertEquals(hiv.getStrain("HIV1"), gp.getStrain());
	}
	
	@Test
	public void testGetAbstractGene() {
		GenePosition<TestVirus> gp = new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 184);
		assertEquals("RT", gp.getAbstractGene());
		
	}
	
	@Test
	@SuppressWarnings("unlikely-arg-type")
	public void testEquals() {
		GenePosition<TestVirus> gpPR5 = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5);
		assertFalse(gpPR5.equals(null));
		assertTrue(gpPR5.equals(gpPR5));
		assertTrue(gpPR5.equals(new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5)));
		assertFalse(gpPR5.equals(new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 6)));
		assertFalse(gpPR5.equals(new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 5)));
		assertFalse(gpPR5.equals(new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 6)));

		assertFalse(gpPR5.equals("HIV1PR:5"));
	}
	
	@Test
	public void testHashCode() {
		assertEquals(1, new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 6).hashCode() -
                        new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5).hashCode());
		assertEquals(new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 5).hashCode(),
                     new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 5).hashCode());
		assertNotEquals(new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5).hashCode(),
                        new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 5).hashCode());

		Set<Integer> hashCodes = new HashSet<Integer>();
		for (int pos = 1; pos <= MAX_RT_POS; pos++) {
			if (pos <= MAX_PR_POS) hashCodes.add(new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), pos).hashCode());
			if (pos <= MAX_IN_POS) hashCodes.add(new GenePosition<TestVirus>(hiv.getGene("HIV1IN"), pos).hashCode());
			hashCodes.add(new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), pos).hashCode());
		}
		assertEquals(hashCodes.size(), TOTAL_POS);
	}

    @Test
	public void testCompareTo() {
		assertEquals(0, new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5).compareTo(
                        new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5)));
		assertEquals(1, new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 5).compareTo(
                        new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5)));
		assertEquals(1, new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 6).compareTo(
                        new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5)));
		expectedEx.expect(NullPointerException.class);
		expectedEx.expectMessage("Null is incomprable.");
		new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5).compareTo(null);

		 final GenePosition<TestVirus> prGPMin = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 1);
		 final GenePosition<TestVirus> prGPMid = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 50);
		 final GenePosition<TestVirus> prGPMax = new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 99);
		 final GenePosition<TestVirus> rtGP 	 = new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 99);
		 assertEquals(prGPMin.compareTo(rtGP), -1);
		 assertEquals(prGPMin.compareTo(prGPMin), 0);
		 assertEquals(prGPMin.compareTo(prGPMid), -1);
		 assertEquals(prGPMax.compareTo(prGPMid), 1);
	}

	@Test
	public void testToString() {
		assertEquals("HIV1PR:5", new GenePosition<TestVirus>(hiv.getGene("HIV1PR"), 5).toString());
	}

}
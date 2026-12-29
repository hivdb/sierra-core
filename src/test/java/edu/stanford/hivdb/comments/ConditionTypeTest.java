package edu.stanford.hivdb.comments;

import static org.junit.Assert.*;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;


public class ConditionTypeTest {
	
	final static TestVirus hiv = TestVirus.getInstance();
	
	@Test
	public void testConditionType() {
		assertEquals(CommentType.values().length, 7);
		
		ConditionType.valueOf("MUTATION");
		ConditionType.valueOf("DRUGLEVEL");

		
	}
	
	@Test(expected=IllegalArgumentException.class)
	public void testConditionTypeWithException() {
		ConditionType.valueOf("");
	}
}
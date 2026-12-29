package edu.stanford.hivdb.comments;

import static org.junit.Assert.*;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.ExpectedException;

import edu.stanford.hivdb.mutations.Mutation;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.mutations.AAMutation;


public class ConditionalCommentsTest {
	
	private final static TestVirus hiv = TestVirus.getInstance();
	private final static ConditionalComments<TestVirus> comments = hiv.getConditionalComments();
	
	@Rule
	public ExpectedException thrown = ExpectedException.none();
	
	@Test
	public void testGetInstance() {
		assertNotNull(comments);
	}
	
	@Test
	public void testGetComments() {
		
		Mutation<TestVirus> mutation = new AAMutation<TestVirus>(hiv.getGene("HIV1RT"), 215, 'V');
		
		assertEquals(comments.getComments(mutation).size(), 1);
		
		mutation = new AAMutation<TestVirus>(hiv.getGene("HIV1RT"), 211, 'T');
		
		assertEquals(comments.getComments(mutation).size(), 0);
	}
}
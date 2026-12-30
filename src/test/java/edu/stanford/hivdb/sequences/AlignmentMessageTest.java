package edu.stanford.hivdb.sequences;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.*;

import org.junit.Test;

public class AlignmentMessageTest {
	
	@Test
	public void testEquals() {
		assertEquals(
			new AlignmentMessage("WARNING", "message 1"),
			new AlignmentMessage("WARNING", "message 1")
		);
		
		assertNotEquals(
			new AlignmentMessage("WARNING", "message 1"),
			null
		);
		
		assertNotEquals(
			new AlignmentMessage("WARNING", "message 1"),
			new AlignmentMessage("WARNING", "message 2")
		);
	}

	@Test
	public void testCompareTo() {
		AlignmentMessage error = new AlignmentMessage("ERROR", "a");
		AlignmentMessage error2 = new AlignmentMessage("ERROR", "b");
		AlignmentMessage warning = new AlignmentMessage("WARNING", "a");
		assertEquals(0, error.compareTo(new AlignmentMessage("ERROR", "a")));
		assertEquals(-1, error.compareTo(error2));
		assertEquals(
			error.getLevel().compareTo(warning.getLevel()), error.compareTo(warning));
		assertEquals("a", error.getMessage());
	}

	@Test
	public void testHashCode() {
		assertEquals(
			new AlignmentMessage("ERROR", "a").hashCode(),
			new AlignmentMessage("ERROR", "a").hashCode());
	}

}

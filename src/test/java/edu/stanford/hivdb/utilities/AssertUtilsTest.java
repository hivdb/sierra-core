package edu.stanford.hivdb.utilities;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import org.junit.Test;

public class AssertUtilsTest {

	public static class NoMessageException extends RuntimeException {
		private static final long serialVersionUID = 1L;
	}

	@Test
	public void testNotNull() {
		assertEquals("value", AssertUtils.notNull("value", "missing"));
		Exception exc = assertThrows(
			IllegalArgumentException.class, () -> AssertUtils.notNull(null, "missing %s", "x"));
		assertEquals("missing x", exc.getMessage());
	}

	@Test
	public void testIsTrueWithExceptionClass() {
		AssertUtils.isTrue(true, IllegalStateException.class, "not used");
		Exception exc = assertThrows(
			IllegalStateException.class,
			() -> AssertUtils.isTrue(false, IllegalStateException.class, "invalid %d", 1));
		assertEquals("invalid 1", exc.getMessage());
	}

	@Test
	public void testExceptionClassWithoutMessage() {
		Exception exc = assertThrows(
			IllegalArgumentException.class,
			() -> AssertUtils.isTrue(false, NoMessageException.class, "invalid"));
		assertEquals(
			"Unable to call the constructor(String) of " + NoMessageException.class.getName(),
			exc.getMessage());
	}

}

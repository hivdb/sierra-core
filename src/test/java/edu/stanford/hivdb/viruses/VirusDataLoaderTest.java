package edu.stanford.hivdb.viruses;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;

import edu.stanford.hivdb.mutations.Mutation.InvalidMutationException;
import edu.stanford.hivdb.testutils.TestVirus;

public class VirusDataLoaderTest {

	private static final TestVirus virus = TestVirus.getInstance();

	private static String load(String path, String absentDefault) {
		return VirusDataLoader.loadResource(path, VirusDataLoaderTest.class.getClassLoader(), absentDefault);
	}

	private static void assertInvalidMutation(String message, String mutText) {
		Exception exc = assertThrows(
			InvalidMutationException.class, () -> virus.parseMutationString(mutText));
		assertTrue(exc.getMessage(), exc.getMessage().startsWith(message));
	}

	@Test
	public void testLoadResource() {
		assertTrue(load("testvirus/hiv1/strains.json", null).contains("HIV1"));
		// the default is only for a resource without a path
		assertEquals("[]", load(null, "[]"));
		Throwable exc = assertThrows(ExceptionInInitializerError.class, () -> load("missing.json", "[]"));
		assertEquals("Invalid resource name (missing.json)", exc.getMessage());
		exc = assertThrows(ExceptionInInitializerError.class, () -> load(null, null));
		assertEquals("resPath and absentDefault are both NULL", exc.getMessage());
	}

	@Test
	public void testAlgorithms() {
		assertEquals(
			List.of("HIVDB_9.2", "ANRS_34"),
			virus.getDrugResistAlgorithms(List.of("HIVDB_9.2", "ANRS_34")).stream()
				.map(alg -> alg.getName())
				.collect(Collectors.toList()));
		assertSame(virus.getDrugResistAlgorithm("HIVDB_9.2"), virus.getDrugResistAlgorithm("HIVDB", "9.2"));
		assertThrows(IllegalArgumentException.class, () -> virus.getDrugResistAlgorithm("HIVDB", "0"));
		assertThrows(IllegalArgumentException.class, () -> virus.getDrugResistAlgorithm("HIVDB_0"));
	}

	@Test
	public void testSynonyms() {
		assertSame(virus.getDrugClass("NRTI"), virus.getDrugClassSynonymMap().get("NRTI"));
		assertNull(virus.getDrugClassSynonymMap().get("unknown"));
	}

	@Test
	public void testParseMutations() {
		assertEquals("M184V", virus.parseMutationString("RT:M184V").toString());
		assertInvalidMutation("Gene is not specified", "M184V");
		assertInvalidMutation("Tried to parse mutation string", "RT:M");
		assertInvalidMutation("Tried to parse mutation string", "RT:184V_");
	}

	@Test
	public void testExtractMutationGene() {
		assertSame(virus.getGene("HIV1RT"), virus.extractMutationGene("RT:M184V"));
		assertNull(virus.extractMutationGene("RT"));
		assertThrows(InvalidMutationException.class, () -> virus.extractMutationGene("M184V"));
	}

	@Test
	public void testNewMutationSet() {
		var expected = virus.newMutationSet("RT:M41L,RT:M184V");
		var rt = virus.getGene("HIV1RT");
		assertEquals(expected, virus.newMutationSet(List.of("RT:M41L", "RT:M184V")));
		assertEquals(expected, virus.newMutationSet(rt, "M41L + 184V"));
		assertEquals(expected, virus.newMutationSet(rt, List.of("M41L", "M184V")));
		assertTrue(virus.newMutationSet(rt, (String) null).isEmpty());
	}

	@Test
	public void testGenotypes() {
		assertTrue(virus.getGenotypes().contains(virus.getGenotype("B")));
		assertTrue(virus.getGenotypes().contains(virus.getGenotypeUnknown()));
	}

	@Test
	public void testVirusIsSingleton() {
		assertEquals(virus, TestVirus.getInstance());
		assertTrue(!virus.equals(null));
		assertEquals("RT", virus.getGeneDisplay(virus.getGene("HIV1RT")));
	}

}

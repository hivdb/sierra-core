package edu.stanford.hivdb.viruses;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Set;
import java.util.concurrent.Callable;
import java.util.concurrent.CyclicBarrier;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.function.Function;
import java.util.stream.Collectors;

import org.junit.Test;

import edu.stanford.hivdb.mutations.Mutation.InvalidMutationException;
import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TestVirusDataLoader;
import edu.stanford.hivdb.testutils.TwoStrainVirus;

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

	/** Calls a getter in many threads, all of which must get the same object */
	private static <R> void assertLoadedOnce(Function<TestVirusDataLoader<TestVirus>, R> getter) throws Exception {
		int numThreads = 8;
		try (ExecutorService executor = Executors.newFixedThreadPool(numThreads)) {
			for (int round = 0; round < 5; round ++) {
				TestVirusDataLoader<TestVirus> loader = TestVirusDataLoader.create(virus, virus);
				CyclicBarrier barrier = new CyclicBarrier(numThreads);
				List<Callable<R>> tasks = Collections.nCopies(numThreads, () -> {
					barrier.await();
					return getter.apply(loader);
				});
				Set<R> results = Collections.newSetFromMap(new IdentityHashMap<>());
				for (Future<R> future : executor.invokeAll(tasks)) {
					results.add(future.get());
				}
				assertEquals(1, results.size());
			}
		}
	}

	@Test
	public void testFirstRequestsAtTheSameTime() throws Exception {
		assertLoadedOnce(loader -> loader.getGene("HIV1RT"));
		assertLoadedOnce(loader -> loader.getStrain("HIV1"));
		assertLoadedOnce(loader -> loader.getDrugClass("NRTI"));
		assertLoadedOnce(loader -> loader.getDrugResistAlgorithm("HIVDB_9.2"));
		assertLoadedOnce(loader -> loader.getGenotypeReferences());
		assertLoadedOnce(loader -> loader.getAlignmentConfig());
		assertLoadedOnce(loader -> loader.getSequenceAssemblers());
		assertLoadedOnce(loader -> loader.getAminoAcidPercents(virus.getMainStrain(), "all", "all"));
	}

	@Test
	public void testPreload() {
		virus.preload();
		TwoStrainVirus.getInstance().preload();
	}

}

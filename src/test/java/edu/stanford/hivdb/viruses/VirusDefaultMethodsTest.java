package edu.stanford.hivdb.viruses;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.lang.reflect.InvocationHandler;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Proxy;
import java.util.Collection;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.stream.Collectors;

import org.junit.Test;

import edu.stanford.hivdb.drugresistance.algorithm.DrugResistanceAlgorithm;
import edu.stanford.hivdb.mutations.GenePosition;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.testutils.SampleReads;
import edu.stanford.hivdb.testutils.TestVirus;

/** Tests the methods which a virus gets from the interface when it doesn't extend DefaultVirus */
public class VirusDefaultMethodsTest {

	private static final TestVirus base = TestVirus.getInstance();
	private static final Virus<TestVirus> virus = createVirus();

	/** Creates a virus which has the data of the test virus, but none of its overridden methods */
	@SuppressWarnings("unchecked")
	private static Virus<TestVirus> createVirus() {
		return (Virus<TestVirus>) Proxy.newProxyInstance(
			VirusDefaultMethodsTest.class.getClassLoader(),
			new Class<?>[] {Virus.class},
			(proxy, method, args) -> {
				if (method.isDefault()) {
					return InvocationHandler.invokeDefault(proxy, method, args);
				}
				try {
					return method.invoke(base, args);
				} catch (InvocationTargetException e) {
					throw e.getCause();
				}
			});
	}

	private static List<String> names(Collection<DrugResistanceAlgorithm<TestVirus>> algs) {
		return algs.stream().map(alg -> alg.getName()).collect(Collectors.toList());
	}

	@Test
	public void testStrainsAndGenes() {
		assertSame(base.getMainStrain(), virus.getStrain("HIV1"));
		assertThrows(NoSuchElementException.class, () -> virus.getStrain("HIV3"));
		assertEquals(virus.getAbstractGenes(), virus.getDefaultIncludedGenes());
		assertTrue(virus.getAbstractGenes().containsAll(List.of("CA", "PR", "RT", "IN")));
	}

	@Test
	public void testDrugClasses() {
		assertSame(base.getDrugClass("PI"), virus.getDrugClass("PI"));
		assertNull(virus.getDrugClass(null));
		assertNull(virus.getDrugClass("unknown"));
		assertSame(base.getDrug("3TC"), virus.getDrug("3TC"));
		assertEquals(base.getDrugs(base.getDrugClass("PI")), virus.getDrugs(base.getDrugClass("PI")));
	}

	@Test
	public void testGenotypes() {
		assertSame(base.getGenotype("B"), virus.getGenotype("B"));
		Exception exc = assertThrows(NullPointerException.class, () -> virus.getGenotype("unknown"));
		assertEquals("Genotype \"unknown\" not found", exc.getMessage());
		assertEquals(0.11, virus.getGenotypeUnknownThreshold(), 0);
		assertEquals(0.01, virus.getGenotypeMaxFallbackToSecondaryDistanceDiff(), 0);
	}

	@Test
	public void testMutationsOfDrugClass() {
		var nrti = base.getDrugClass("NRTI");
		MutationSet<TestVirus> m184v = base.newMutationSet("RT:M184V");
		assertEquals(m184v, virus.getDrugResistMutations(nrti).intersectsWith(m184v));
		assertEquals(m184v, virus.getSurveilDrugResistMutations(nrti).intersectsWith(m184v));
		assertEquals(m184v, virus.getRxSelectedMutations(nrti).intersectsWith(m184v));
	}

	@Test
	public void testMutationTypes() {
		assertEquals("Major", virus.getMutationType("Major").getName());
		assertEquals("Other", virus.getOtherMutationType().getName());
		Exception exc = assertThrows(NullPointerException.class, () -> virus.getMutationType("unknown"));
		assertEquals("Mutation type \"unknown\" not found", exc.getMessage());
		assertEquals(
			virus.getMutationTypePairs().size(),
			virus.getMutationTypePairs(base.getMainStrain()).size());
	}

	@Test
	public void testAlgorithms() {
		assertEquals(List.of("HIVDB_9.2", "HIVDB_9.8", "HIVDB_10.2"), names(virus.getDrugResistAlgorithmsByFamily("HIVDB")));
		assertEquals(List.of(), names(virus.getDrugResistAlgorithmsByFamily("unknown")));
		assertEquals("ANRS_34", virus.getDrugResistAlgorithm("ANRS_34").getName());
		assertEquals("ANRS_34", virus.getDrugResistAlgorithm("ANRS", "34").getName());
		assertEquals(
			List.of("HIVDB_10.2", "ANRS_34"),
			names(virus.getDrugResistAlgorithms(List.of("HIVDB_10.2", "ANRS_34"))));
		assertEquals("HIVDB_10.2", virus.getLatestDrugResistAlgorithm("HIVDB").getName());
	}

	@Test
	public void testPatientNumbers() {
		var strain = base.getMainStrain();
		var numbers = virus.getNumPatientsForAAPercents(strain);
		var expected = base.getNumPatientsForAAPercents(strain);
		assertEquals(expected.keySet(), numbers.keySet());
		var rt = strain.getGene("RT");
		assertEquals(virus.getMainSubtypes(strain), List.copyOf(numbers.get(rt).keySet()));
		assertTrue(numbers.get(rt).get("B")[0] > 1000);
		assertTrue(numbers.get(rt).get("B")[1] > 1000);
	}

	@Test
	public void testMutationPrevalence() {
		var genePos = new GenePosition<>(base.getGene("HIV1RT"), 184);
		assertEquals(
			base.getMutationPrevalence(genePos).size(),
			virus.getMutationPrevalence(genePos).size());
	}

	@Test
	public void testNoValidators() {
		// validators belong to a class, and none is registered for this one
		var reads = new SampleReads("PR").build();
		var muts = base.newMutationSet("RT:W88*");
		assertEquals(List.of(), virus.validateSequence(null, List.of("PR")));
		assertEquals(List.of(), virus.validateMutations(muts, List.of("RT")));
		assertEquals(List.of(), virus.validateSequenceReads(reads, List.of("RT")));

		virus.registerSequenceValidator((seq, genes) -> null);
		virus.registerMutationsValidator((set, genes) -> null);
		virus.registerSequenceReadsValidator((seqReads, genes) -> null);
		assertNull(virus.validateSequence(null, List.of("PR")));
		assertNull(virus.validateMutations(muts, List.of("RT")));
		assertNull(virus.validateSequenceReads(reads, List.of("RT")));
	}

}

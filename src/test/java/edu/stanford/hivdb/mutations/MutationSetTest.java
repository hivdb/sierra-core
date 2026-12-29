package edu.stanford.hivdb.mutations;
import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;
import edu.stanford.hivdb.testutils.TwoStrainVirus;

import static org.junit.Assert.*;

import java.util.ArrayList;
import java.util.List;

public class MutationSetTest {
	
	private static final TestVirus hiv = TestVirus.getInstance();
	private static final TwoStrainVirus hiv2 = TwoStrainVirus.getInstance();
	
	@Test
	public void testParseString() {
		MutationSet<TestVirus> mutSet = MutationSet.parseString(
				hiv,
				"RT215V");
		assertNotNull(mutSet);	
	}
	
	@Test
	public void testParseString2() {
		List<String> mutationList = new ArrayList<>();
		mutationList.add("RT215V");
		MutationSet<TestVirus> mutSet = MutationSet.parseString(
				hiv, mutationList);
		assertNotNull(mutSet);	
	}
	
	@Test
	public void testParseString3() {

		List<String> mutationList = new ArrayList<>();
		mutationList.add("L10V");
		MutationSet<TestVirus> mutSet = MutationSet.parseString(
				hiv.getGene("HIV1PR"),
				mutationList);
		
		assertNotNull(mutSet);
	}
	
	@Test
	public void testParseString4() {
		String formattedMuts = null;
		MutationSet<TestVirus> mutSet = MutationSet.parseString(
				hiv.getGene("HIV1PR"),
				formattedMuts);
		
		assertNotNull(mutSet);
		
		mutSet = MutationSet.parseString(
				hiv.getGene("HIV1PR"),
				"L10V,E35D,M36I,N37D,I54V,Q58E,I62IV,L63P,I64V,A71V,G73T,L90M");
		
		assertNotNull(mutSet);
	}
	
	@Test
	public void testParseString5() {
		// BiFunction
		String formattedMuts = null;
		MutationSet<TestVirus> mutSet = MutationSet.parseString(
				hiv.getGene("HIV1PR"),
				formattedMuts, null);
		
		assertNotNull(mutSet);
	}
	
	@Test(expected=NullPointerException.class)
	public void testParseString6() {
		// BiFunction
		List<String> mutationList = new ArrayList<>();
		mutationList.add("L10V");
		MutationSet<TestVirus> mutSet = MutationSet.parseString(
			null,
			mutationList, null);
				
		assertNotNull(mutSet);
	}
	
	@Test
	public void testConstructor() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertNotNull(mSet);
		
	}
	
	
	@Test
	public void testConstructor2() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		assertNotNull(mSet);
	}
	
	@Test
	public void testDisplayAmbiguities() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		assertTrue(mSet.displayAmbiguities() instanceof MutationSet);
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testAddAll() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.addAll(null);
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testAdd() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.add(null);
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testClear() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.clear();
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testRemoveAll() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.removeAll(null);
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testRetainAll() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.retainAll(null);
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testRemove() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.remove(null);
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testPollFirst() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.pollFirst();
		
	}
	
	@Test(expected=UnsupportedOperationException.class)
	public void testPollLast() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		mSet.pollLast();
		
	}
	
	@Test
	public void testMergeWith() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT67E"));
		
		assertNotNull(mSet.mergesWith(mutations));
	}
	
	@Test
	public void testMergeWith2() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		
		assertNotNull(mSet.mergesWith(hiv.parseMutationString("RT67E")));
	}

	@Test
	public void testIntersectsWith() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		List<Mutation<TestVirus>> mutations2 = new ArrayList<>();
		mutations2.add(hiv.parseMutationString("RT67E"));
		mutations2.add(hiv.parseMutationString("RT70Q"));
		
		assertNotNull(mSet.intersectsWith(mutations2));
	}
	
	@Test
	public void testIntersectsWith2() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		
		assertNotNull(mSet.intersectsWith(hiv.parseMutationString("RT67E")));
	}
	
	@Test
	public void testSubtractBy() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		List<Mutation<TestVirus>> mutations2 = new ArrayList<>();
		mutations2.add(hiv.parseMutationString("RT67E"));
		mutations2.add(hiv.parseMutationString("RT70Q"));
		
		assertNotNull(mSet.subtractsBy(mutations2));
	}
	
	@Test
	public void testSubtractBy2() {
		Mutation<TestVirus> mutation1 = hiv.parseMutationString("RT215V");
		Mutation<TestVirus> mutation2 = hiv.parseMutationString("RT215I");
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutation1, mutation2);
		
		
		assertNotNull(mSet.subtractsBy(hiv.parseMutationString("RT67E")));
	}
	
	@Test
	public void testFilterBy() {
		
	}
	
	@Test
	public void testFilterAndGroupBy() {
		
	}
	
	@Test
	public void testGroupBy() {
		
	}
	
	@Test
	public void testGroupByMutType() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertFalse(mSet.groupByMutType(hiv.getGene("HIV1RT")).isEmpty());
	}
	
	@Test
	public void testGetByMutType() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getByMutType(hiv.getMutationType("NNRTI")));
	}
	
	@Test
	public void testGroupByGene() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.groupByGene());
	}
	
	
	@Test
	public void testGetGeneMutations() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getGeneMutations(hiv.getGene("HIV1PR")));
	}
	
	@Test
	public void testGetInsertions() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getInsertions());
	}
	
	@Test
	public void testGetDeletions() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getDeletions());
	}
	
	@Test
	public void testGetStopCodonsCase1() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getStopCodons());
		assertTrue(mSet.getStopCodons().isEmpty());
	}

	@Test
	public void testGetStopCodonsCase2() {
		
		List<Mutation<TwoStrainVirus>> mutations = new ArrayList<>();
		mutations.add(hiv2.parseMutationString("RT215*"));
		mutations.add(hiv2.parseMutationString("RT67X:NNN"));
		
		MutationSet<TwoStrainVirus> mSet = new MutationSet<TwoStrainVirus>(mutations);
		MutationSet<TwoStrainVirus> stops = mSet.getStopCodons();
		assertNotNull(stops);
		assertFalse(stops.isEmpty());
		assertEquals(1, stops.size());
		assertTrue(stops.contains(mutations.get(0)));
		assertFalse(stops.contains(mutations.get(1)));
	}

	@Test
	public void testGetAmbiguousCodons() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		 // AHT is the codon for triggering isAmbiguous() returning true
		mutations.add(hiv.parseMutationString("RT123INT:AHT"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertEquals(
			new MutationSet<>(hiv.parseMutationString("RT123INT")),
			mSet.getAmbiguousCodons()
		);
	}
	
	@Test
	public void testGetUnusualMutations() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getUnusualMutations());
	}
	
	@Test
	public void testHighestMutPrevalences() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getHighestMutPrevalences());
	}

	@Test
	public void testGetAtDRPMutations() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getAtDRPMutations());
	}
	
	@Test
	public void testGetMutationTypes() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getMutationTypes(mSet));
	}
	
	@Test
	public void testGetTSMs() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getTSMs());
	}
	
	@Test
	public void testGetTSMs2() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getTSMs(hiv.getDrugClass("HIV1RT")));
	}
	
	@Test
	public void testGetDRMs() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getDRMs());
	}
	
	@Test
	public void testGetDRMs2() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getDRMs(hiv.getDrugClass("HIV1RT")));
	}
	
	@Test
	public void testGetSDRMs() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getSDRMs());
	}
	
	@Test
	public void testGetSDRMs2() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getSDRMs(hiv.getDrugClass("HIV1RT")));
	}
	
	@Test
	public void testGetApobecMutations() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getApobecMutations());
	}
	
	@Test
	public void testGetApobecDRMs() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getApobecDRMs());
	}
	
	@Test
	public void testGet() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		GenePosition<TestVirus> gp = new GenePosition<TestVirus>(hiv.getGene("HIV1RT"), 215);
		assertNotNull(mSet.get(gp));
	}
	
	@Test
	public void testGet2() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.get(hiv.getGene("HIV1RT"), 215));
	}

	@Test
	public void testGetSplitted() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getSplitted());
	}
	
	@Test
	public void testGetPositions() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getPositions());
	}

	@Test
	public void testHasInsertionAt() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertFalse(mSet.hasInsertionAt(hiv.getGene("HIV1RT"), 215));

		mutations.add(hiv.parseMutationString("RT216_"));
		
		mSet = new MutationSet<TestVirus>(mutations);
		assertTrue(mSet.hasInsertionAt(hiv.getGene("HIV1RT"), 216));
	}
	
	@Test
	public void testHasDeletionAt() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertFalse(mSet.hasInsertionAt(hiv.getGene("HIV1RT"), 215));

		mutations.add(hiv.parseMutationString("RT216-"));
		
		mSet = new MutationSet<TestVirus>(mutations);
		assertTrue(mSet.hasDeletionAt(hiv.getGene("HIV1RT"), 216));
	}
	
	@Test
	public void testHasSharedAAMutation() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertTrue(mSet.hasSharedAAMutation(hiv.parseMutationString("RT215V")));
	}
	
	@Test
	public void testHasSharedAAMutation2() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertTrue(mSet.hasSharedAAMutation(hiv.parseMutationString("RT215V"), true));
	}
	
	@Test
	public void testGetPrevalences() {
		
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		assertNotNull(mSet.getPrevalences());
	}
	
	@Test
	public void testJoin2() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertEquals(mSet.join("\t"), "D67N\tT215V");
	}

	@Test
	public void testJoin3() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertEquals(mSet.join('\t'), "D67N\tT215V");
	}
	
	@Test
	public void testJoin5() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertEquals(mSet.join(), "D67N,T215V");
	}
	
	@Test
	public void testToStringList() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertEquals(mSet.toStringList().size(), 2);
	}
	
	@Test
	public void testToASIFormat() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertEquals(mSet.toASIFormat().size(), 2);
	}
	
	@Test
	public void testCompareTo() {
		List<Mutation<TestVirus>> mutations = new ArrayList<>();
		mutations.add(hiv.parseMutationString("RT215V"));
		mutations.add(hiv.parseMutationString("RT67N"));
		
		MutationSet<TestVirus> mSet = new MutationSet<TestVirus>(mutations);
		
		assertTrue(mSet.compareTo(mSet) == 0);
		
		List<Mutation<TestVirus>> mutations2 = new ArrayList<>();
		mutations2.add(hiv.parseMutationString("RT66N"));
		
		MutationSet<TestVirus> mSet2 = new MutationSet<TestVirus>(mutations2);
		
		assertTrue(mSet.compareTo(mSet2) > 0);
	}

	@Test
	public void testCount() {
		// a deletion of continuous positions counts once
		MutationSet<TestVirus> muts = hiv.newMutationSet(
			"RT:T69del,RT:K70del,RT:M41L,RT:D67del,RT:M184VI,PR:L90M");
		assertEquals(5L, (long) hiv.newMutationSet("RT:M41L,RT:M184VI,RT:T69del,RT:K70del,PR:L90M").count());
		assertEquals(2L, (long) muts.countIf(Mutation::isDeletion));
		assertEquals(0L, (long) muts.countIf(Mutation::hasStop));
	}

	@Test
	public void testFilterByAbstractGene() {
		MutationSet<TestVirus> muts = hiv.newMutationSet("RT:M184VI,PR:L90M");
		assertEquals(hiv.newMutationSet("RT:M184VI"), muts.getGeneMutations("RT"));
		assertEquals(hiv.newMutationSet("RT:M184VI"), muts.getGeneMutationsNoSplit("RT"));
	}

}

package edu.stanford.hivdb.viruses;

import static org.junit.Assert.assertEquals;

import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;

import edu.stanford.hivdb.testutils.TestVirus;

public class DefaultMutationsValidatorTest {

	private static final TestVirus virus = TestVirus.getInstance();

	private static List<String> validate(String mutations, String... genes) {
		return virus.validateMutations(virus.newMutationSet(mutations), List.of(genes)).stream()
			.map(Object::toString)
			.collect(Collectors.toList());
	}

	@Test
	public void testNoStopCodon() {
		assertEquals(List.of(), validate("RT:M41L, PR:L90M", "PR", "RT"));
	}

	@Test
	public void testOneStopCodonPerGene() {
		assertEquals(
			List.of(
				"WARNING: There is one stop codon in PR: PR:W42*.",
				"WARNING: There is one stop codon in RT: RT:W88*."),
			validate("RT:W88*, PR:W42*", "PR", "RT"));
	}

	@Test
	public void testManyStopCodons() {
		assertEquals(
			List.of("SEVERE_WARNING: There are 2 stop codons in RT: RT:W71*, RT:W88*."),
			validate("RT:W88*, RT:W71*", "PR", "RT"));
	}

	@Test
	public void testStopCodonInOtherGene() {
		assertEquals(List.of(), validate("RT:W88*", "PR"));
	}

}

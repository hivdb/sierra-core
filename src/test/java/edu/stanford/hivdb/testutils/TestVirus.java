package edu.stanford.hivdb.testutils;

import java.util.Collection;
import java.util.List;

import edu.stanford.hivdb.drugresistance.algorithm.DrugResistanceAlgorithm;
import edu.stanford.hivdb.mutations.AminoAcidPercents;
import edu.stanford.hivdb.mutations.CodonPercents;
import edu.stanford.hivdb.viruses.DefaultVirus;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.Virus;
import edu.stanford.hivdb.viruses.VirusDataLoader;

/** A virus with one strain, for the tests: a small copy of HIV-1 */
public class TestVirus extends DefaultVirus<TestVirus> implements TestVirusDataLoader.Settings {

	static {
		Virus.registerInstance(new TestVirus());
	}

	public static TestVirus getInstance() {
		return Virus.getInstance(TestVirus.class);
	}

	private TestVirus() {}

	@Override
	public String getFolder() { return "hiv1"; }

	@Override
	public String getMainStrainName() { return "HIV1"; }

	@Override
	public String getGeneNames() { return "CA|PR|RT|IN"; }

	@Override
	protected VirusDataLoader<TestVirus> getVirusDataLoader() {
		return TestVirusDataLoader.create(this, this);
	}

	@Override
	public AminoAcidPercents<TestVirus> getMainAminoAcidPercents(Strain<TestVirus> strain) {
		return getAminoAcidPercents(strain, "all", "all");
	}

	@Override
	public CodonPercents<TestVirus> getMainCodonPercents(Strain<TestVirus> strain) {
		return getCodonPercents(strain, "all", "all");
	}

	@Override
	public DrugResistanceAlgorithm<TestVirus> getDefaultDrugResistAlgorithm() {
		return getLatestDrugResistAlgorithm("HIVDB");
	}

	@Override
	public Collection<String> getDefaultIncludedGenes() {
		return List.of("PR", "RT", "IN");
	}

	@Override
	public Double getGenotypeUnknownThreshold() {
		return 0.11;
	}

	@Override
	public Double getGenotypeMaxFallbackToSecondaryDistanceDiff() {
		return 0.01;
	}

}

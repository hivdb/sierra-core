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

/** A virus with two strains, for the tests: a small copy of HIV-2 */
public class TwoStrainVirus extends DefaultVirus<TwoStrainVirus> implements TestVirusDataLoader.Settings {

	static {
		Virus.registerInstance(new TwoStrainVirus());
	}

	public static TwoStrainVirus getInstance() {
		return Virus.getInstance(TwoStrainVirus.class);
	}

	private Integer genotypeMinOverlap = null;

	private TwoStrainVirus() {}

	/** Changes a setting, which a test has to set back to null */
	public void setGenotypeMinOverlap(Integer value) { genotypeMinOverlap = value; }

	@Override
	public Integer getGenotypeMinOverlap() { return genotypeMinOverlap; }

	@Override
	public String getFolder() { return "hiv2"; }

	@Override
	public String getMainStrainName() { return "HIV2A"; }

	@Override
	public String getGeneNames() { return "PR|RT|IN"; }

	@Override
	protected VirusDataLoader<TwoStrainVirus> getVirusDataLoader() {
		return TestVirusDataLoader.create(this, this);
	}

	@Override
	public AminoAcidPercents<TwoStrainVirus> getMainAminoAcidPercents(Strain<TwoStrainVirus> strain) {
		return getAminoAcidPercents(strain, "all", "all");
	}

	@Override
	public CodonPercents<TwoStrainVirus> getMainCodonPercents(Strain<TwoStrainVirus> strain) {
		return getCodonPercents(strain, "all", "all");
	}

	@Override
	public DrugResistanceAlgorithm<TwoStrainVirus> getDefaultDrugResistAlgorithm() {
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

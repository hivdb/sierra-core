/*

	Copyright (C) 2019-2020 Stanford HIVDB team

	This file is part of Sierra.

	Sierra is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	Sierra is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with Sierra.  If not, see <https://www.gnu.org/licenses/>.
*/

package edu.stanford.hivdb.viruses;

import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.SortedSet;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.stream.Collectors;

import com.google.common.collect.Streams;

import edu.stanford.hivdb.comments.ConditionalComments;
import edu.stanford.hivdb.drugresistance.algorithm.DrugResistanceAlgorithm;
import edu.stanford.hivdb.drugs.Drug;
import edu.stanford.hivdb.drugs.DrugClass;
import edu.stanford.hivdb.genotypes.Genotype;
import edu.stanford.hivdb.genotypes.GenotypeReference;
import edu.stanford.hivdb.genotypes.Genotyper;
import edu.stanford.hivdb.mutations.AminoAcidPercent;
import edu.stanford.hivdb.mutations.AminoAcidPercents;
import edu.stanford.hivdb.mutations.CodonPercents;
import edu.stanford.hivdb.mutations.GenePosition;
import edu.stanford.hivdb.mutations.Mutation;
import edu.stanford.hivdb.mutations.MutationPrevalence;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.mutations.MutationType;
import edu.stanford.hivdb.mutations.MutationTypePair;
import edu.stanford.hivdb.mutations.MutationsValidator;
import edu.stanford.hivdb.seqreads.SequenceReadsAssembler;
import edu.stanford.hivdb.seqreads.SequenceReads;
import edu.stanford.hivdb.seqreads.SequenceReadsValidator;
import edu.stanford.hivdb.sequences.AlignedSequence;
import edu.stanford.hivdb.sequences.AlignmentConfig;
import edu.stanford.hivdb.sequences.Aligner;
import edu.stanford.hivdb.sequences.SequenceAssembler;
import edu.stanford.hivdb.sequences.SequenceValidator;
import edu.stanford.hivdb.utilities.AssertUtils;
import edu.stanford.hivdb.utilities.ValidationResult;

/**
 * A virus: its strains, genes, drugs, algorithms and other data. Each virus
 * is a singleton.
 *
 * @param <VirusT> the virus
 */
public interface Virus<VirusT extends Virus<VirusT>> {

	public static final Map<String, Virus<?>> singletons = Collections.synchronizedMap(new HashMap<>());
	public static final Map<String, Virus<?>> singletonByClassName = Collections.synchronizedMap(new HashMap<>());
	public static final Map<String, SequenceValidator<?>> sequenceValidators = Collections.synchronizedMap(new HashMap<>());
	public static final Map<String, MutationsValidator<?>> mutationsValidators = Collections.synchronizedMap(new HashMap<>());
	public static final Map<String, SequenceReadsValidator<?>> sequenceReadsValidators = Collections.synchronizedMap(new HashMap<>());

	public static void registerInstance(Virus<?> singleton) {
		singletons.put(singleton.getName(), singleton);
		singletonByClassName.put(singleton.getClass().getName(), singleton);
	}

	public static Virus<?> getInstance(String name) {
		return singletons.get(name);
	}

	public static <VirusT extends Virus<VirusT>> VirusT getInstance(Class<VirusT> klass) {
		return klass.cast(singletonByClassName.get(klass.getName()));
	}

	public String getName();

	public Collection<Strain<VirusT>> getStrains();

	/**
	 * Returns a strain by name.
	 *
	 * @param name the name
	 * @return the strain
	 */
	public default Strain<VirusT> getStrain(String name) {
		return AssertUtils.notNull(
			getStrains()
			.stream()
			.filter(s -> s.getName().equals(name))
			.findFirst().get(),
			"Strain \"%s\" not found", name
		);
	}

	public Collection<Gene<VirusT>> getGenes(Strain<VirusT> strain);

	public Gene<VirusT> getGene(String name);

	/** Returns the names of the genes of all strains, without the strain. */
	public default Collection<String> getAbstractGenes() {
		Set<String> absGenes = new LinkedHashSet<>();
		for (Strain<VirusT> strain : getStrains()) {
			for (Gene<VirusT> gene : strain.getGenes()) {
				absGenes.add(gene.getAbstractGene());
			}
		}
		return absGenes;
	}

	public default Collection<String> getDefaultIncludedGenes() {
		return getAbstractGenes();
	}

	public Collection<DrugClass<VirusT>> getDrugClasses();

	public Map<String, DrugClass<VirusT>> getDrugClassSynonymMap();

	public default DrugClass<VirusT> getDrugClass(String name) {
		if (name == null) {
			return null;
		}
		return getDrugClassSynonymMap().get(name);
	}

	public Collection<Drug<VirusT>> getDrugs();

	public Map<String, Drug<VirusT>> getDrugSynonymMap();

	/**
	 * Returns the drugs of a drug class.
	 *
	 * @param drugClass the drug class
	 * @return the drugs
	 */
	public default Collection<Drug<VirusT>> getDrugs(DrugClass<VirusT> drugClass) {
		return (
			getDrugs()
			.stream()
			.filter(d -> d.getDrugClass() == drugClass)
			.collect(Collectors.toList())
		);
	}

	public default Drug<VirusT> getDrug(String name) {
		return getDrugSynonymMap().get(name);
	}

	public Collection<Genotype<VirusT>> getGenotypes();

	/**
	 * Returns a genotype by its index name.
	 *
	 * @param name the name
	 * @return the genotype, or null
	 */
	public default Genotype<VirusT> getGenotype(String name) {
		for (Genotype<VirusT> gt : getGenotypes()) {
			if (gt.getIndexName().equals(name)) {
				return gt;
			}
		}
		throw new NullPointerException(String.format("Genotype \"%s\" not found", name));
	}

	public Genotype<VirusT> getGenotypeUnknown();

	public Genotyper<VirusT> getGenotyper();

	public List<GenotypeReference<VirusT>> getGenotypeReferences();

	public default Double getGenotypeUnknownThreshold() {
		return 0.11;
	}

	/**
	 * Minimum number of bases to compare with a genotype reference which has no
	 * data for some positions (written as `.`).
	 *
	 * These positions are not compared. When fewer bases than this are left, the
	 * reference doesn't match, because a few bases can be the same by chance.
	 */
	public default Integer getGenotypeMinOverlap() {
		return 100;
	}

	public default Double getGenotypeMaxFallbackToSecondaryDistanceDiff() {
		return 0.01;
	}

	public Strain<VirusT> getMainStrain();

	public Gene<VirusT> extractMutationGene(String mutText);

	/**
	 * Returns the genes of mutations given as text.
	 *
	 * @param mutations the mutations as text
	 * @return the genes
	 */
	public default SortedSet<Gene<VirusT>> extractMutationGenes(Collection<String> mutations) {
		int numGenes = getAbstractGenes().size();
		SortedSet<Gene<VirusT>> knownGenes = new TreeSet<>();
		for (String mutText : mutations) {
			Gene<VirusT> gene = extractMutationGene(mutText);
			if (gene == null) {
				// silently skip invalid gene
				continue;
			}
			knownGenes.add(gene);
			if (knownGenes.size() == numGenes) {
				break;
			}
		}
		return knownGenes;
	}

	public Mutation<VirusT> parseMutationString(Gene<VirusT> defaultGene, String mutText);

	public Mutation<VirusT> parseMutationString(String mutText);

	public MutationSet<VirusT> newMutationSet(String formattedMuts);

	public MutationSet<VirusT> newMutationSet(Collection<String> formattedMuts);

	public MutationSet<VirusT> newMutationSet(Gene<VirusT> defaultGene, String formattedMuts);

	public MutationSet<VirusT> newMutationSet(Gene<VirusT> defaultGene, Collection<String> formattedMuts);

	public Map<DrugClass<VirusT>, MutationSet<VirusT>> getDrugResistMutations();

	public default MutationSet<VirusT> getDrugResistMutations(DrugClass<VirusT> drugClass) {
		return getDrugResistMutations().get(drugClass);
	}

	public Map<DrugClass<VirusT>, MutationSet<VirusT>> getSurveilDrugResistMutations();

	public default MutationSet<VirusT> getSurveilDrugResistMutations(DrugClass<VirusT> drugClass) {
		return getSurveilDrugResistMutations().get(drugClass);

	}

	public Map<DrugClass<VirusT>, MutationSet<VirusT>> getRxSelectedMutations();

	public default MutationSet<VirusT> getRxSelectedMutations(DrugClass<VirusT> drugClass) {
		return getRxSelectedMutations().get(drugClass);
	}

	public MutationSet<VirusT> getApobecMutations();

	public MutationSet<VirusT> getApobecDRMs();

	public AminoAcidPercents<VirusT> getAminoAcidPercents(Strain<VirusT> strain, String treatment, String subtype);

	public AminoAcidPercents<VirusT> getMainAminoAcidPercents(Strain<VirusT> strain);

	public CodonPercents<VirusT> getCodonPercents(Strain<VirusT> strain, String treatment, String subtype);

	public CodonPercents<VirusT> getMainCodonPercents(Strain<VirusT> strain);

	public Collection<MutationType<VirusT>> getMutationTypes();

	/**
	 * Returns a mutation type by name.
	 *
	 * @param mutTypeText the name
	 * @return the mutation type, or null
	 */
	public default MutationType<VirusT> getMutationType(String mutTypeText) {
		for (MutationType<VirusT> mtype : getMutationTypes()) {
			if (mtype.getName().equals(mutTypeText)) {
				return mtype;
			}
		}
		throw new NullPointerException(String.format("Mutation type \"%s\" not found", mutTypeText));
	}

	public default MutationType<VirusT> getOtherMutationType() {
		return getMutationType("Other");
	}

	public Collection<MutationTypePair<VirusT>> getMutationTypePairs();

	/**
	 * Returns the mutation types of positions of a strain.
	 *
	 * @param strain the strain
	 * @return the mutation types
	 */
	public default Collection<MutationTypePair<VirusT>> getMutationTypePairs(Strain<VirusT> strain) {
		return (
			getMutationTypePairs()
			.stream()
			.filter(mtp -> mtp.getStrain() == strain)
			.collect(Collectors.toList())
		);
	}
	public default Map<Gene<VirusT>, Map<String, Integer[]>> getNumPatientsForAAPercents(Strain<VirusT> strain) {
		return defaultGetNumPatientsForAAPercents(strain);
	}

	/**
	 * Returns the number of untreated and treated patients of the prevalence
	 * data, by gene and subtype.
	 *
	 * @param strain the strain
	 * @return the numbers of patients
	 */
	public default Map<Gene<VirusT>, Map<String, Integer[]>> defaultGetNumPatientsForAAPercents(Strain<VirusT> strain) {
		List<String> mainSubtypes = getMainSubtypes(strain);
		Map<Gene<VirusT>, Map<String, Integer[]>> aaPcntsNumPatients = new LinkedHashMap<>();
		String[] treatments = new String[] {"naive", "art"};
		for (Gene<VirusT> gene : strain.getGenes()) {
			Map<String, Integer[]> geneNumPatients = new LinkedHashMap<>();
			for (String subtype : mainSubtypes) {
				geneNumPatients.put(subtype, new Integer[] {0, 0});
				for (int i = 0; i < 2; i ++) {
					String rx = treatments[i];
					AminoAcidPercents<VirusT> aaPcnts = getAminoAcidPercents(strain, rx, subtype);
					int max = aaPcnts.get()
						.stream()
						.filter(ap -> ap.getGene() == gene)
						.mapToInt(ap -> ap.getTotal())
						.max()
						.orElseGet(() -> 0);
					geneNumPatients.get(subtype)[i] = max;
				}
			}
			aaPcntsNumPatients.put(gene, geneNumPatients);
		}
		return aaPcntsNumPatients;
	}

	public List<String> getMainSubtypes(Strain<VirusT> strain);

	public Collection<DrugResistanceAlgorithm<VirusT>> getDrugResistAlgorithms();

	/**
	 * Returns the algorithms of a family.
	 *
	 * @param family the family, such as "HIVDB"
	 * @return the algorithms
	 */
	public default Collection<DrugResistanceAlgorithm<VirusT>> getDrugResistAlgorithmsByFamily(String family) {
		return (
			getDrugResistAlgorithms()
			.stream()
			.filter(dra -> dra.getFamily().equals(family))
			.collect(Collectors.toList())
		);
	}

	/**
	 * Returns an algorithm by name.
	 *
	 * @param name the name
	 * @return the algorithm
	 */
	public default DrugResistanceAlgorithm<VirusT> getDrugResistAlgorithm(String name) {
		return AssertUtils.notNull(
			getDrugResistAlgorithms()
			.stream()
			.filter(dra -> dra.getName().equals(name))
			.findFirst()
			.get(),
			"Unable to locate algorithm %s", name
		);
	}

	/**
	 * Returns an algorithm by family and version.
	 *
	 * @param family the family
	 * @param version the version
	 * @return the algorithm
	 */
	public default DrugResistanceAlgorithm<VirusT> getDrugResistAlgorithm(String family, String version) {
		return AssertUtils.notNull(
			getDrugResistAlgorithms()
			.stream()
			.filter(dra -> dra.getFamily().equals(family) && dra.getVersion().equals(version))
			.findFirst()
			.get(),
			"Unable to locate algorithm %s_%s", family, version
		);
	}

	/**
	 * Returns algorithms by name.
	 *
	 * @param algorithmNames the names
	 * @return the algorithms
	 */
	public default Collection<DrugResistanceAlgorithm<VirusT>> getDrugResistAlgorithms(Collection<String> algorithmNames) {
		return (
			algorithmNames.stream()
			.map(name -> getDrugResistAlgorithm(name))
			.collect(Collectors.toList())
		);
	}

	public DrugResistanceAlgorithm<VirusT> getDefaultDrugResistAlgorithm();

	public default DrugResistanceAlgorithm<VirusT> getLatestDrugResistAlgorithm(String family) {
		return Streams.findLast(
			getDrugResistAlgorithmsByFamily(family)
			.stream()
		).get();
	}

	public default List<MutationPrevalence<VirusT>> getMutationPrevalence(GenePosition<VirusT> genePos) {
		return defaultGetMutationPrevalence(genePos);
	}

	/**
	 * Returns the prevalence of the amino acids of a position by subtype.
	 *
	 * @param genePos the position
	 * @return the prevalence of each amino acid and subtype
	 */
	public default List<MutationPrevalence<VirusT>> defaultGetMutationPrevalence(GenePosition<VirusT> genePos) {
		Strain<VirusT> strain = genePos.getStrain();
		List<String> mainSubtypes = getMainSubtypes(strain);
		List<MutationPrevalence<VirusT>> mutPrevs = new ArrayList<>();
		for (String subtype : mainSubtypes) {
			Map<Character, List<AminoAcidPercent<VirusT>>> naiveSubtypeAAPcnts = new TreeMap<>();
			Map<Character, List<AminoAcidPercent<VirusT>>> artSubtypeAAPcnts = new TreeMap<>();
			for (String rx : new String[] {"naive", "art"}) {
				Map<Character, List<AminoAcidPercent<VirusT>>> subtypeAAPcnts;
				if (rx.equals("naive")) {
					subtypeAAPcnts = naiveSubtypeAAPcnts;
				}
				else {
					subtypeAAPcnts = artSubtypeAAPcnts;
				}
				for (
					AminoAcidPercent<VirusT> aaPcnt :
					getAminoAcidPercents(strain, rx, subtype).get(genePos)
				) {
					char aa = aaPcnt.getAA();
					char ref = aaPcnt.getRefChar();
					if (aa == ref) {
						continue;
					}
					if (!subtypeAAPcnts.containsKey(aa)) {
						subtypeAAPcnts.put(aa, new ArrayList<>());
					}
					subtypeAAPcnts.get(aa).add(aaPcnt);
				}
			}
			for (char aa : naiveSubtypeAAPcnts.keySet()) {
				List<AminoAcidPercent<VirusT>> naiveRxAAPcnts = naiveSubtypeAAPcnts.get(aa);
				AminoAcidPercent<VirusT> naiveAAPcnt = naiveRxAAPcnts.get(0);
				List<AminoAcidPercent<VirusT>> artRxAAPcnts = artSubtypeAAPcnts.get(aa);
				AminoAcidPercent<VirusT> artAAPcnt = artRxAAPcnts.get(0);
				if (naiveAAPcnt.getPercent() < 0.0001 && artAAPcnt.getPercent() < 0.0001) {
					// AA prevalence must be greater than 0.01%
					continue;
				}
				mutPrevs.add(new MutationPrevalence<>(subtype, naiveAAPcnt, artAAPcnt));
			}
		}
		if (mutPrevs.stream().anyMatch(mp -> (
			mp.getFrequencyNaive() > 0 || mp.getFrequencyTreated() > 0 ||
			mp.getPercentageNaive() >= 0.0001 || mp.getPercentageTreated() >= 0.0001))
		) {
			return Collections.unmodifiableList(mutPrevs);
		}
		return Collections.emptyList();
	}

	public ConditionalComments<VirusT> getConditionalComments();

	public default void registerSequenceValidator(SequenceValidator<VirusT> validator) {
		sequenceValidators.put(this.getClass().getName(), validator);
	}

	/**
	 * Checks an aligned sequence with the validator of this virus.
	 *
	 * @param alignedSeq the aligned sequence
	 * @param includeGenes the genes to check
	 * @return the validation messages
	 */
	public default List<ValidationResult> validateSequence(
		AlignedSequence<VirusT> alignedSeq,
		Collection<String> includeGenes
	) {
		String className = this.getClass().getName();
		if (sequenceValidators.containsKey(className)) {
			@SuppressWarnings("unchecked")
			SequenceValidator<VirusT> validator = (SequenceValidator<VirusT>) sequenceValidators.get(this.getClass().getName());
			return validator.validate(alignedSeq, includeGenes);
		}
		else {
			return Collections.emptyList();
		}
	}

	public default void registerMutationsValidator(MutationsValidator<VirusT> validator) {
		mutationsValidators.put(this.getClass().getName(), validator);
	}

	/**
	 * Checks mutations with the validator of this virus.
	 *
	 * @param mutations the mutations
	 * @param includeGenes the genes to check
	 * @return the validation messages
	 */
	public default List<ValidationResult> validateMutations(
		MutationSet<VirusT> mutations,
		Collection<String> includeGenes
	) {
		String className = this.getClass().getName();
		if (mutationsValidators.containsKey(className)) {
			@SuppressWarnings("unchecked")
			MutationsValidator<VirusT> validator = (MutationsValidator<VirusT>) mutationsValidators.get(this.getClass().getName());
			return validator.validate(mutations, includeGenes);
		}
		else {
			return Collections.emptyList();
		}
	}

	public default void registerSequenceReadsValidator(SequenceReadsValidator<VirusT> validator) {
		sequenceReadsValidators.put(this.getClass().getName(), validator);
	}

	/**
	 * Checks sequence reads with the validator of this virus.
	 *
	 * @param seqReads the sequence reads
	 * @param includeGenes the genes to check
	 * @return the validation messages
	 */
	public default List<ValidationResult> validateSequenceReads(
		SequenceReads<VirusT> seqReads,
		Collection<String> includeGenes
	) {
		String className = this.getClass().getName();
		if (sequenceReadsValidators.containsKey(className)) {
			@SuppressWarnings("unchecked")
			SequenceReadsValidator<VirusT> validator =
				(SequenceReadsValidator<VirusT>) sequenceReadsValidators.get(this.getClass().getName());
			return validator.validate(seqReads, includeGenes);
		}
		else {
			return Collections.emptyList();
		}
	}

	public AlignmentConfig<VirusT> getAlignmentConfig();

	/**
	 * Loads the data which most requests need, so that the first requests after
	 * a start don't have to wait for it. Services call this when they start.
	 */
	public default void preload() {
		for (Strain<VirusT> strain : getStrains()) {
			strain.getDrugClasses();
			strain.getSequenceAssembler();
			strain.getSequenceReadsAssembler();
			getMainAminoAcidPercents(strain);
			getMainSubtypes(strain);
			for (Gene<VirusT> gene : strain.getGenes()) {
				gene.getDrugClasses();
				gene.getMutationTypes();
				for (int pos = 1; pos <= gene.getAASize(); pos ++) {
					getMutationPrevalence(new GenePosition<>(gene, pos));
				}
			}
		}
		getDrugs();
		getDrugResistAlgorithms();
		getDrugResistMutations();
		getSurveilDrugResistMutations();
		getRxSelectedMutations();
		getApobecMutations();
		getApobecDRMs();
		getMutationTypePairs();
		getConditionalComments();
		getGenotypes();
		getGenotyper();
		Aligner.getInstance(getMainStrain().getVirusInstance());
	}

	public default VirusGraphQLExtension getVirusGraphQLExtension() {
		return DefaultVirusGraphQLExtension.getInstance();
	}

	SequenceAssembler<VirusT> getSequenceAssembler(Strain<VirusT> strain);
	SequenceReadsAssembler<VirusT> getSequenceReadsAssembler(Strain<VirusT> strain);

	public String getGeneDisplay(String geneName);
	public String getGeneDisplay(Gene<VirusT> gene);

}

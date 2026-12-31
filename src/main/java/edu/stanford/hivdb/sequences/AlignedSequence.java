/*

	Copyright (C) 2017-2020 Stanford HIVDB team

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

package edu.stanford.hivdb.sequences;

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import java.util.Collections;


import edu.stanford.hivdb.genotypes.BoundGenotype;
import edu.stanford.hivdb.genotypes.GenotypeResult;
import edu.stanford.hivdb.mutations.FrameShift;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.utilities.ValidationResult;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.Virus;

/**
 * A sequence aligned to the reference: its aligned genes, mutations and
 * quality.
 */
public class AlignedSequence<VirusT extends Virus<VirusT>> implements WithSequenceStat<VirusT> {

	private final Strain<VirusT> strain;
	private final Sequence inputSequence;
	private final List<SequencePart> repairedParts;
	private final List<AlignmentMessage> alignmentMessages;

	private List<ValidationResult> validationResults;
	private final Map<Gene<VirusT>, AlignedGeneSeq<VirusT>> alignedGeneSequenceMap;
	private final Map<Gene<VirusT>, String> discardedGenes;
	private MutationSet<VirusT> mutations;
	private MutationSet<VirusT> sequencedMutations;
	private GenotypeResult<VirusT> genotypeResult;
	private Double mixtureRate;
	private transient List<FrameShift<VirusT>> frameShifts;
	private final Boolean isReverseComplement;
	private final Boolean isEmpty;
	private transient Integer numMatchedNAs;
	private transient VirusT virusInstance;

	// private static final Logger LOGGER = LogManager.getLogger();

	/**
	 * Creates an aligned sequence.
	 *
	 * @param strain the strain
	 * @param unalignedSequence the input sequence
	 * @param alignedGeneSequenceMap the aligned genes
	 * @param discardedGenes the genes which were left out, with the reason
	 * @param sequenceReversed whether the input was the reverse complement
	 * @param alignmentMessages messages of the aligner
	 */
	public AlignedSequence(
			final Strain<VirusT> strain,
			final Sequence unalignedSequence,
			final Map<Gene<VirusT>, AlignedGeneSeq<VirusT>> alignedGeneSequenceMap,
			final Map<Gene<VirusT>, String> discardedGenes,
			final boolean sequenceReversed,
			final List<AlignmentMessage> alignmentMessages) {
		inputSequence = unalignedSequence.getSubmitted();
		repairedParts = unalignedSequence.getRepairedParts();
		this.strain = strain;
		this.virusInstance = strain.getVirusInstance();
		this.alignedGeneSequenceMap = alignedGeneSequenceMap;
		this.discardedGenes = discardedGenes;
		this.alignmentMessages = alignmentMessages;
		isReverseComplement = sequenceReversed;
		isEmpty = alignedGeneSequenceMap.isEmpty();
		numMatchedNAs = null;
	}

	public boolean isEmpty() {
		return isEmpty;
	}

	public Strain<VirusT> getStrain() {
		return strain;
	}

	public boolean isReverseComplement() {
		return isReverseComplement;
	}

	public Map<Gene<VirusT>, AlignedGeneSeq<VirusT>> getAlignedGeneSequenceMap() {
		return alignedGeneSequenceMap;
	}

	public List<AlignmentMessage> getAlignmentMessages() {
		return alignmentMessages;
	}

	/**
	 * Return an instance of AlignedGeneSeq for giving gene or
	 * {@code null} if the instance doesn't exist.
	 *
	 * @param gene the gene to be fetched
	 * @return corresponding instance of AlignedGeneSeq
	 */
	public AlignedGeneSeq<VirusT> getAlignedGeneSequence(Gene<VirusT> gene) {
		return alignedGeneSequenceMap.get(gene);
	}

	public AlignedGeneSeq<VirusT> getAlignedGeneSequence(String abstractGene) {
		Gene<VirusT> gene = strain.getGene(abstractGene);
		return alignedGeneSequenceMap.get(gene);
	}

	/**
	 * Returns the aligned sequences of some genes, in the given order.
	 *
	 * @param genes the names of the genes
	 * @return the aligned genes
	 */
	public List<AlignedGeneSeq<VirusT>> getAlignedGeneSequences(Collection<String> genes) {
		return Collections.unmodifiableList(
			genes.stream()
				.map(geneText -> strain.getGene(geneText))
				.filter(gene -> alignedGeneSequenceMap.containsKey(gene))
				.map(gene -> alignedGeneSequenceMap.get(gene))
				.collect(Collectors.toList())
		);
	}

	public List<AlignedGeneSeq<VirusT>> getAlignedGeneSequences() {
		return Collections.unmodifiableList(
			new ArrayList<>(alignedGeneSequenceMap.values()));
	}

	/**
	 * Returns the input sequence. If parts of it were joined incorrectly, this
	 * is the sequence as it was submitted, so that its text and its hashes can be
	 * matched. The positions of the aligned genes refer to the repaired sequence,
	 * see {@link #getRepairedParts()}.
	 */
	public Sequence getInputSequence() {
		return inputSequence;
	}

	/**
	 * Returns how the input sequence was repaired before the alignment.
	 *
	 * @return the parts of the input sequence in their correct order; empty if
	 * the sequence was not repaired
	 */
	public List<SequencePart> getRepairedParts() {
		return repairedParts;
	}

	public List<Gene<VirusT>> getAvailableGenes() {
		return new ArrayList<>(alignedGeneSequenceMap.keySet());
	}

	public List<ValidationResult> getValidationResults(Collection<String> includeGenes) {
		return (
			strain.getVirusInstance()
			.validateSequence(this, includeGenes)
		);
	}

	/** Checks the sequence (quality and coverage) in all genes. */
	public List<ValidationResult> getValidationResults() {
		if (validationResults == null) {
			Virus<VirusT> virusIns = strain.getVirusInstance();
			validationResults = getValidationResults(virusIns.getAbstractGenes());
		}
		return validationResults;
	}

	public Map<Gene<VirusT>, String> getDiscardedGenes() {
		return discardedGenes;
	}

	public String getAssembledAlignment(boolean strictAlign) {
		return getAssembledAlignment(strain, strictAlign);
	}

	/**
	 * Assembles the aligned sequence for a strain.
	 *
	 * @param targetStrain the strain
	 * @param strictAlign put gaps where the sequence has deletions, and leave out insertions
	 * @return the assembled sequence
	 */
	public String getAssembledAlignment(Strain<VirusT> targetStrain, boolean strictAlign) {
		return targetStrain
			.getSequenceAssembler()
			.assemble(
				/* alignedSeq = */this,
				/* utrLookup = */Collections.emptyMap(),
				strictAlign
			);
	}

	/** Returns the mutations of all genes. */
	public MutationSet<VirusT> getMutations() {
		if (mutations == null) {
			mutations = new MutationSet<>();
			alignedGeneSequenceMap.values()
				.stream()
				.forEach(geneSeq -> {
					mutations = mutations.mergesWith(geneSeq.getMutations());
				});
		}
		return mutations;
	}

	@Override
	public MutationSet<VirusT> getSequencedMutations() {
		if (sequencedMutations == null) {
			sequencedMutations = new MutationSet<>();
			alignedGeneSequenceMap.values()
				.stream()
				.forEach(geneSeq -> {
					sequencedMutations = sequencedMutations.mergesWith(geneSeq.getSequencedMutations());
				});
		}
		return sequencedMutations;

	}

	/** Returns the genotype (subtype) of the sequence. */
	public GenotypeResult<VirusT> getGenotypeResult() {
		if (!isEmpty && genotypeResult == null) {
			Strain<VirusT> targetStrain = virusInstance.getMainStrain();
			// Tweak the alignment first
			String assembledAlignment = getAssembledAlignment(targetStrain, true);
			int absFirstNA = targetStrain.getAbsoluteFirstNA();
			genotypeResult = (
				virusInstance
				.getGenotyper()
				.compareAll(assembledAlignment, absFirstNA)
			);
		}
		return genotypeResult;
	}

	public GenotypeResult<VirusT> getSubtypeResult() {
		return getGenotypeResult();
	}

	public BoundGenotype<VirusT> getBestMatchingGenotype() {
		if (isEmpty) {
			return null;
		}
		return getGenotypeResult().getBestMatch();
	}

	public BoundGenotype<VirusT> getBestMatchingSubtype() {
		return getBestMatchingGenotype();
	}

	public String getGenotypeText() {
		// a virus without genotype references, such as EBV, never has a match
		BoundGenotype<VirusT> genotype = getBestMatchingGenotype();
		return genotype == null ? "NA" : genotype.getDisplay();
	}

	public String getSubtypeText() {
		return getGenotypeText();
	}

	/** Returns the proportion of ambiguous bases in the assembled sequence. */
	public double getMixtureRate() {
		if (mixtureRate == null) {
			String concatSeq = getAssembledAlignment(false).replaceAll("^N+|N+$", "");
			mixtureRate = SeqUtils.calcMixtureRate(concatSeq);
		}
		return mixtureRate;
	}

	public double getMixturePcnt() {
		return getMixtureRate() * 100.;
	}

	@Override
	public List<FrameShift<VirusT>> getFrameShifts() {
		if (frameShifts == null) {
			frameShifts = new ArrayList<>();
			for (AlignedGeneSeq<VirusT> seq: alignedGeneSequenceMap.values()) {
				frameShifts.addAll(seq.getFrameShifts());
			}
		}
		return frameShifts;
	}

	/** Returns the number of aligned bases which equal the reference. */
	public int getNumMatchedNAs() {
		if (numMatchedNAs == null) {
			numMatchedNAs = 0;
			for (Gene<VirusT> gene : alignedGeneSequenceMap.keySet()) {
				numMatchedNAs += gene.getNASize();
				AlignedGeneSeq<VirusT> geneSeq = alignedGeneSequenceMap.get(gene);
				numMatchedNAs -=
					geneSeq.getFirstAA() * 3 - 3 + // left missing NAs
					geneSeq.getNumDiscordantNAs() +
					gene.getNASize() - geneSeq.getLastAA() * 3; // right missing NAs
			}
		}
		return numMatchedNAs;
	}

}

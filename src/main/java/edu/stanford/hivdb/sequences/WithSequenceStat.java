package edu.stanford.hivdb.sequences;

import java.util.List;

import edu.stanford.hivdb.mutations.FrameShift;
import edu.stanford.hivdb.mutations.Mutation;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.viruses.Virus;

/**
 * Objects with the statistics of a sequence: mutations, frame shifts and
 * unusual mutations.
 */
public interface WithSequenceStat<VirusT extends Virus<VirusT>> {

	public MutationSet<VirusT> getSequencedMutations();

	public List<FrameShift<VirusT>> getFrameShifts();

	public default Long getMutationCount() {
		return getSequencedMutations().count();
	}

	public default Long getUnusualMutationCount() {
		return getSequencedMutations().countIf(Mutation::isUnusual);
	}

	public default Long getFrameShiftCount() {
		return Long.valueOf(getFrameShifts().size());
	}

	public default Long getInsertionCount() {
		return getSequencedMutations().countIf(Mutation::isInsertion);
	}

	public default Long getDeletionCount() {
		return getSequencedMutations().countIf(Mutation::isDeletion);
	}

	public default Long getStopCodonCount() {
		return getSequencedMutations().countIf(Mutation::hasStop);
	}

	public default Long getAmbiguousMutationCount() {
		// countIf splits mixtures, which loses the codons with B, D, H, V or N
		return Long.valueOf(getSequencedMutations().getAmbiguousCodons().size());
	}

	public default Long getApobecMutationCount() {
		return getSequencedMutations().countIf(Mutation::isApobecMutation);
	}

	public default Long getApobecDRMCount() {
		return getSequencedMutations().countIf(Mutation::isApobecDRM);
	}

}

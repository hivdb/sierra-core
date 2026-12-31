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

package edu.stanford.hivdb.mutations;

import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.apache.commons.lang3.StringUtils;
import org.apache.commons.lang3.tuple.Pair;

import edu.stanford.hivdb.sequences.AlignedSite;
import edu.stanford.hivdb.utilities.AssertUtils;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Virus;

/**
 * Converts positions and mutations of a gene from one strain to another, by
 * a CIGAR string.
 */
public class StrainModifier {

	public static final Character WILDCARD = '.';
	public static final Pattern TRIM_WILDCARD_PATTERN = Pattern.compile("(^\\.+|\\.+$)");

	/** The operations of a CIGAR string that are supported. */
	public static enum CIGARFlag {
		M("Match"),
		I("Insertion"),
		D("Deletion");
		// S, H, =, X, and N are not supported

		private final String fullName;

		CIGARFlag(String fullName) {
			this.fullName = fullName;
		}

		public String getFullName() {
			return fullName;
		}
	}

	/** Where a position of the source strain goes in the target strain. */
	public static class PosModifier {
		private Integer targetPos;
		private Integer size;
		private CIGARFlag flag;

		public PosModifier(Integer targetPos, Integer size, CIGARFlag flag) {
			this.targetPos = targetPos;
			this.size = size;
			this.flag = flag;
		}

		public Integer getTargetPos() {
			return targetPos;
		}

		public Integer getSize() {
			return size;
		}

		public CIGARFlag getFlag() {
			return flag;
		}
	}

	private static final Pattern CIGAR_PATTERN = Pattern.compile("(\\d+)([MID])");

	private String targetStrain;
	private final String cigar;

	private transient List<Pair<Integer, CIGARFlag>> cigarList;
	private transient Map<Integer, PosModifier> posModifierMap;

	public StrainModifier(
		String targetStrain, String cigar
	) {
		this.targetStrain = targetStrain;
		this.cigar = cigar;
	}

	public String getTargetStrain() {
		return targetStrain;
	}

	/** Returns the CIGAR string as a list of sizes and operations. */
	public List<Pair<Integer, CIGARFlag>> getCIGAR() {
		if (this.cigarList == null) {
			List<Pair<Integer, CIGARFlag>> cigarList = new ArrayList<>();
			Matcher m = CIGAR_PATTERN.matcher(cigar);
			while (m.find()) {
				Integer offset = Integer.parseInt(m.group(1));
				CIGARFlag flag = CIGARFlag.valueOf(m.group(2));
				cigarList.add(Pair.of(offset, flag));
			}
			this.cigarList = Collections.unmodifiableList(cigarList);
		}
		return this.cigarList;
	}

	/** Returns where each position of the source strain goes in the target strain. */
	public Map<Integer, PosModifier> getPosModifiers() {
		if (this.posModifierMap == null) {
			List<Pair<Integer, CIGARFlag>> cigarList = getCIGAR();
			int srcPos = 1;
			int tgtPos = 1;
			Map<Integer, PosModifier> posMods = new LinkedHashMap<>();
			for (Pair<Integer, CIGARFlag> cigarMod : cigarList) {
				int srcPosEnd;
				int size = cigarMod.getLeft();
				CIGARFlag flag = cigarMod.getRight();
				switch (flag) {
					case M:
						srcPosEnd = srcPos + size;
						while (srcPos < srcPosEnd) {
							posMods.put(srcPos, new PosModifier(tgtPos, 1, flag));
							srcPos ++;
							tgtPos ++;
						}
						break;
					case I:
						// use previous M to store insertion info
						posMods.put(srcPos - 1, new PosModifier(tgtPos - 1, size, flag));
						tgtPos += size;
						break;
					case D:
						srcPosEnd = srcPos + size;
						while (srcPos < srcPosEnd) {
							posMods.put(srcPos, new PosModifier(tgtPos - 1, 1, flag));
							srcPos ++;
						}
						break;
				}
			}
			this.posModifierMap = Collections.unmodifiableMap(posMods);
		}
		return this.posModifierMap;
	}

	// TODO: do we really need modify alignedSites?
	/**
	 * Converts aligned sites to the positions of the target strain.
	 *
	 * @param srcAlignedSites the aligned sites of the source strain
	 * @return the aligned sites of the target strain
	 */
	public List<AlignedSite> modifyAlignedSites(List<AlignedSite> srcAlignedSites) {
		Map<Integer, PosModifier> posModifiers = getPosModifiers();
		List<AlignedSite> targetAlignedSites = new ArrayList<>();
		for (AlignedSite site : srcAlignedSites) {
			int srcPos = site.getPosAA();
			PosModifier posMod = posModifiers.get(srcPos);
			int tgtPos = posMod.getTargetPos();
			List<Integer> posNAs = site.getPosNAs();
			int lenNA = site.getLengthNA();
			switch(posMod.getFlag()) {
				case M:
					targetAlignedSites.add(new AlignedSite(tgtPos, posNAs, lenNA));
					break;
				case I:
					targetAlignedSites.add(new AlignedSite(tgtPos, posNAs, lenNA));
					int insSize = posMod.getSize();
					for (int i = 0; i < insSize; i ++) {
						targetAlignedSites.add(new AlignedSite(tgtPos + i + 1, posNAs, 0));
					}
					break;
				case D:
					int lastTgtSiteIdx = targetAlignedSites.size() - 1;
					AlignedSite lastTgtSite = targetAlignedSites.get(lastTgtSiteIdx);
					AssertUtils.isTrue(
						lastTgtSite.getPosAA() == tgtPos,
						"Argument alignedSites is not continuous around position %d",
						tgtPos
					);
					lastTgtSite = new AlignedSite(
						lastTgtSite.getPosAA(),
						lastTgtSite.getPosNAs(),
						lastTgtSite.getLengthNA() + 3);
					targetAlignedSites.set(lastTgtSiteIdx, lastTgtSite);
					break;
			}
		}
		return targetAlignedSites;
	}

	private <VirusS extends Virus<VirusS>, VirusT extends Virus<VirusT>>
	List<Mutation<VirusT>> modifyMutation(
		Mutation<VirusS> srcMutation, Gene<VirusT> targetGene, PosModifier posMod
	) {
		int tgtPos = posMod.getTargetPos();
		List<Mutation<VirusT>> targetMutations = new ArrayList<>();

		Set<Character> aas = srcMutation.getAAChars();
		switch(posMod.getFlag()) {
			case M:
				targetMutations.add(new AAMutation<>(targetGene, tgtPos, aas));
				break;
			case I:
				targetMutations.add(new AAMutation<>(targetGene, tgtPos, aas));
				int insSize = posMod.getSize();
				for (int i = 0; i < insSize; i ++) {
					int curTgtPos = tgtPos + i + 1;
					targetMutations.add(new AAMutation<>(targetGene, curTgtPos, '-'));
				}
				break;
			case D:
				// nothing need to be done
				break;
		}
		return targetMutations;
	}

	/**
	 * Converts a position to the target strain.
	 *
	 * @param <VirusS> the virus of the source strain
	 * @param <VirusT> the virus of the target strain
	 * @param srcGPos the position
	 * @param targetGene the gene of the target strain
	 * @return the position in the target strain
	 */
	public <VirusS extends Virus<VirusS>, VirusT extends Virus<VirusT>>
	GenePosition<VirusT> modifyGenePosition(
		GenePosition<VirusS> srcGPos, Gene<VirusT> targetGene
	) {
		AssertUtils.isTrue(
				srcGPos.getAbstractGene().equals(targetGene.getAbstractGene()),
				"Arguments srcGPos is '%s', however targetGene is '%s'",
				srcGPos.getAbstractGene(), targetGene.getAbstractGene());
		Map<Integer, PosModifier> posModifiers = getPosModifiers();
		PosModifier posMod = posModifiers.get(srcGPos.getPosition());
		int tgtPos = posMod.getTargetPos();
		return new GenePosition<>(targetGene, tgtPos);
	}

	/**
	 * Converts mutations to the target strain. Insertions and deletions follow
	 * the CIGAR string.
	 *
	 * @param <VirusS> the virus of the source strain
	 * @param <VirusT> the virus of the target strain
	 * @param srcGene the gene of the mutations
	 * @param targetGene the gene of the target strain
	 * @param srcMutations the mutations
	 * @return the mutations in the target strain
	 */
	public <VirusS extends Virus<VirusS>, VirusT extends Virus<VirusT>>
	MutationSet<VirusT> modifyMutationSet(
		Gene<VirusS> srcGene, Gene<VirusT> targetGene, MutationSet<VirusS> srcMutations
	) {
		AssertUtils.notNull(srcGene, "Argument srcGene should not be null");
		AssertUtils.notNull(targetGene, "Argument targetGene should not be null");
		AssertUtils.notNull(srcMutations, "Argument srcMutations should not be null");
		AssertUtils.isTrue(
			srcGene.getAbstractGene().equals(targetGene.getAbstractGene()),
			"Arguments srcGene is '%s', however targetGene is '%s'",
			srcGene.getAbstractGene(), targetGene.getAbstractGene());
		Map<Integer, PosModifier> posModifiers = getPosModifiers();
		List<Mutation<VirusT>> targetMutations = new ArrayList<>();
		for (Mutation<VirusS> srcMut : srcMutations) {
			if (srcMut.getGene() != srcGene) {
				continue;
			}
			int srcPos = srcMut.getPosition();
			PosModifier posMod = posModifiers.get(srcPos);
			targetMutations.addAll(modifyMutation(srcMut, targetGene, posMod));
		}
		return new MutationSet<>(targetMutations);
	}

	/**
	 * Re-align amino acid sequence with target strain
	 *
	 * This function allows to re-align the sequences from one strain
	 * into another strain's numbering system using predefined CIGAR
	 * string associated with given targetStrain.
	 *
	 * @param srcGene	Reference Gene
	 * @param aaseq		Amino Acid Sequence
	 * @param firstAA	First modify AA position
	 * @param lastAA	Last modify AA position
	 * @return 			String of adjusted AA alignment in full gene length
	 */
	public String modifyAASeq(
		Gene<?> srcGene, String aaseq, int firstAA, int lastAA
	) {
		int numPrefixAAs = firstAA - 1;
		int numSuffixAAs = srcGene.getAASize() - aaseq.length() - numPrefixAAs;
		aaseq =
			StringUtils.repeat(WILDCARD, numPrefixAAs) +
			aaseq +
			StringUtils.repeat(WILDCARD, numSuffixAAs);
		StringBuilder targetAASeq = new StringBuilder();
		for (Pair<Integer, CIGARFlag> mod : getCIGAR()) {
			Integer offset = mod.getLeft();
			CIGARFlag flag = mod.getRight();
			switch (flag) {
				case M:
					targetAASeq.append(aaseq.substring(0, offset));
					aaseq = aaseq.substring(offset);
					break;
				case I:
					targetAASeq.append(StringUtils.repeat(WILDCARD, offset));
					break;
				case D:
					aaseq = aaseq.substring(offset);
					break;
			}
		}
		return targetAASeq.toString();
	}

	/**
	 * Re-align nucleotide sequence with target strain
	 *
	 * This function allows to re-align the sequences from one strain
	 * into another strain's numbering system using predefined CIGAR
	 * string associated with given targetStrain.
	 *
	 * @param srcGene	Reference Gene
	 * @param naseq		Nucleic Acid Sequence
	 * @param firstAA	First modify AA position
	 * @param lastAA	Last modify AA position
	 * @return 			String of adjusted AA alignment in full gene length
	 */
	public String modifyNASeq(
		Gene<?> srcGene, String naseq, int firstAA, int lastAA
	) {
		int numPrefixNAs = (firstAA - 1) * 3;
		int numSuffixNAs = srcGene.getNASize() - naseq.length() - numPrefixNAs;
		naseq =
			StringUtils.repeat(WILDCARD, numPrefixNAs) +
			naseq +
			StringUtils.repeat(WILDCARD, numSuffixNAs);
		StringBuilder targetNASeq = new StringBuilder();
		for (Pair<Integer, CIGARFlag> mod : getCIGAR()) {
			Integer offset = mod.getLeft();
			CIGARFlag flag = mod.getRight();
			switch (flag) {
				case M:
					targetNASeq.append(naseq.substring(0, offset * 3));
					naseq = naseq.substring(offset * 3);
					break;
				case I:
					targetNASeq.append(StringUtils.repeat(WILDCARD, offset * 3));
					break;
				case D:
					naseq = naseq.substring(offset * 3);
					break;
			}
		}
		return targetNASeq.toString();
	}

}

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
package edu.stanford.hivdb.genotypes;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;

import com.google.common.collect.Sets;
import com.google.common.primitives.Ints;

import edu.stanford.hivdb.drugs.DrugClass;
import edu.stanford.hivdb.mutations.Mutation;
import edu.stanford.hivdb.mutations.MutationSet;
import edu.stanford.hivdb.mutations.StrainModifier;
import edu.stanford.hivdb.utilities.CodonUtils;
import edu.stanford.hivdb.viruses.Virus;

/** Compares sequences with the genotype references of a virus. */
public class Genotyper<VirusT extends Virus<VirusT>> {

	private static final Pattern LEFT_SKIP_N = Pattern.compile("^(N*)");
	private static final Pattern RIGHT_SKIP_N = Pattern.compile("(N*)$");
	private static final int[][] NA_INDICE = new int[128][];

	static {
		// other characters, such as gaps, have no bases
		for (char na = 0; na < NA_INDICE.length; na ++) {
			NA_INDICE[na] = getNAIndice(na);
		}
	}

	private final Integer treeFirstNA;
	private final Integer treeLastNA;
	private final int[][][] referenceMismatchTree;
	private final VirusT virusInstance;
	private transient Map<Integer, Set<String>> sdrmCodonMap;
	// private final int codonNAOffset = 2253;

	private static <VirusT extends Virus<VirusT>> int[][][] buildReferenceMismatchTree(
		List<GenotypeReference<VirusT>> references, int firstNA, int lastNA
	) {
		int seqLen = lastNA - firstNA + 1;
		int numRefs = references.size();
		// int[NAPosition][NA] rootNode = [...mismatchedRefs]
		int[][][] rootNode = new int[seqLen][4][numRefs + 1];
		int[][] rootNodePointer = new int[seqLen][4];
		for (int i = 0; i < seqLen; i ++) {
			// initialize rootNode; -1 indicates the end of matched refIdx
			for (int naIdx = 0; naIdx < 4; naIdx ++) {
				rootNode[i][naIdx][0] = -1;
			}
		}
		for (int refIdx = 0; refIdx < numRefs; refIdx ++) {
			GenotypeReference<VirusT> ref = references.get(refIdx);
			String sequence = ref.getSequence().toUpperCase(Locale.ROOT);
			int refOffset = ref.getFirstNA() - firstNA;
			int refLen = sequence.length();
			// build tree for each position
			for (int i = 0; i < refLen; i ++) {
				char na = sequence.charAt(i);
				if (na == StrainModifier.WILDCARD) {
					// the reference has no data for this position
					continue;
				}
				// should search for mismatched refs but not matched
				int[] inverseNAIndice = getInverseNAIndice(na);
				for (int naIdx : inverseNAIndice) {
					int[] naNode = rootNode[i + refOffset][naIdx];
					// add the newly found refIdx and shift end by 1
					naNode[rootNodePointer[i + refOffset][naIdx] ++] = refIdx;
					naNode[rootNodePointer[i + refOffset][naIdx]] = -1;
				}
			}
		}
		return rootNode;
	}

	private static int[] getNAIndice(char na) {
		List<Integer> naIndice = new ArrayList<>();
		String unNA = CodonUtils.expandAmbiguityNA(na);
		for (char sNA : unNA.toCharArray()) {
			switch(sNA) {
				case 'A':
					naIndice.add(0);
					break;
				case 'C':
					naIndice.add(1);
					break;
				case 'G':
					naIndice.add(2);
					break;
				case 'T':
					naIndice.add(3);
					break;
			}
		}
		return Ints.toArray(naIndice);
	}

	private static int[] getInverseNAIndice(char na) {
		int[] naIndice = getNAIndice(na);
		List<Integer> inverseNAIndice = new ArrayList<>();
		for (int i = 0; i < 4; i ++) {
			boolean found = false;
			for (int naIdx : naIndice) {
				if (i == naIdx) {
					found = true;
					break;
				}
			}
			if (!found) {
				inverseNAIndice.add(i);
			}
		}
		return Ints.toArray(inverseNAIndice);
	}

	private static int hasIgnoredCodons(int naPos, Map<Integer, Set<String>> ignoredCodons) {
		for (int i = 0; i < 3; i ++) {
			if (ignoredCodons.containsKey(naPos - i)) {
				return i;
			}
		}
		return -1;
	}

	/**
	 * Prepares the genotype references of a virus for comparison.
	 *
	 * @param virusIns the virus
	 */
	public Genotyper(VirusT virusIns) {
		virusInstance = virusIns;

		List<GenotypeReference<VirusT>> references = virusIns.getGenotypeReferences();

		Integer firstNA = null, lastNA = null;

		if (references.size() == 0) {
			treeFirstNA = 0;
			treeLastNA = 0;
			referenceMismatchTree = new int[0][0][0];
			return;
		}

		for (GenotypeReference<VirusT> ref : references) {
			int refFirstNA = ref.getFirstNA();
			int refLastNA = ref.getLastNA();
			if (firstNA == null || firstNA > refFirstNA) {
				firstNA = refFirstNA;
			}
			if (lastNA == null || lastNA < refLastNA) {
				lastNA = refLastNA;
			}
		}
		treeFirstNA = firstNA;
		treeLastNA = lastNA;

		referenceMismatchTree = buildReferenceMismatchTree(references, firstNA, lastNA);

	}

	protected Map<Integer, Set<String>> getSDRMCodonMap() {
		if (this.sdrmCodonMap == null) {
			Map<DrugClass<VirusT>, MutationSet<VirusT>> sdrmsMap = virusInstance.getSurveilDrugResistMutations();
			Map<Integer, Set<String>> sdrmCodonMap = new HashMap<>();
			for (MutationSet<VirusT> sdrms : sdrmsMap.values()) {
				for (Mutation<VirusT> mut : sdrms) {
					int absNAPos = mut.getGenePosition().getAbsoluteNAPosition();
					for (char aa : mut.getAAChars()) {
						if (aa == '-' || aa == '_') {
							continue;
						}
						if (!sdrmCodonMap.containsKey(absNAPos)) {
							sdrmCodonMap.put(absNAPos, Sets.newHashSet());
						}
						Set<String> codons = sdrmCodonMap.get(absNAPos);
						codons.addAll(CodonUtils.translateAA(aa));
					}
				}
			}
			this.sdrmCodonMap = Collections.unmodifiableMap(
				sdrmCodonMap.entrySet().stream()
				.collect(
					Collectors.toMap(
						e -> e.getKey(),
						e -> Collections.unmodifiableSet(e.getValue())
					)
				)
			);
		}
		return this.sdrmCodonMap;
	}

	/** compare given sequence with a set of references (provided by mismatchTree)
	 *
	 * @param sequence a string of DNA sequence
	 * @param seqFirstNA starting position of the given sequence
	 * @param seqLastNA ending position of the given sequence
	 *
	 * @return A list of discordance for each given reference
	 *
	 */
	protected Map<Integer, List<Integer>> compareWithSearchTree(
		String sequence, int seqFirstNA, int seqLastNA
	) {
		int maxFirstNA = Math.max(seqFirstNA, treeFirstNA);
		int minLastNA = Math.min(seqLastNA, treeLastNA);
		int treeOffset = maxFirstNA - treeFirstNA;
		int seqOffset = maxFirstNA - seqFirstNA;
		int compareLength = minLastNA - maxFirstNA + 1;
		Map<Integer, Set<String>> ignoredCodons = getSDRMCodonMap();
		int numRefs = virusInstance.getGenotypeReferences().size();
		// the discordant positions of each reference; "sizes" includes those of
		// the current SDRM codon, "kept" does not
		int[][] lists = new int[numRefs][64];
		int[] sizes = new int[numRefs];
		int[] kept = new int[numRefs];
		// how many bases of an ambiguous code don't match each reference
		int[] counts = new int[numRefs];
		boolean inCodon = false;
		StringBuilder codonBuffer = new StringBuilder();
		for (int i = 0; i < compareLength; i ++) {
			int[][] treeNAs = referenceMismatchTree[treeOffset + i];
			char seqNA = sequence.charAt(seqOffset + i);
			int naPos = maxFirstNA + i;
			if (seqNA != '.' && seqNA != 'N') {
				int[] naIndice = NA_INDICE[seqNA];
				boolean ambiguous = naIndice.length > 1;
				for (int naIdx : naIndice) {
					for (int ref : treeNAs[naIdx]) {
						if (ref < 0) {
							// the end
							break;
						}
						if (ambiguous && ++ counts[ref] < naIndice.length) {
							// only get counted as discordance when no unambiguous NA was matched
							continue;
						}
						int size = sizes[ref] ++;
						if (size == lists[ref].length) {
							lists[ref] = Arrays.copyOf(lists[ref], size * 2);
						}
						lists[ref][size] = naPos;
					}
				}
				if (ambiguous) {
					Arrays.fill(counts, 0);
				}
			}
			int bp = hasIgnoredCodons(naPos, ignoredCodons);
			if (bp > -1) {
				codonBuffer.append(seqNA);
				inCodon = true;
				if (bp == 2) {
					if (ignoredCodons.get(naPos - 2).contains(codonBuffer.toString())) {
						System.arraycopy(kept, 0, sizes, 0, numRefs);
					}
					else {
						System.arraycopy(sizes, 0, kept, 0, numRefs);
					}
					codonBuffer.setLength(0);
					inCodon = false;
				}
			}
			else {
				inCodon = false;
				System.arraycopy(sizes, 0, kept, 0, numRefs);
			}
		}
		// a codon which the sequence does not complete is not counted
		int[] end = inCodon ? kept : sizes;
		Map<Integer, List<Integer>> result = new HashMap<>();
		for (int ref = 0; ref < numRefs; ref ++) {
			if (end[ref] > 0) {
				result.put(ref, Ints.asList(Arrays.copyOf(lists[ref], end[ref])));
			}
		}
		return result;
	}

	/**
	 * Compares a sequence with all genotype references. Leading and trailing Ns
	 * are not compared.
	 *
	 * @param sequence the sequence, aligned to the reference genome
	 * @param firstNA the position of the first base of the sequence
	 * @return the results
	 */
	public GenotypeResult<VirusT> compareAll(String sequence, int firstNA) {
		int lastNA = firstNA + sequence.length() - 1;

		// don't match leading or trailing N's
		Matcher leftSkipNMatcher = LEFT_SKIP_N.matcher(sequence);
		if (leftSkipNMatcher.find()) {
			firstNA += leftSkipNMatcher.group(1).length();
			sequence = leftSkipNMatcher.replaceAll("");
		}
		Matcher rightSkipNMatcher = RIGHT_SKIP_N.matcher(sequence);
		if (rightSkipNMatcher.find()) {
			lastNA -= rightSkipNMatcher.group(1).length();
			sequence = rightSkipNMatcher.replaceAll("");
		}

		return compareAll(sequence, firstNA, lastNA);
	}

	protected GenotypeResult<VirusT> compareAll(String sequence, int firstNA, int lastNA) {
		List<GenotypeReference<VirusT>> references = virusInstance.getGenotypeReferences();
		Map<Integer, List<Integer>> discordanceListPerRef = compareWithSearchTree(
			sequence, firstNA, lastNA);
		int numBases = BoundGenotype.countBases(sequence);
		int numRefs = references.size();
		List<BoundGenotype<VirusT>> results = new ArrayList<>();
		for (int refIdx = 0; refIdx < numRefs; refIdx ++) {
			GenotypeReference<VirusT> ref = references.get(refIdx);
			results.add(ref.getBoundGenotype(
				sequence, firstNA, lastNA,
				discordanceListPerRef.getOrDefault(refIdx, new ArrayList<>()),
				numBases
			));
		}
		return new GenotypeResult<>(results);
	}

}

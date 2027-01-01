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

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.List;


import edu.stanford.hivdb.genotypes.Genotype.RegionalGenotype;
import edu.stanford.hivdb.mutations.StrainModifier;
import edu.stanford.hivdb.viruses.Virus;

/**
 * The result of comparing a sequence with one genotype reference: the
 * distance and the discordant positions.
 */
public class BoundGenotype<VirusT extends Virus<VirusT>> {

	private String sequence;
	private GenotypeReference<VirusT> reference;
	private int firstNA;
	private int lastNA;
	private List<Integer> discordanceList;
	private double distance;
	private final transient VirusT virusInstance;

	/** Counts the bases of a sequence, without the positions which have no data. */
	static int countBases(String sequence) {
		int count = 0;
		for (int i = 0; i < sequence.length(); i ++) {
			char na = sequence.charAt(i);
			if (na != StrainModifier.WILDCARD && na != 'N') {
				count ++;
			}
		}
		return count;
	}

	protected BoundGenotype(
		GenotypeReference<VirusT> reference,
		String sequence, int firstNA, int lastNA,
		List<Integer> discordanceList, VirusT virusIns
	) {
		this(reference, sequence, firstNA, lastNA, discordanceList, 0, countBases(sequence), virusIns);
	}

	/**
	 * @param numUncovered number of bases which were not compared, because the
	 * reference has no data for them; see {@link Virus#getGenotypeMinOverlap}
	 * @param numBases number of bases of the sequence, see {@link #countBases}
	 */
	protected BoundGenotype(
		GenotypeReference<VirusT> reference,
		String sequence, int firstNA, int lastNA,
		List<Integer> discordanceList, int numUncovered, int numBases, VirusT virusIns
	) {
		this.reference = reference;
		this.sequence = sequence;
		this.firstNA = firstNA;
		this.lastNA = lastNA;
		this.discordanceList = discordanceList;
		int seqLen = Math.min(
			numBases,
			Math.max(lastNA - firstNA + 1, 0)
		) - numUncovered;
		distance = (double) discordanceList.size() / seqLen;
		if (numUncovered > 0 && seqLen < virusIns.getGenotypeMinOverlap()) {
			// a few bases can be the same by chance
			distance = 1.;
		}
		else if (Double.isNaN(distance) || Double.isInfinite(distance)) {
			distance = 1.;
			/* System.out.println(
				"reference: " + reference.getAccession() +
				", discordSize: " + discordanceList.size() +
				", seqSize: " + sequence.length() +
				", numWildcards: " + numWildcards +
				", numNs: " + numNs
			); */
		}
		virusInstance = virusIns;
	}

	/** get the sequence tested
	 *
	 * @return String
	 */
	public String getSequence() {
		return sequence;
	}

	/** get first compared NA position
	 *
	 * @return the first compared NA position
	 */
	public int getFirstNA() {
		return firstNA;
	}

	/** get last compared NA position
	 *
	 * @return the last compared NA position
	 */
	public int getLastNA() {
		return lastNA;
	}

	/** get original distance
	 *
	 * @return distance (double, &lt; 1.0)
	 */
	public Double getDistance() {
		return distance;
	}

	/** get reference
	 *
	 * @return GenotypeReference object
	 */
	public GenotypeReference<VirusT> getReference() {
		return reference;
	}

	public String getReferenceAccession() {
		return reference.getAccession();
	}

	public String getReferenceCountry() {
		return reference.getCountry();
	}

	public Integer getReferenceYear() {
		return reference.getYear();
	}

	/** get genotype
	 *
	 * @return Genotype object
	 */
	public Genotype<VirusT> getGenotype() {
		return reference.getGenotype();
	}

	public Genotype<VirusT> getSubtype() {
		return reference.getGenotype();
	}

	/** get discordance positions
	 *
	 * @return an array of position numbers
	 */
	public List<Integer> getDiscordanceList() {
		return discordanceList;
	}

	/** get distance in percent form
	 *
	 * @return String
	 */
	public String getDistancePcnt() {
		int scale = 2; // 0.00% ~ 9.99%
		if (distance + 1e-8 > 1.0) {
			// 100%
			scale = 0;
		}
		else if (distance > 0.1) {
			// > 10.0%
			scale = 1;
		}
		BigDecimal pcnt = new BigDecimal(distance * 100);
		pcnt = pcnt.setScale(scale, RoundingMode.HALF_UP);
		return pcnt.toPlainString() + "%";
	}

	/** get parent / regional genotype(s)
	 *
	 * @return List of Genotype object
	 */
	public List<Genotype<VirusT>> getDisplayGenotypes() {
		List<Genotype<VirusT>> displayGenotypes = new ArrayList<>();
		if (shouldDisplayUnknown()) {
			displayGenotypes.add(virusInstance.getGenotypeUnknown());
		}
		else {
			Genotype<VirusT> origGenotype = getGenotype();
			Genotype<VirusT> regionalGenotype = getPrimaryRegionalGenotype().getGenotype();
			if (!checkDistance() && regionalGenotype == origGenotype &&
					origGenotype.hasParentGenotypes()) {
				// distance is too far and no regional Genotype found
				return origGenotype.getParentGenotypes();
			}
			displayGenotypes.add(regionalGenotype);
		}
		return displayGenotypes;
	}

	public List<Genotype<VirusT>> getDisplaySubtypes() {
		return getDisplayGenotypes();
	}

	/** get display string
	 *
	 * The display result normally contains the name of
	 * current genotype and the distance percent between
	 * the following parentheses. For example: "B (1.4%)".
	 *
	 * There are two exceptions:
	 *
	 * 1. The genotype is a recombination of other types.
	 *    In this case, the given sequence can be
	 *    conditionally considered as one of the
	 *    recombinant genotypes. For example, the genotype
	 *    is CRF51_01B, the display string can be "B (2.5%)"
	 *    if the given sequence only contained PR and RT.
	 *
	 * 2. The genotype is a sub-subtype of another subtype.
	 *    In this case the subtype will be showed first.
	 *    The sub-subtype will be between the following
	 *    parentheses. For example, (previous) genotype
	 *    A-FSU will be always displayed like
	 *    "A (A_FSU) (3.1%)".
	 *
	 * @return a human-friendly string
	 */
	public String getDisplay() {
		StringBuffer buf = new StringBuffer();
		buf.append(getDisplayWithoutDistance());
		if (!buf.toString().equals("Unknown")) {
			buf.append(" (");
			buf.append(getDistancePcnt());
			buf.append(")");
		}
		return buf.toString();
	}

	/**
	 * Returns the name of the genotype (or the genotypes of a recombinant form)
	 * without the distance.
	 */
	public String getDisplayWithoutDistance() {
		StringBuffer buf = new StringBuffer();
		for (Genotype<VirusT> genotype : getDisplayGenotypes()) {
			buf.append(genotype.getDisplayName());
			buf.append(" + ");
		}
		buf.setLength(buf.length() - 3);
		return buf.toString();
	}

	/** get genotype based given boundaries of partial sequence
	 *
	 * A recombination (CRFs) of other genotypes can be divided
	 * into regions by certain breakpoints. Therefore, a partial
	 * sequence can be conditionally considered as one of the
	 * recombinant genotypes, if all of its nucleotides were
	 * presented in such a single region.
	 *
	 * @return Genotype object; returns itself when no better
	 * matches were found
	 */
	public RegionalGenotype<VirusT> getPrimaryRegionalGenotype() {
		return getGenotype()
			.getPrimaryRegionalGenotype(getFirstNA(), getLastNA());
	}

	public List<RegionalGenotype<VirusT>> getRegionalGenotypes() {
		return getGenotype()
			.getRegionalGenotypes(getFirstNA(), getLastNA());
	}

	/** check distance
	 *
	 * Check the distance between current testing sequence
	 * and the reference. Returns false when distance is too
	 * large for this genotype.
	 *
	 * @return Boolean
	 */
	public Boolean checkDistance() {
		return getGenotype().checkDistance(getDistance());
	}

	/** check if "Unknown" should be reported
	 *
	 * A universal distance cut-off (11%) is applied to all
	 * genotypes. The 11% cut-off percent was estimated by
	 * analyzing the overall distances of ~11,000 sequences.
	 *
	 * @return Boolean
	 */
	public Boolean shouldDisplayUnknown() {
		return getDistance() > virusInstance.getGenotypeUnknownThreshold();
	}

	/** check if this match is a pure subtype reported above its distance limit
	 *
	 * This corresponds to the "point 5" scenario of the subtyping algorithm
	 * (see https://hivdb.stanford.edu/page/hiv-subtyper/): the closest matching
	 * reference is a pure subtype (not a CRF or other recombinant), yet the
	 * distance is above the distance upper-limit defined for that subtype while
	 * still below the universal "unknown" threshold. In this situation the pure
	 * subtype is still reported, but the assignment is uncertain and a further
	 * analysis using a more sophisticated subtyping program is recommended.
	 *
	 * @return Boolean
	 */
	public Boolean isPureSubtypeAboveDistanceUpperLimit() {
		return (
			!shouldDisplayUnknown() &&
			!checkDistance() &&
			getGenotype().getClassificationLevel() == GenotypeClassificationLevel.SUBTYPE &&
			!getGenotype().hasParentGenotypes()
		);
	}

	public List<Genotype<VirusT>> getParentGenotypes() {
		return getGenotype().getParentGenotypes();
	}

	protected BoundGenotype<VirusT> fallbackTo(
		BoundGenotype<VirusT> parentFb,
		BoundGenotype<VirusT> childFb
	) {
		Double maxDistDiff = virusInstance.getGenotypeMaxFallbackToSecondaryDistanceDiff();
		double parentFbDistDiff = parentFb == null ? 1. : parentFb.getDistance() - getDistance();
		double childFbDistDiff = childFb == null ? 1. : childFb.getDistance() - getDistance();
		boolean parentFbChk = parentFb == null ? false : parentFb.checkDistance();
		boolean childFbChk = childFb == null ? false : childFb.checkDistance();
		if (
			parentFbDistDiff < maxDistDiff &&
			(
				(parentFbChk &&	!childFbChk) ||
				parentFbDistDiff < childFbDistDiff
			)
		) {
			return parentFb;
		}
		else if (
			childFbDistDiff < maxDistDiff &&
			(
				(childFbChk && !parentFbChk) ||
				childFbDistDiff < parentFbDistDiff
			)
		) {
			return childFb;
		}
		return null;
	}

	/**
	 * Returns this result, or a fallback result if this one is too distant from
	 * its reference. See fallbackTo for the rules.
	 *
	 * @param parentFb the closest result of a parent genotype, or null
	 * @param childFb the closest result of a child genotype, or null
	 * @return this result or one of the fallbacks
	 */
	public BoundGenotype<VirusT> useOrFallbackTo(
		BoundGenotype<VirusT> parentFb,
		BoundGenotype<VirusT> childFb
	) {
		if (!checkDistance()) {
			BoundGenotype<VirusT> fb = fallbackTo(parentFb, childFb);
			if (fb != null) {
				return fb;
			}
		}
		return this;
	}

	@Override
	public String toString() {
		return getDisplay();
	}

}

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

import java.util.LinkedHashMap;
import java.util.Map;

import edu.stanford.hivdb.utilities.CodonUtils;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.Virus;
import edu.stanford.hivdb.viruses.WithGene;

/** The number of reads of one codon at a position. */
public class CodonReads<VirusT extends Virus<VirusT>> implements WithGene<VirusT> {
	private final String codon;
	private final long reads;
	private final long totalReads;
	private final Gene<VirusT> gene;
	private final int position;
	private final double proportion;
	private transient Mutation<VirusT> mutation;
	private transient Character aminoAcid;
	private transient Double aaPcnt;
	private transient Double codonPcnt;


	/**
	 * Removes spaces, commas, colons and semicolons.
	 *
	 * @param codon the codon as it was submitted
	 * @return the bases of the codon
	 */
	public static String normalizeCodon(String codon) {
		// Tolerant spaces, commas, colons and semicolons
		for (int i = 0; i < codon.length(); i ++) {
			if (" ,:;".indexOf(codon.charAt(i)) > -1) {
				return codon.replaceAll("[ ,:;]", "");
			}
		}
		return codon;
	}

	/**
	 * Creates the reads of a codon. Spaces and separators in the codon are removed.
	 *
	 * @param gene the gene
	 * @param position the position
	 * @param codon the codon
	 * @param reads the number of reads of the codon
	 * @param totalReads the number of reads at the position
	 */
	public CodonReads(
		final Gene<VirusT> gene, final int position,
		final String codon, final long reads, final long totalReads
	) {
		this.gene = gene;
		this.position = position;
		this.codon = normalizeCodon(codon);
		this.reads = reads;
		this.totalReads = totalReads;
		this.proportion = (double) reads / totalReads;
	}

	public String getCodon() { return codon; }
	public Long getReads() { return reads; }
	public Long getTotalReads() { return totalReads; }

	@Override
	public Strain<VirusT> getStrain() { return gene.getStrain(); }

	@Override
	public Gene<VirusT> getGene() { return gene; }

	@Override
	public String getAbstractGene() { return gene.getAbstractGene(); }

	public Character getRefAminoAcid() {
		return gene.getRefChar(position);
	}

	public boolean isDelFrameshift() {
		int naLen = codon.replace("-", "").length();
		return naLen > 0 && naLen < 3;
	}

	public boolean isInsertion() {
		return codon.replace("-", "").length() > 5;
	}

	public boolean isDeletion() {
		return codon.length() == 0 || codon.equals("---");
	}

	/** Returns whether the codon has other characters than A, C, G, T and gaps. */
	public boolean isAmbiguous() {
		for (int i = 0; i < codon.length(); i ++) {
			if ("ACGT-".indexOf(codon.charAt(i)) < 0) {
				return true;
			}
		}
		return false;
	}

	/**
	 * Returns the amino acid of the codon: 'X' for an ambiguous codon, '_' for an
	 * insertion and '-' for a deletion.
	 */
	public Character getAminoAcid() {
		if (aminoAcid == null) {
			if (isAmbiguous()) {
				// do not allow ambiguous codes
				aminoAcid = 'X';
			}
			else if (isInsertion()) {
				aminoAcid = '_';
			}
			else if (isDeletion()) {
				aminoAcid = '-';
			}
			else if (isDelFrameshift()) {
				aminoAcid = 'X';
			}
			else {
				String aminoAcids = CodonUtils.translateNATriplet(
					// drop any frameshift
					codon.replace("-", "").substring(0, 3)
				);
				// since codon is strictly consisted of ACGT (isAmbiguous() has been excluded),
				// it is safe to say it can be only translated to one and only one AA
				aminoAcid = aminoAcids.charAt(0);
			}
		}
		return aminoAcid;
	}

	private Mutation<VirusT> getMutation() {
		if (mutation == null) {
			mutation = new AAMutation<>(gene, position, getAminoAcid());
		}
		return mutation;
	}

	public Double getProportion() {
		return this.proportion;
	}

	/** Returns how often the codon is found at this position in the main strain. */
	public Double getCodonPercent() {
		if (this.codonPcnt == null) {
			this.codonPcnt = getCodonPercent(
				gene.getVirusInstance().getMainCodonPercents(gene.getStrain()));
		}
		return this.codonPcnt;
	}

	private Double getCodonPercent(CodonPercents<VirusT> codonPcnts) {
		String cleanedCodon = codon;
		if (codon.length() > 5) {
			cleanedCodon = "ins";
		}
		else if (codon.length() < 3) {
			cleanedCodon = "del";
		}
		try {
			CodonPercent<VirusT> codonPcnt = codonPcnts.get(gene, position, cleanedCodon);
			return codonPcnt == null ? .0 : codonPcnt.getPercent();
		}
		catch (IllegalArgumentException e) {
			return .0;
		}
	}

	/** Returns how often the amino acid is found at this position in the main strain. */
	public Double getAAPercent() {
		if (aaPcnt == null) {
			AminoAcidPercent<?> aaPcntObj = (
				gene.getVirusInstance()
				.getMainAminoAcidPercents(gene.getStrain())
				.get(gene, position, getAminoAcid())
			);
			if (aaPcntObj == null) {
				aaPcnt = .0;
			}
			else {
				aaPcnt = aaPcntObj.getPercent();
			}
		}
		return aaPcnt;
	}

	public boolean isReference() {
		return getAminoAcid().equals(gene.getRefChar(position));
	}

	public boolean isApobecMutation() {
		return isReference() ? false : getMutation().isApobecMutation();
	}

	public boolean isApobecDRM() {
		return isReference() ? false : getMutation().isApobecDRM();
	}

	public boolean hasStop() {
		return isReference() ? false : getMutation().hasStop();
	}

	public boolean isUnusual() {
		return isReference() ? false : getMutation().isUnusual();
	}

	public boolean isUnusual(String treatment, String subtype) {
		return isReference() ? false : getMutation().isUnusual(treatment, subtype);
	}

	public boolean isUnusualByCodon() {
		return getCodonPercent() < 0.0001;
	}

	/**
	 * Checks if the codon is unusual in the prevalence data of a group of patients.
	 *
	 * @param treatment the treatment of the patients, such as "naive"
	 * @param subtype the subtype of the patients, such as "B"
	 * @return true if the codon is unusual
	 */
	public boolean isUnusualByCodon(String treatment, String subtype) {
		return getCodonPercent(
			gene.getVirusInstance().getCodonPercents(gene.getStrain(), treatment, subtype)) < 0.0001;
	}

	public boolean isDRM() {
		return isReference() ? false : getMutation().isDRM();
	}

	/**
	 * Get Extended map
	 *
	 * @return Map&lt;String, Object&gt;
	 */
	public Map<String, Object> extMap() {
		Map<String, Object> result = new LinkedHashMap<>();
		result.put("codon", getCodon());
		result.put("reads", getReads());
		result.put("refAminoAcid", getRefAminoAcid());
		result.put("aminoAcid", getAminoAcid());
		result.put("proportion", getProportion());
		result.put("aaPercent", getAAPercent());
		result.put("codonPercent", getCodonPercent());
		result.put("isApobecMutation", isApobecMutation());
		result.put("isApobecDRM", isApobecDRM());
		result.put("isUnusual", isUnusual());
		result.put("isDRM", isDRM());
		return result;
	}

}

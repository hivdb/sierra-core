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

import edu.stanford.hivdb.utilities.CodonUtils;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.Virus;
import edu.stanford.hivdb.viruses.WithGene;

/** How often a codon is found at a position. */
public class CodonPercent<VirusT extends Virus<VirusT>> implements WithGene<VirusT> {
	private final Gene<VirusT> gene;
	private final Integer position;
	private final String codon;
	private final Double percent;
	private final Integer count;
	private final Integer total;
	private final transient Character aa;

	protected CodonPercent(
			Gene<VirusT> gene, int position, String codon,
			double percent, int count, int total) {
		this.gene = gene;
		this.position = position;
		this.codon = codon;
		if (codon.equals("ins")) {
			this.aa = '_';
		}
		else if (codon.equals("del")) {
			this.aa = '-';
		}
		else {
			this.aa = CodonUtils.translateNATriplet(codon).charAt(0);
		}
		this.percent = percent;
		this.count = count;
		this.total = total;
	}

	@Override
	public Gene<VirusT> getGene() {
		return gene;
	}

	@Override
	public Strain<VirusT> getStrain() { return gene.getStrain(); }

	@Override
	public String getAbstractGene() { return gene.getAbstractGene(); }

	public final Integer getPosition() { return position; }
	public final String getCodon() { return codon; }
	public final Character getAA() { return aa; }
	public final Double getPercent() { return percent; }
	public final Integer getCount() { return count; }
	public final Integer getTotal() { return total; }

	public GenePosition<VirusT> getGenePosition() {
		return new GenePosition<>(gene, position);
	}
}

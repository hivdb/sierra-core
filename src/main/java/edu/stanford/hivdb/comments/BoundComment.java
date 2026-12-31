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
package edu.stanford.hivdb.comments;

import java.util.Collection;

import edu.stanford.hivdb.drugs.DrugClass;
import edu.stanford.hivdb.mutations.Mutation;
import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.Virus;
import edu.stanford.hivdb.viruses.WithGene;

/**
 * A comment of the algorithm (or of the virus) which a mutation or a drug
 * level of a sequence triggered.
 */
public class BoundComment<VirusT extends Virus<VirusT>> implements WithGene<VirusT> {
	private final Strain<VirusT> strain;
	private final DrugClass<VirusT> drugClass;
	private final String commentName;
	private final CommentType commentType;
	private final String comment;
	private final Collection<String> highlightText;
	private final Mutation<VirusT> mutation;

	/**
	 * Creates a comment which a mutation, or a condition without a mutation, triggered.
	 *
	 * @param strain the strain of the gene
	 * @param commentName the name of the comment, as in the algorithm
	 * @param drugClass the drug class of the comment
	 * @param commentType the type of the comment
	 * @param comment the text of the comment
	 * @param highlightText the parts of the sequence to highlight, such as mutations
	 * @param mutation the mutation which triggered the comment, or null
	 */
	public BoundComment(
			Strain<VirusT> strain, String commentName,
			DrugClass<VirusT> drugClass, CommentType commentType,
			String comment, Collection<String> highlightText,
			Mutation<VirusT> mutation) {
		this.strain = strain;
		this.drugClass = drugClass;
		this.commentName = commentName;
		this.commentType = commentType;
		this.comment = comment;
		this.highlightText = highlightText;
		this.mutation = mutation;
	}

	public String getName() { return commentName; }
	public CommentType getType() { return commentType; }
	public String getText() { return comment; }
	public Collection<String> getHighlightText() { return highlightText; }
	public Mutation<VirusT> getBoundMutation() { return mutation; }
	/**
	 * Returns the amino acids of the triggering mutation, or null if no mutation
	 * triggered the comment.
	 */
	public String getTriggeredAAs() {
		if (mutation != null) {
			return mutation.getDisplayAAs();
		} else {
			return null;
		}
	}

	@Override
	public Gene<VirusT> getGene() { return strain.getGene(drugClass.getAbstractGene()); }
	public DrugClass<VirusT> drugClass() { return drugClass; }
}

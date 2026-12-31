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

import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

import org.apache.commons.codec.digest.DigestUtils;
import org.apache.commons.lang3.builder.EqualsBuilder;
import org.apache.commons.lang3.builder.HashCodeBuilder;

import edu.stanford.hivdb.utilities.FastaUtils;
import net.sf.jfasta.FASTAElement;

/** An input sequence: its header and bases. */
public class Sequence {
	private static final String VALID_CHARS = "ACGTRYMWSKBDHVN";
	private static Map<Character, Character> COMPLEMENT_CODES;

	static {
		Map<Character, Character> complement_codes = new HashMap<>();
		complement_codes.put('A', 'T');
		complement_codes.put('C', 'G');
		complement_codes.put('G', 'C');
		complement_codes.put('T', 'A');
		// complement_codes.put('W', 'W');
		// complement_codes.put('S', 'S');
		complement_codes.put('M', 'K');
		complement_codes.put('K', 'M');
		complement_codes.put('R', 'Y');
		complement_codes.put('Y', 'R');
		complement_codes.put('B', 'V');
		complement_codes.put('D', 'H');
		complement_codes.put('H', 'D');
		complement_codes.put('V', 'B');
		// complement_codes.put('N', 'N');
		COMPLEMENT_CODES = Collections.unmodifiableMap(complement_codes);
	}

	private String header;
	private String sequence;
	private String removedInvalidChars;
	private int removedLeadingNs;
	private int removedTrailingNs;
	private Boolean isReversed;
	private transient int hash;
	private transient Sequence source;
	private transient List<SequencePart> repairedParts = Collections.emptyList();

	/**
	 * Initializes a sequence with given header and sequence string.
	 *
	 * @param header		Sequence header
	 * @param sequenceText	Sequence
	 */
	public Sequence(String header, String sequenceText) {
		this(header, sequenceText, false);
	}

	/**
	 * Initializes a sequence with given header and sequence string.
	 *
	 * @param header		Sequence header
	 * @param sequenceText	Sequence
	 * @param isReversed    When true the sequence is the reversed compliment
	 */
	public Sequence(String header, String sequenceText, boolean isReversed) {
		this.header = header;
		this.removedInvalidChars = "";
		this.removedLeadingNs = 0;
		this.removedTrailingNs = 0;
		this.sequence = sanitizeSequence(sequenceText);
		this.isReversed = isReversed;
	}

	private Sequence(Sequence source, List<SequencePart> parts) {
		StringBuilder repaired = new StringBuilder(source.sequence.length());
		for (SequencePart part : parts) {
			String text = source.sequence.substring(part.start() - 1, part.end());
			repaired.append(part.reverse() ? reverseComplement(text) : text);
		}
		// not sanitized again: the aligner's positions also count the N's at the new ends
		this.sequence = repaired.toString();
		this.header = source.header;
		this.removedInvalidChars = source.removedInvalidChars;
		this.removedLeadingNs = source.removedLeadingNs;
		this.removedTrailingNs = source.removedTrailingNs;
		this.isReversed = source.isReversed;
		this.source = source;
		this.repairedParts = List.copyOf(parts);
	}

	/**
	 * Creates a Sequence object from designated Genbank Accession ID
	 *
	 * IMPORTANT: This function is only designed for unit tests. Use it in
	 * production will significant reduce the performance and stability.
	 *
	 * @param accession		Genbank accession number
	 * @return 				a Sequence object
	 */
	public static Sequence fromGenbank(String accession) {
		List<String> accessions = Arrays.asList(accession);
		List<Sequence> result = FastaUtils.fetchGenbank(accessions);
		if (result.isEmpty()) return null;
		return result.get(0);
	}

	/**
	 * Initializes a Sequence object from a jFASTA element
	 *
	 * @param el	Fasta element
	 */
	public Sequence(final FASTAElement el) {
		this(el.getHeader(), el.getSequence());
	}

	/**
	 * Sanitizes the sequence string to remove non-IUPAC characters
	 *
	 * @param sequenceText the sequence
	 * @return the sanitized sequence string
	 */
	private String sanitizeSequence(String sequenceText) {
		sequenceText = sequenceText.toUpperCase(Locale.ROOT);
		StringBuilder valid = new StringBuilder(sequenceText.length());
		StringBuilder invalid = new StringBuilder();
		for (int i = 0; i < sequenceText.length(); i ++) {
			char na = sequenceText.charAt(i);
			if (VALID_CHARS.indexOf(na) > -1) {
				valid.append(na);
			}
			else {
				invalid.append(na);
			}
		}
		this.removedInvalidChars += invalid;
		int seqLen = sequenceText.length();
		int lead = 0;
		while (lead < seqLen && sequenceText.charAt(lead) == 'N') {
			lead ++;
		}
		int end = seqLen;
		while (end > lead && sequenceText.charAt(end - 1) == 'N') {
			end --;
		}
		this.removedLeadingNs = lead;
		this.removedTrailingNs = seqLen - end;
		// the N's which were trimmed are the first and the last ones of the valid characters
		return valid.substring(removedLeadingNs, valid.length() - removedTrailingNs);
	}

	/**
	 * Gets removed non-IUPAC characters by `sanitizeSequence`
	 *
	 * @return a set of removed characters
	 */
	public Set<Character> removedInvalidChars() {
		Set<Character> result = new TreeSet<>();
		for (Character c : removedInvalidChars.toCharArray()) {
			result.add(c);
		}
		return result;
	}

	/**
	 * Gets number of removed leading Ns
	 *
	 * @return int
	 */
	public int getRemovedLeadingNs() { return removedLeadingNs; }

	/**
	 * Gets number of removed trailing Ns
	 *
	 * @return int
	 */
	public int getRemovedTrailingNs() { return removedTrailingNs; }

	/**
	 * Gets the header name of the sequence.
	 *
	 * @return String
	 */
	public String getHeader() {
		return header;
	}

	/**
	 * Gets the sequence text.
	 *
	 * @return String
	 */
	public String getSequence() {
		return sequence;
	}

	/**
	 * Gets the sequence length/size.
	 *
	 * @return Integer
	 */
	public Integer getLength() {
		return sequence.length();
	}

	/**
	 * Gets the MD5 hash string of this sequence.
	 *
	 * @return String
	 */
	public String getMD5() {
		return DigestUtils.md5Hex(sequence);
	}

	/**
	 * Gets the SHA512 hash string of this sequence.
	 *
	 * @return String
	 */
	public String getSHA512() {
		return DigestUtils.sha512Hex(sequence);
	}

	/**
	 * Calculates the reverse compliment of current sequence.
	 *
	 * @return Sequence object of the reverse compliment
	 */
	public Sequence reverseCompliment() {
		return new Sequence(header, reverseComplement(sequence), !isReversed);
	}

	private static String reverseComplement(String text) {
		StringBuilder reversed = new StringBuilder(text.length());
		for (int i = text.length() - 1; i >= 0; i--) {
			char code = text.charAt(i);
			reversed.append(COMPLEMENT_CODES.getOrDefault(code, code));
		}
		return reversed.toString();
	}

	/**
	 * Joins the parts of this sequence in another order or direction.
	 *
	 * @param parts the parts in their correct order
	 * @return the repaired sequence, which equals this one
	 */
	Sequence repair(List<SequencePart> parts) {
		return new Sequence(this, parts);
	}

	/**
	 * Returns the sequence as it was submitted: this one, unless it was repaired.
	 */
	Sequence getSubmitted() {
		return source == null ? this : source;
	}

	/**
	 * Returns how a sequence was repaired of which parts were joined
	 * incorrectly.
	 *
	 * @return the parts of the input sequence in their correct order; empty if
	 * the sequence was not repaired
	 */
	List<SequencePart> getRepairedParts() {
		return repairedParts;
	}

	@Override
	public boolean equals(Object o) {
		if (o == this) { return true; }
		if (o == null) { return false; }
		if (!(o instanceof Sequence)) { return false;}
		Sequence s = (Sequence) o;
		if (source != null || s.source != null) {
			// a repaired sequence still is the sequence which was submitted
			return getSubmitted().equals(s.getSubmitted());
		}
		if (!s.isReversed.equals(this.isReversed)) {
			s = s.reverseCompliment();
		}

		return new EqualsBuilder()
			.append(header, s.header)
			.append(sequence, s.sequence)
			.isEquals();
	}

	@Override
	public int hashCode() {
		if (hash != 0) {
			return hash;
		}
		if (source != null) {
			return source.hashCode();
		}
		Sequence s = this;
		if (this.isReversed) {
			s = reverseCompliment();
		}
		hash = new HashCodeBuilder(6945227, 231285)
			.append(s.header)
			.append(s.sequence)
			.toHashCode();
		return hash;
	}

	@Override
	public String toString() {
		return String.format(">%s\n%s", header, sequence);
	}
}

package edu.stanford.hivdb.sequences;

/**
 * A part of an input sequence which was joined incorrectly.
 *
 * @param start position of its first base in the input sequence, from 1
 * @param end position of its last base in the input sequence
 * @param reverse whether the part is a reverse complement
 */
public record SequencePart(int start, int end, boolean reverse) {

	/** Returns the positions in the input sequence, such as <code>1-300</code>. */
	@Override
	public String toString() {
		return String.format("%d-%d", start, end);
	}

}

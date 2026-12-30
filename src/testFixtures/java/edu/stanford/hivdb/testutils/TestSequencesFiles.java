/*

    Copyright (C) 2017 Stanford HIVDB team

    Sierra is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Sierra is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

package edu.stanford.hivdb.testutils;

import java.io.InputStream;

import edu.stanford.hivdb.sequences.Sequence;
import edu.stanford.hivdb.utilities.FastaUtils;

public class TestSequencesFiles {

	public enum TestSequencesProperties
	{
		SMALL("test_sequences/AlgDataSet-small.txt", true),
		RT_DELETIONS_67("test_sequences/_RTDeletions67_n10.txt", true);

	    public final String propertyName;
	    public final boolean forRoutineTesting;

	    private TestSequencesProperties(final String propertyName, final boolean forRoutineTesting) {
	    	this.propertyName = propertyName;
	    	this.forRoutineTesting = forRoutineTesting;
	    }

	    @Override public String toString() { return propertyName; }
	}

	public static InputStream getTestSequenceInputStream(TestSequencesProperties testSequencesProperties)
	{
		return TestSequencesFiles.class.getClassLoader().getResourceAsStream(testSequencesProperties.propertyName);
	}

	/** Reads a sequence of GenBank which is stored in the test resources */
	public static Sequence readSequence(String accession) {
		return FastaUtils.readStream(
			TestSequencesFiles.class.getClassLoader()
			.getResourceAsStream("Sequences/" + accession + ".fasta")
		).get(0);
	}
}

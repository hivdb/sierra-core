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

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import org.apache.commons.lang3.builder.HashCodeBuilder;


import edu.stanford.hivdb.drugs.DrugClass;
import edu.stanford.hivdb.utilities.Json;
import edu.stanford.hivdb.viruses.Virus;

/** A type of mutations, such as major or accessory. */
public class MutationType<VirusT extends Virus<VirusT>> implements Comparable<MutationType<VirusT>> {

	private final String name;
	private final Integer ordinal;

	/**
	 * Reads the mutation types of a virus from their JSON file.
	 *
	 * @param <VirusT> the virus
	 * @param raw the content of the JSON file
	 * @param virusIns the virus
	 * @return the mutation types by name
	 */
	public static <VirusT extends Virus<VirusT>> Map<String, MutationType<VirusT>> loadJson(String raw, VirusT virusIns) {
		Map<String, MutationType<VirusT>> mutTypes = new LinkedHashMap<>();
		List<MutationType<VirusT>> mutTypeList = Json.loadList(raw, MutationType.class);
		for (MutationType<VirusT> mutType : mutTypeList) {
			mutTypes.put(mutType.getName(), mutType);
		}
		if (!mutTypes.containsKey("Other")) {
			throw new IllegalStateException("Required but lack of \"Other\" mutation type.");
		}
		return Collections.unmodifiableMap(mutTypes);
	}


	// lists the fields; the objects are created by Gson
	@SuppressWarnings("unused")
	private MutationType(String name, Integer ordinal) {
		this.name = name;
		this.ordinal = ordinal;
	}

	public String name() {
		return name;
	}

	public String getName() {
		return name;
	}

	public boolean isOther() {
		return name.toLowerCase(Locale.ROOT).equals("other");
	}

	/**
	 * Returns the name of the type for a drug class, such as "PI Major" or "RT Other".
	 *
	 * @param drugClass the drug class
	 * @return the name
	 */
	public String getFullName(DrugClass<VirusT> drugClass) {
		if (name.equals("Other")) {
			return String.format("%s Other", drugClass.getAbstractGene());
		}
		if (name.equals(drugClass.getName())) {
			return name;
		}
		else {
			return String.format("%s %s", drugClass.getName(), name);
		}
	}

	@Override
	public String toString() {
		return name();
	}

	@Override
	public boolean equals(Object o) {
		if (o == this) { return true; }
		// genes are singletons
		return false;
	}

	@Override
	public int hashCode() {
		return new HashCodeBuilder(195300943, 5629821)
			.append(name)
			.toHashCode();
	}

	@Override
	public int compareTo(MutationType<VirusT> o) {
		return ordinal.compareTo(o.ordinal);
	}
}

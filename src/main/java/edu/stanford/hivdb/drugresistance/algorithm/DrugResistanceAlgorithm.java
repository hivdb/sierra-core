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
package edu.stanford.hivdb.drugresistance.algorithm;

import java.io.ByteArrayInputStream;
import java.io.InputStream;
import java.io.Serializable;
import java.nio.charset.StandardCharsets;
import java.util.Collections;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

import org.apache.commons.lang3.StringUtils;
import org.apache.commons.lang3.builder.CompareToBuilder;
import org.fstrf.stanfordAsiInterpreter.resistance.xml.XmlAsiTransformer;

import edu.stanford.hivdb.viruses.Gene;
import edu.stanford.hivdb.viruses.Virus;

/** An algorithm in the ASI format (XML), with the drugs and levels it defines. */
public class DrugResistanceAlgorithm<VirusT extends Virus<VirusT>> implements Comparable<DrugResistanceAlgorithm<VirusT>>, Serializable {

	private static final long serialVersionUID = -6177916093946091256L;
	private final String name;
	private final String family;
	private final String version;
	private final String publishDate;
	private final transient String xmlText;
	private final transient String originalLevelText;
	private final transient String originalLevelSIR;
	private final transient Map<String, org.fstrf.stanfordAsiInterpreter.resistance.definition.Gene> geneMap;

	/** The XML is not a valid ASI file. The message is for the author of the file. */
	public static class InvalidAlgorithmException extends RuntimeException {

		private static final long serialVersionUID = 1L;

		private InvalidAlgorithmException(String name, Exception cause) {
			super(
				"Invalid ASI XML" + (name == null ? "" : " of algorithm \"" + name + "\"") + getReason(cause),
				cause);
		}

		private static String getReason(Throwable exc) {
			StringBuilder reason = new StringBuilder();
			for (; exc != null; exc = exc.getCause()) {
				if (exc instanceof RuntimeException && !(exc instanceof IllegalArgumentException)) {
					// for example a NullPointerException, which doesn't help the author
					break;
				}
				// the parser adds the name of a Java class to some messages
				String message = StringUtils.defaultString(exc.getMessage())
					.replaceAll("\\s*original error: \\S+Exception: ", ", ")
					.strip();
				if (reason.indexOf(message) < 0) {
					reason.append(": ").append(message);
				}
			}
			// a message can have a whole rule, with the error after it
			return StringUtils.abbreviateMiddle(reason.toString(), " ... ", 1000);
		}

	}

	private static <VirusT extends Virus<VirusT>> Map<String, org.fstrf.stanfordAsiInterpreter.resistance.definition.Gene> initGeneMap(
		String name, String xmlText, VirusT virus
	) {
		InputStream resource = new ByteArrayInputStream(xmlText.getBytes(StandardCharsets.UTF_8));
		Map<?, ?> geneMap;
		XmlAsiTransformer transformer = new XmlAsiTransformer(true);
		try {
			geneMap = transformer.transform(resource);
		} catch (Exception e) {
			throw new InvalidAlgorithmException(name, e);
		}
		Set<String> absGenes = new HashSet<>(virus.getAbstractGenes());
		return Collections.unmodifiableMap(geneMap
			.entrySet()
			.stream()
			// removes genes supported by algorithm but not by Virus implementation
			.filter(e -> absGenes.contains(e.getKey()))
			.collect(Collectors.toMap(
				e -> ((String) e.getKey()),
				e -> (org.fstrf.stanfordAsiInterpreter.resistance.definition.Gene) e.getValue()
			))
		);
	}

	private static Map<?, ?> getAlgorithmInfo(String name, String xmlText) {
		XmlAsiTransformer transformer = new XmlAsiTransformer(true);
		try {
			InputStream resource = new ByteArrayInputStream(xmlText.getBytes(StandardCharsets.UTF_8));
			return transformer.getAlgorithmInfo(resource);
		} catch (Exception e) {
			throw new InvalidAlgorithmException(name, e);
		}
	}

	public DrugResistanceAlgorithm(VirusT virus, String xmlText) {
		this(null, null, null, null, virus, xmlText);
	}

	public DrugResistanceAlgorithm(String name, VirusT virus, String xmlText) {
		this(name, null, null, null, virus, xmlText);
	}

	/**
	 * Reads an algorithm. Missing names and versions are taken from the XML.
	 *
	 * @param name the name, or null
	 * @param family the family, such as "HIVDB", or null
	 * @param version the version, or null
	 * @param publishDate the date of publication, or null
	 * @param virus the virus
	 * @param xmlText the XML of the algorithm
	 */
	public DrugResistanceAlgorithm(
		String name, String family, String version,
		String publishDate, VirusT virus, String xmlText
	) {
		Map<?, ?> algInfo = getAlgorithmInfo(name, xmlText);
		Map<?, ?> algNVD = (Map<?, ?>) algInfo.get("ALGNAME_ALGVERSION_ALGDATE");
		Map<?, ?> originalLevel = (Map<?, ?>) algInfo.get("ORDER1_ORIGINAL_SIR");
		this.name = name == null ? String.format("%s_%s", algNVD.get("ALGNAME"), algNVD.get("ALGVERSION")) : name;
		this.family = family == null ? (String) algNVD.get("ALGNAME") : family;
		this.version = version == null ? (String) algNVD.get("ALGVERSION") : version;
		this.publishDate = publishDate == null ? (String) algNVD.get("ALGDATE") : publishDate;
		this.originalLevelText = (String) originalLevel.get("ORIGINAL");
		this.originalLevelSIR = (String) originalLevel.get("SIR");
		this.xmlText = xmlText;
		this.geneMap = initGeneMap(name, xmlText, virus);
	}

	public String getName() {
		return name;
	}

	public String getDisplay() {
		return String.format("%s %s", family, version);
	}

	public String name() {
		return name;
	}

	public String getFamily() {
		return family;
	}

	public String getVersion() {
		return version;
	}

	public String getPublishDate() {
		return publishDate;
	}

	public String getOriginalLevelText() {
		return originalLevelText;
	}

	public SIREnum getOriginalLevelSIR() {
		return SIREnum.valueOf(originalLevelSIR);
	}

	public org.fstrf.stanfordAsiInterpreter.resistance.definition.Gene getASIGene(Gene<VirusT> gene) {
		return geneMap.get(gene.getAbstractGene());
	}

	public String getXMLText() {
		return xmlText;
	}

	/** Returns the name in a form that can be the value of a GraphQL enum. */
	public String getEnumCompatName() {
		String name = getName().replaceAll("[^_0-9A-Za-z-]", "_");
		name = name.replace("-stanford", "stanford").replace('-', 'p');
		if (name.matches("^\\d")) {
			name = "_" + name;
		}
		return name;
	}

	@Override
	public String toString() {
		return getName();
	}

	@Override
	public int compareTo(DrugResistanceAlgorithm<VirusT> other) {
		return new CompareToBuilder()
			.append(family, other.family)
			.append(version, other.version)
			.append(publishDate, other.publishDate)
			.toComparison();
	}

	@Override
	public boolean equals(final Object obj) {
		if (obj == this) { return true; }
		// require singleton
		return false;
	}

	@Override
	public int hashCode() {
		// equal only to itself, see equals()
		return System.identityHashCode(this);
	}

}

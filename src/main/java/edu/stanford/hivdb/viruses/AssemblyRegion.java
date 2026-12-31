package edu.stanford.hivdb.viruses;

import java.lang.reflect.InvocationTargetException;
import java.util.ArrayList;
import java.util.List;

import com.google.common.base.Strings;
import com.google.common.collect.Lists;

/**
 * A region of an assembled sequence: a gene or an untranslated region.
 *
 * @param <VirusT> the virus
 * @param <GeneSeqT> the type of a gene sequence
 * @param <T> the type of the region
 */
public abstract class AssemblyRegion<
	VirusT extends Virus<VirusT>,
	GeneSeqT extends WithGene<VirusT>,
	T extends AssemblyRegion<VirusT, GeneSeqT, T>
> implements WithGene<VirusT> {

	/** The kind of a region. */
	public static enum AssemblyRegionType {
		UNTRANS_REGION, GENE
	}

	private final String name;
	private final AssemblyRegionType type;
	private final Long refStart;
	private final Long refEnd;
	private final Gene<VirusT> gene;
	private final List<Long> trim;

	/**
	 * Creates a region of a class.
	 *
	 * @param <VirusT> the virus
	 * @param <GeneSeqT> the type of a gene sequence
	 * @param <T> the type of the region
	 * @param clazz the class of the region
	 * @param name the name
	 * @param type the kind of region
	 * @param refStart the first position in the reference genome
	 * @param refEnd the last position in the reference genome
	 * @param gene the gene of a gene region
	 * @param trim positions of bases to remove from a gene
	 * @return the region
	 */
	public static <
		VirusT extends Virus<VirusT>,
		GeneSeqT extends WithGene<VirusT>,
		T extends AssemblyRegion<VirusT, GeneSeqT, T>
	>
	T of(
		final Class<T> clazz,
		final String name,
		final AssemblyRegionType type,
		final Long refStart,
		final Long refEnd,
		final Gene<VirusT> gene,
		final List<Long> trim
	) {
		try {
			T instance = clazz
				.getDeclaredConstructor(
					String.class,
					AssemblyRegionType.class,
					Long.class,
					Long.class,
					Gene.class,
					List.class
				)
				.newInstance(name, type, refStart, refEnd, gene, trim);
			return instance;
		} catch (
			InstantiationException
			| IllegalAccessException
			| IllegalArgumentException
			| InvocationTargetException
			| NoSuchMethodException
			| SecurityException e
		) {
			throw new RuntimeException(e);
		}
	}

	/**
	 * Creates a region.
	 *
	 * @param name the name
	 * @param type the kind of region
	 * @param refStart the first position in the reference genome
	 * @param refEnd the last position in the reference genome
	 * @param gene the gene of a gene region
	 * @param trim positions of bases to remove from a gene
	 */
	public AssemblyRegion(
		final String name,
		final AssemblyRegionType type,
		final Long refStart,
		final Long refEnd,
		final Gene<VirusT> gene,
		final List<Long> trim
	) {
		this.name = name;
		this.type = type;
		this.refStart = refStart;
		this.refEnd = refEnd;
		this.gene = gene;
		this.trim = trim;
	}

	@Override
	public Gene<VirusT> getGene() { return gene; }

	public String getName() { return name; }
	public AssemblyRegionType getType() { return type; }
	public Long getRefStart() { return refStart; }
	public Long getRefEnd() { return refEnd; }

	/**
	 * Removes the bases at the trim positions from codons.
	 *
	 * @param codonList the codons of the gene
	 * @return the codons without the trimmed bases
	 */
	public List<String> trimCodonList(List<String> codonList) {
		List<Long> trim = this.trim == null ? Lists.newArrayList() : new ArrayList<>(this.trim);
		trim.sort(Long::compare);
		for (long napos0 : Lists.reverse(trim)) {
			napos0 --;
			int aapos0 = Math.toIntExact(napos0 / 3);
			int bp0 = Math.toIntExact(napos0 % 3);
			String codon = codonList.get(aapos0);
			int codonLen = codon.length();
			if (bp0 < codonLen) {
				if (bp0 == 2 || bp0 + 1 == codonLen) {
					// If the last bp of the codon is trimmed, don't keep the insertion
					codon = codon.substring(0, bp0);
				}
				else {
					codon = codon.substring(0, bp0) + codon.substring(bp0 + 1);
				}
			}
			codonList.set(aapos0, codon);
		}
		return codonList;
	}

	/**
	 * Assembles an untranslated region from its consensus.
	 *
	 * @param utr the untranslated region, or null
	 * @param strictAlign keep the length of the region in the reference
	 * @return the sequence of the region; Ns if there is none
	 */
	public String assemble(UntranslatedRegion utr, boolean strictAlign) {
		if (type != AssemblyRegionType.UNTRANS_REGION) {
			throw new RuntimeException(
				"UntranslatedRegion object passed to Non-UTR AssemblyRegion " + name
			);
		}
		int size = Math.toIntExact(refEnd - refStart + 1);
		if (utr == null || utr.getRefStart() > refEnd || utr.getRefEnd() < refStart) {
			return Strings.repeat("N", size);
		}
		// positive: the UTR starts after / ends before this region
		int padLeft = Math.toIntExact(utr.getRefStart() - refStart);
		int padRight = Math.toIntExact(refEnd - utr.getRefEnd());
		int trimLeft = Math.max(-padLeft, 0);
		int trimRight = Math.max(-padRight, 0);
		padLeft = Math.max(padLeft, 0);
		padRight = Math.max(padRight, 0);
		String consensus = utr.getConsensus();
		return (
			Strings.repeat("N", padLeft) +
			consensus.substring(
				trimLeft,
				strictAlign ?
					trimLeft + size - padLeft - padRight :
					consensus.length() - trimRight
			) +
			Strings.repeat("N", padRight)
		);
	}

	public abstract String assemble(GeneSeqT geneSeq, Strain<VirusT> targetStrain, boolean skipIns);
}

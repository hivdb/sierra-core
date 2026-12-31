package edu.stanford.hivdb.sequences;

import java.util.List;
import java.util.Map;

import edu.stanford.hivdb.viruses.Assembler;
import edu.stanford.hivdb.viruses.AssemblyRegion.AssemblyRegionType;
import edu.stanford.hivdb.viruses.Strain;
import edu.stanford.hivdb.viruses.UntranslatedRegion;
import edu.stanford.hivdb.viruses.Virus;

/** Assembles an aligned sequence for a strain. */
public class SequenceAssembler<VirusT extends Virus<VirusT>> extends Assembler<
	VirusT,
	AlignedGeneSeq<VirusT>,
	SequenceAssemblyRegion<VirusT>,
	SequenceAssembler<VirusT>
> {

	@SuppressWarnings("unchecked")
	public static <VirusT extends Virus<VirusT>>
	Map<Strain<VirusT>, SequenceAssembler<VirusT>> loadJson(
		String raw,
		VirusT virusIns
	) {
		return Assembler.loadJson(SequenceAssembler.class, SequenceAssemblyRegion.class, raw, virusIns);
	}

	public SequenceAssembler(Strain<VirusT> strain, List<SequenceAssemblyRegion<VirusT>> regions) {
		super(strain, regions);
	}

	/**
	 * Assembles the sequence from the regions of the assembler.
	 *
	 * @param alignedSeq the aligned sequence
	 * @param utrLookup the untranslated regions by name
	 * @param strictAlign put gaps where the sequence has deletions, and leave out insertions
	 * @return the assembled sequence
	 */
	public String assemble(
		final AlignedSequence<VirusT> alignedSeq,
		final Map<String, UntranslatedRegion> utrLookup,
		final boolean strictAlign
	) {
		StringBuilder cons = new StringBuilder();
		for (SequenceAssemblyRegion<VirusT> abr : getRegions()) {
			if (abr.getType() == AssemblyRegionType.UNTRANS_REGION) {
				/* System.out.printf(
					"name: %s; length: %d; actual: %d\n",
					abr.getName(),
					abr.getRefEnd() - abr.getRefStart() + 1,
					abr.assemble(utrLookup.get(abr.getName()), skipIns).length()
				); */
				cons.append(
					abr.assemble(utrLookup.get(abr.getName()), strictAlign)
				);
			}
			else { // type == GENE
				/* System.out.printf(
					"name: %s; length: %d; actual: %d\n",
					abr.getName(),
					abr.getGene().getNASize(),
					abr.assemble(
						alignedGeneSeqs.get(abr.getGene()),
						skipIns
					).length()
				); */
				Strain<VirusT> targetStrain = getStrain();
				cons.append(
					abr.assemble(
						alignedSeq.getAlignedGeneSequence(abr.getAbstractGene()),
						targetStrain,
						strictAlign
					)
				);
			}
		}
		if (strictAlign) {
			return cons.toString();
		}
		else {
			return cons.toString().replace("-", "").replaceAll("^N+|N+$", "");
		}
	}

}

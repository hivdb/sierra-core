package edu.stanford.hivdb.testutils;

import java.util.Locale;

import edu.stanford.hivdb.viruses.Virus;
import edu.stanford.hivdb.viruses.VirusDataLoader;

/**
 * Reads a virus from the folder "testvirus" of the test resources.
 *
 * The files are a frozen and reduced copy of the hivfacts data, so an update
 * of hivfacts never changes the results of these tests. See the README there.
 */
public class TestVirusDataLoader<T extends Virus<T>> extends VirusDataLoader<T> {

	// VirusDataLoader calls the getters in its constructor, before any field
	// of this class is set, so the settings come from the virus class.
	public interface Settings {
		String getFolder();
		String getMainStrainName();
		String getGeneNames();
	}

	private static final ThreadLocal<Settings> SETTINGS = new ThreadLocal<>();

	public static <T extends Virus<T>> TestVirusDataLoader<T> create(T virus, Settings settings) {
		SETTINGS.set(settings);
		try {
			return new TestVirusDataLoader<>(virus);
		} finally {
			SETTINGS.remove();
		}
	}

	private TestVirusDataLoader(T virus) {
		super(virus);
	}

	private String path(String name) {
		return "testvirus/" + SETTINGS.get().getFolder() + "/" + name;
	}

	@Override
	protected String getGenePattern() { return SETTINGS.get().getGeneNames(); }

	@Override
	protected String getVirusName() { return SETTINGS.get().getFolder().toUpperCase(Locale.ROOT); }

	@Override
	protected String getMainStrainText() { return SETTINGS.get().getMainStrainName(); }

	@Override
	protected String getStrainsResPath() { return path("strains.json"); }

	@Override
	protected String getGenesResPath() { return path("genes.json"); }

	@Override
	protected String getDrugClassesResPath() { return path("drug-classes.json"); }

	@Override
	protected String getDrugsResPath() { return path("drugs.json"); }

	@Override
	protected String getDRMsResPath() { return path("drms.json"); }

	@Override
	protected String getSDRMsResPath() { return path("sdrms.json"); }

	@Override
	protected String getTSMsResPath() { return path("tsms.json"); }

	@Override
	protected String getApobecsResPath() { return path("apobecs.json"); }

	@Override
	protected String getApobecDRMsResPath() { return path("apobec-drms.json"); }

	@Override
	protected String getAAPcntsResPath() { return path("aapcnt/rx-%s_subtype-%s.json"); }

	@Override
	protected String getCodonPcntsResPath() { return path("codonpcnt/rx-%s_subtype-%s.json"); }

	@Override
	protected String getMutTypesResPath() { return path("mutation-types.json"); }

	@Override
	protected String getMutTypePairsResPath() { return path("mutation-type-pairs.json"); }

	@Override
	protected String getMainSubtypesResPath() { return path("main-subtypes.json"); }

	@Override
	protected String getGenotypeReferencesResPath() { return path("genotype-references.json"); }

	@Override
	protected String getGenotypesRespath() { return path("genotypes.json"); }

	@Override
	protected String getAlgorithmsIndexPath() { return path("algorithms/versions.json"); }

	@Override
	protected String getCondCommentsResPath() { return path("conditional-comments.json"); }

	@Override
	protected String getAlignConfigResPath() { return path("alignment-config.json"); }

	@Override
	protected String getAssemblyConfigResPath() { return path("assembly-config.json"); }

	@Override
	protected String getAlgorithmsResPath() { return path("algorithms/%s_%s.xml"); }

}

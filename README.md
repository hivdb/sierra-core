# Sierra Core

[![Test](https://github.com/hivdb/sierra-core/actions/workflows/test.yml/badge.svg)](https://github.com/hivdb/sierra-core/actions/workflows/test.yml)

The Java library behind [Sierra](https://github.com/hivdb/sierra), the
genotypic resistance interpretation program of the Stanford University HIV Drug
Resistance Database. It aligns virus sequences, finds their mutations, assigns
the subtype and interprets drug resistance.

The library is not tied to one virus. The data of a virus (genes, drugs,
mutation lists, subtype references, algorithms) comes from outside, for example
from [hivfacts](https://github.com/hivdb/hivfacts) for HIV-1 and HIV-2. The
services for HIV, HBV, HCV, EBV and SARS-CoV-2 all use it.

## Where to find what

All packages are below `edu.stanford.hivdb`:

| Package | Content |
|---|---|
| `viruses` | The interface `Virus` and what describes a virus: strains, genes, the loader for its data |
| `sequences` | Alignment of consensus sequences, and the quality checks |
| `seqreads` | Codon counts from deep sequencing (NGS), cutoffs and histograms |
| `mutations` | Mutations, sets of mutations, and how frequent they are |
| `genotypes` | Subtyping, see [the rules](https://hivdb.stanford.edu/page/hiv-subtyper/) |
| `drugs` | Drugs and drug classes |
| `drugresistance` | Scores and levels from the algorithms, which [asi_interpreter](https://github.com/hivdb/asi_interpreter) evaluates |
| `comments` | Comments for the mutations found |
| `utilities` | FASTA, JSON, codon translation and other helpers |

The GraphQL API is in [sierra-graphql](https://github.com/hivdb/sierra-graphql).

## Use

There is no release on Maven Central. A service includes this repository and
asi_interpreter as Git submodules and lists both in its `settings.gradle`:

```groovy
include 'sierra-core', 'asi_interpreter'
```

To support another virus, extend `DefaultVirus` and give it a `VirusDataLoader`
that points to the data files. `TestVirus` and `TestVirusDataLoader` in
`src/testFixtures` are a small complete example.

Sequences are aligned by the program
[postalign](https://github.com/hivdb/post-align), which needs
[minimap2](https://github.com/lh3/minimap2). Set `POSTALIGN_PROGRAM` to its path
if it is not on the `PATH`.

## Tests

The tests need JDK 25, Gradle 9 and a checkout of asi_interpreter next to this
one, or `ASI_INTERPRETER_DIR` set to its path:

```bash
gradle check
```

This fails when the tests cover less than 90% of the lines (the report is in
`build/reports/jacoco/test/html`), or when a linter finds something:

- [Spotless](https://github.com/diffplug/spotless) checks the whitespace (the
  code is indented with tabs) and the imports. `gradle spotlessApply` fixes
  them.
- [Checkstyle](https://checkstyle.org) checks for some mistakes and for
  missing Javadoc on public classes and methods; its rules are in
  [config/checkstyle/checkstyle.xml](config/checkstyle/checkstyle.xml).
- [Error Prone](https://errorprone.info) and `javac -Xlint:all` check for bugs
  when the code is compiled. Warnings fail the build. Error Prone only runs
  when this repository is built alone, not as a submodule of a service.
- `javadoc` checks that the Javadoc comments are valid.

- The tests don't depend on hivfacts. They use two
  [test viruses](src/testFixtures/resources/testvirus/README.md) with fixed data.
- They don't run postalign. A script answers with
  [recorded output](src/testFixtures/postalign/replay.sh); its comments tell how
  to record the output for new test sequences.
- The test viruses and recorded output are Gradle
  [test fixtures](https://docs.gradle.org/current/userguide/java_testing.html#sec:java_test_fixtures),
  so that the tests of sierra-graphql can use them too.
- Tests with the current data of hivfacts and the real postalign are in the
  [sierra](https://github.com/hivdb/sierra) repository.

## License

GNU General Public License v3, see [COPYING](COPYING).

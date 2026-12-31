# Test viruses

The unit tests use two small viruses: `hiv1` has one strain, `hiv2` has two.
The Java classes are `TestVirus` and `TwoStrainVirus`.

The files are a frozen, reduced copy of hivfacts (commit 7cd1521a):

- HIV-1: only the subtypes A and B; the algorithms HIVDB 9.2, 9.8 and 10.2,
  ANRS 34 and Rega 10.0; codon prevalence only for all treatments and subtypes,
  and a made-up `codonpcnt/rx-art_subtype-B.json` with one codon of RT 215
  for the tests of usual sites by treatment and subtype.
- HIV-2: all algorithms; prevalence only for all treatments and subtypes.

Many expected values depend on these files, so don't replace them when hivfacts
changes. The current data is tested in the sierra repository.
`src/testFixtures/scripts/reduce_hivfacts.py` created them.

# Sierra Core - Utilities Package

## Tests

The unit tests need only a JDK (25) and a checkout of
[asi_interpreter](https://github.com/hivdb/asi_interpreter) next to this one, or
`ASI_INTERPRETER_DIR` set to its path:

```bash
gradle check
```

This fails when the tests cover less than 90% of the lines. The report is in
`build/reports/jacoco/test/html`.

- The tests don't depend on hivfacts. They use two
  [test viruses](src/test/resources/testvirus/README.md) with fixed data.
- They don't run postalign. A script answers with
  [recorded output](src/test/postalign/replay.sh); its comments tell how to
  record the output for new test sequences.
- Tests with the current data of hivfacts and the real postalign are in the
  [sierra](https://github.com/hivdb/sierra) repository.

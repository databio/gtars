# Expected outputs

The uniwig files here (`_start.wig`, `_start.bedGraph`, `_core.wig`,
`_core.bedGraph`) are hand-worked expected values for `tests/data/dummy.bed`
on `tests/data/dummy.chrom.sizes` (chr1, 20 bases), smoothed by 1. Never
regenerate them from uniwig's output: a file saved from the program holds
whatever bugs the program has, so the test then checks nothing. If the right
answer changes, work the new values out by hand from the input and show the
working in the test that reads the file. `_end.wig` is not read by any test.

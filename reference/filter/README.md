# References for filter_transcripts

`filter_transcripts` implements the rule of edgeR's `filterByExpr`. generate.R runs the
original function, edgeR 4.10.7 under R 4.6.1, on synthetic counts and on the pasilla counts
in benchmarks/pasilla/inputs.

```bash
python reference/filter/make_inputs.py
Rscript --vanilla reference/filter/generate.R
python reference/filter/manifest.py
```

make_inputs.py writes the count tables and cases.json, which lists every call: the table,
the grouping or design, and the settings that differ from the defaults. outputs/keep.json
has the row numbers, from 1, that R keeps in each case.

| Table | What it covers |
| --- | --- |
| whole | 400 transcripts in 12 samples, whole numbers. Many counts are exactly 10 and the median library is one of the samples or the mean of two, so exact ties are frequent |
| odd | The first 11 samples of whole |
| fraction | 400 transcripts in 7 samples with fractional estimated counts |
| wide | 300 transcripts in 45 samples, for the rule above large_n samples |
| pasilla | 10,107 real transcripts in 7 samples with fractional counts |

## Limit

Written on 2026-12-23 before the first comparison: in every case the same transcripts must
be kept, without exception.

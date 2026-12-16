# How nine centuries slunk out of a regression
## Frequency and the half-life of English irregular verbs

Brett Reynolds (2026) · [Preprint on LingBuzz](https://lingbuzz.net/lingbuzz/010616) · [Computational supplement](SUPPLEMENT.md)

Submitted to the *Journal of Language Evolution* on 16 December 2026.

What happens when we leave *slink* out of a study of 177 English irregular verbs? In the rarest frequency class, the modern count drops from one to zero. The published regression then stops following eight other verbs in 1100. The lost nine centuries explain why the estimated relationship weakens in the original frequency series.

![Class counts and fitted rates with all dates, with the rarest class observed only to 1100, and with slink omitted](results/jole-dates-fits.png)

The [class counts](jole-class-counts.csv) let you repeat the calculation. The [18 paired comparisons](results/jole-multiverse.csv) vary the source of frequency data, the date assigned to Middle English and the estimation method. See [Figure S4](results/jole-multiverse.png) for the pattern across choices.

### Run the public checks

From the repository root, with Python 3 and a virtual environment of your choice, run

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

The first CELEX comparison should give slopes of −0.509, −0.384 and −0.399. The middle fit shortens the observation period while *slink* is still present. The final fit removes it.

| Question | What the check does |
|---|---|
| How do the dates and the estimator affect the result? | Refits the dated regression and grouped survival model from the class counts. Checks the individual estimates against saved posterior summaries. |
| Which method recovers a known exponent more accurately? | Recomputes the [paired errors](jole-round6-checks/paired.txt) from estimates for 70,000 simulated histories. |
| Does curvature improve prediction? | Recomputes [score differences](frequency-shape/scores.csv) and paired standard errors from held-out predictions. |

The [input guide](INPUTS.md) identifies the separate inputs needed for verb-level refits and historical checks. The [supplement](SUPPLEMENT.md) gives model definitions, sensitivity analyses and full-run commands. The numbered check directories contain the calculation scripts and their recorded outputs.

### Citation

Reynolds, Brett. 2026. *How nine centuries slunk out of a regression: Frequency and the half-life of English irregular verbs*. [LingBuzz 010616](https://lingbuzz.net/lingbuzz/010616).

The original study is Lieberman, Michel, Jackson, Tang and Nowak (2007), [Quantifying the evolutionary dynamics of language](https://doi.org/10.1038/nature06137). See [source credits](historical/sources.tsv) and the [Source Sans Pro](figure-fonts/LICENSE.txt) and [Source Sans 3](figure-fonts/SourceSans3-LICENSE.md) font licences.

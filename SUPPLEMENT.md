# Computational supplement to *How nine centuries slunk out of a regression: Frequency and the half-life of English irregular verbs*

[Return to the article](https://lingbuzz.net/lingbuzz/010616) · [References](https://lingbuzz.net/lingbuzz/010616) · [Class ledger](jole-class-counts.csv) · [Reproduction instructions](#reproduce)

Of the 177 verbs classified as irregular in Old English, 145 still count as irregular in Middle English and 98 in Modern English. The model treats a loss of recorded irregular status as irreversible.

[Table S1](#varying-rates) explores differences among equally frequent verbs, and [Table S2](#additional-simulations) tests how well the methods recover a known exponent when those differences persist. [Tables S3–S5](#timing) examine the timing of losses, changes in the frequency gradient and gaps in documentation. For predictions about individual verbs see [Table S6](#identity), and for failed regressions see [Table S7](#failures). [Table S8](#estimates) gives the estimates with and without *slink*.

For an overview of how the results depend on the analysis, see the [exploratory multiverse](#multiverse). For decisions about individual verbs, see [What counts as survival?](#status) and [Additions to the cohort](#cohort).

<a id="status"></a>

## What counts as survival?

Cuskley et al. (2014) distinguish verbs entering or leaving the lexicon from verbs changing their inflection. Here the same verbs remain in view throughout, although speakers might increasingly favour a regular form for centuries before the classification changes.

For *sow*, *strew* and *swell*, *Cambridge Dictionary* gives *sowed*, *strewed* and *swelled* as simple pasts and lists *sown*, *strewn* and *swollen* among the participles. Lieberman and colleagues classify all three verbs as irregular in Modern English.

A verb can also acquire a new irregular form, as when *dove* emerged alongside *dived*, particularly in American English (Anderwald 2016, ch. 3). Lieberman and colleagues infer Middle English irregularity for *dive* from endpoints that are compatible both with uninterrupted survival and with loss followed by renewal.

Wright and Wright (1928, §411) record both strong and weak forms for *forsake* in Middle English. Knowing that both forms were available allows us to classify the verb under the study’s rule, but it tells us little about whether the irregular form was losing ground in everyday use.

## How to read the estimates

I use each verb’s share <var>f</var> of verb occurrences in the CELEX lexical database unless I specify another source. The annual rate at that frequency is exp(<var>α</var>) × (<var>f</var>/0.001)<sup><var>β</var></sup> / 1,200. A negative <var>β</var> means that more frequent verbs regularize more slowly. At <var>β</var> = −0.5, multiplying frequency by four halves the rate and doubles the half-life.

The two periods run from 800 to 1100 and from 1100 to 2000 unless I move both the middle observation and the boundary to 1200. To ask whether regularization sped up or slowed down, I allow the annual rate to differ between periods. I multiply it by exp(−<var>δ</var>/2) in the first period and exp(<var>δ</var>/2) in the second. The opposite adjustments keep the geometric mean of the two rates fixed. With a common <var>β</var>, the late rate divided by the early rate is exp(<var>δ</var>) at every frequency.

I used independent normal priors with means and standard deviations of −1.5 and 1.5 for <var>α</var>, 0 and 0.6 for <var>β</var> and 0 and 1 for <var>δ</var>. For <var>δ</var>, moving one standard deviation either way from zero (equal rates) makes one rate about 2.7 times the other. In constant-rate fits I fixed <var>δ</var> at zero. Brackets give the 5th and 95th posterior percentiles. For the half-life multiplier I raise 4 to the negative posterior mean of <var>β</var>, which gives a different estimate from averaging the transformed values.

For the constant-rate estimates I evaluated the posterior on two grids. The fine grid has 222 equally spaced values of <var>β</var> from −1.6 to 0.6 and 282 of <var>α</var> from −5 to 2. The smaller grid uses 111 × 141 values over the same ranges. For the period model I also vary <var>δ</var>, usually between −4 and 4.

<a id="varying-rates"></a>

## When equally frequent verbs differ

Imagine two groups of equally frequent verbs. In one group every verb regularizes at the same rate, while in the other some regularize quickly and others slowly. As the slower verbs come to predominate among the survivors in the second group, the group’s expected rate falls even though no individual verb’s rate changes.

To see how much this selection among survivors could affect the English estimates, I let each verb’s rate differ from the rate predicted by its frequency. Table S1 compares identical rates at a given frequency with two illustrative alternatives in which the standard deviation of the rates is about 71% or 100% of their mean.

**Table S1.** What happens when verbs of the same frequency differ in their rates? The constant-rate fit gives the mean exponent and its fourfold half-life multiplier. A separate fit with a break at 1100 gives the median ratio of annual rates. Each row fixes the variance of the rate multiplier.

| Variance of rate multiplier | Mean <var>β</var> | Fourfold half-life multiplier | Median late/early rate ratio |
|---:|---:|---:|---:|
| 0 | −0.506 | 2.02 [1.73, 2.34] | 0.92 [0.62, 1.36] |
| 0.5 | −0.579 | 2.23 [1.85, 2.69] | 1.18 [0.78, 1.79] |
| 1 | −0.637 | 2.42 [1.96, 3.00] | 1.48 [0.96, 2.33] |

I multiplied each verb’s rate by a positive random variable <var>Z</var> drawn once for that verb and held fixed across periods. The gamma distribution lets us average survival probabilities over positive multipliers analytically. For positive variance <var>v</var>, <var>Z</var> has a gamma distribution with shape and rate both 1/<var>v</var>, giving it a mean of 1 and a standard deviation of √<var>v</var>. I assume the multipliers are independent of frequency and of one another. A shared effect for verbs in the same inflectional pattern would require a different model.

I calculated the cumulative hazard <var>H</var> by multiplying each annual rate by the years it applies and adding across periods. Given <var>Z</var>, the chance of survival is exp(−<var>Z</var> × <var>H</var>), so averaging over <var>Z</var> gives

<var>S</var>(<var>H</var>) = (1 + <var>vH</var>)<sup>−1/<var>v</var></sup>.

At zero variance, survival is exp(−<var>H</var>). Let <var>H₁</var> and <var>H₂</var> be the cumulative hazards from 800 to the middle and final dates respectively. Early loss has probability 1 − <var>S</var>(<var>H₁</var>). Every final survivor also survived to the middle date, so subtracting final survival from middle survival leaves the probability of late loss, <var>S</var>(<var>H₁</var>) − <var>S</var>(<var>H₂</var>). Averaging over each entire history keeps the same multiplier across periods.

For positive variance and a constant underlying annual rate <var>λ</var>, the time until half the group have regularized is (2<sup><var>v</var></sup> − 1)/(<var>v</var><var>λ</var>). When we compare frequencies under a common <var>v</var>, the factor multiplying 1/<var>λ</var> cancels. So the half-life ratio remains 4<sup>−<var>β</var></sup> even though the fitted <var>β</var> changes with <var>v</var>.

The last column of Table S1 compares rates across periods for a verb with a fixed <var>Z</var>. The average rate among survivors can change differently as the group’s composition changes.

How much apparent slowing can this produce? I generated expected outcome probabilities at the individual CELEX frequencies with <var>α</var> = −1.5, <var>β</var> = −0.5, a boundary at 1100 and no period change. I then fitted the model with a period contrast and no variation within frequency by maximizing the expected log likelihood. The implied late/early ratios were 1.00, 0.80 and 0.70 in order of increasing variance.

<a id="additional-simulations"></a>

## Additional simulations

**Table S2.** Four exploratory settings added after the original 14. Each has 5,000 histories, <var>β</var> = −0.5, <var>α</var> = −1.5 and no period change. The table uses only histories on which both estimators succeeded. Positive bias means a shallower slope. I subtract the grouped fit’s root mean squared error (RMSE) from the regression’s. The final column gives the Monte Carlo standard error of that gain.

| Generating frequency | Variance | Pairs | Regression bias | Grouped bias | RMSE gain | Standard error |
|---|---:|---:|---:|---:|---:|---:|
| Individual | 0.5 | 4,986 | +0.099 | +0.088 | 0.0196 | 0.00060 |
| Individual | 1 | 4,986 | +0.140 | +0.125 | 0.0221 | 0.00058 |
| Class centre | 0.5 | 4,983 | +0.068 | +0.056 | 0.0204 | 0.00065 |
| Class centre | 1 | 4,981 | +0.114 | +0.098 | 0.0233 | 0.00059 |

I first sampled survival to the middle date with probability <var>S</var>(<var>H₁</var>). Only those survivors enter the second interval, so I divide the probability of reaching the final date by the probability of reaching the middle date to get <var>S</var>(<var>H₂</var>)/<var>S</var>(<var>H₁</var>). This yields the same joint distribution as drawing a persistent multiplier and then sampling the history conditional on it.

Neither fit allows for this variation, and the comparisons are correlated because the scenarios share random draws. Grouped maximum likelihood improves on the regression in all four comparisons even though both methods underestimate the strength of the frequency gradient.

<a id="timing"></a>

## What timing and classification contribute

Timing matters more when we ask whether regularization sped up. With the published classifications and 1100 as the middle date, I estimate a late-to-early rate ratio of 0.92 (90% posterior interval 0.62 to 1.36). Moving the middle date to 1200 raises the estimate to 1.34 (0.91 to 1.99), though both intervals include 1. The corresponding constant-rate half-life multipliers differ much less, at 2.02 and 1.94.

**Table S3.** How does the timing of loss affect the estimate? Each row uses the fine grid and keeps the same 98 survivors and 79 losses. When either interval is possible, the probability of loss is 1 − <var>S</var>(<var>H₂</var>). The multiplier uses the mean exponent.

| Information used | Mean <var>β</var> | Fourfold multiplier and 90% interval |
|---|---:|---:|
| All recorded timings | −0.506 | 2.02 [1.73, 2.34] |
| Timing open for the 32 early losses | −0.469 | 1.92 [1.64, 2.25] |
| Timing open for all 79 losses | −0.567 | 2.19 [1.83, 2.65] |

In the original table, all 47 late losses have a Middle English source for irregularity, whereas none of the 32 early losses does. Of those early losses, 3 fall in class 6, 21 in class 5 and 8 in class 4. The absence of a citation for irregularity tells us little about the evidence for a regular form.

Because the second row of Table S3 selects cases by their recorded outcome, it measures sensitivity without correcting for missing evidence. The 22 inferred middle labels all concern modern survivors and add no timing information under irreversible loss.

How much does the half-life multiplier depend on which irregular forms count? I give four decimal places here to show how little the estimates change. The full fit gives 2.0158, compared with 2.0152 if I omit *dive*. Omitting *sow*, *strew* and *swell* gives 2.0241, while assigning all three to early or late losses gives 2.0282 or 2.0245 respectively.

Like *dive*, *dig* has an inferred Middle English classification. Omitting the pair gives 2.01. To test how much the distinction between survival and renewal could matter, suppose both verbs lost their original irregular forms and acquired new ones. Counting the original forms as early losses gives 1.99 and counting them as late losses gives 2.00. Neither hypothetical history assigns a date to the innovation. For comparison, leaving out all 22 survivors with inferred middle labels gives 1.98.

<a id="split-slopes"></a>

### Separate frequency slopes

Carroll, Svare and Salmons (2012) distinguish changes across periods from differences among inflectional patterns in German. Here I ask whether the English frequency gradient itself changes across the two intervals.

With the published labels, the median change in <var>β</var> at 1100 was −0.04 (90% interval −0.25 to 0.17), leaving the direction open.

I retained the shared baseline and log rate contrast of the period model, with independent normal priors of mean zero and standard deviation 0.6 for the early and late exponents. I integrated over both exponents conditional on the intercepts and then formed their joint posterior. With distinct exponents the ratio of intercept rates applies at the reference frequency of 0.001.

**Table S4.** Posterior medians and central 90% intervals for the difference. The median of the difference can differ from the difference of medians.

| Boundary and grid | Early <var>β</var> | Late <var>β</var> | Late minus early <var>β</var> |
|---|---:|---:|---:|
| 1100, standard | −0.48 | −0.52 | −0.04 [−0.24, 0.18] |
| 1100, double resolution | −0.48 | −0.51 | −0.04 [−0.25, 0.17] |
| 1200, standard | −0.46 | −0.52 | −0.06 [−0.26, 0.16] |

The standard grid uses steps of 0.02 for each <var>β</var> from −2.4 to 1.6, 0.05 for <var>α</var> from −5 to 2 and 0.1 for <var>δ</var> from −4 to 4. The period intercepts <var>α</var> ± <var>δ</var>/2 range between −7 and 4 in steps of 0.05. Double resolution halves every step. The estimate above Table S4 uses the finer grid at 1100. Halving and doubling the slope prior standard deviation on the standard grid left zero within every difference interval.

<a id="citations"></a>

### Citation gaps

Of the 36 verbs in CELEX class 5 that regularized by the final date, fifteen have a Middle English citation for irregularity, as do ten of the fourteen modern survivors. If every late loss received a citation, there were fifteen late losses. If late losses had the survivors’ citation probability of 10/14, we’d expect 15 citations from 21 late losses. These illustrations use observed proportions, whereas the fitted model uses individual frequencies.

At a given frequency let <var>q</var> be the probability of still being irregular at the middle date given eventual loss. Let <var>d</var><sub>L</sub> be the probability of a citation for such a verb and <var>d</var><sub>S</sub> the corresponding probability for a modern survivor. Under irreversible loss, survivors tell us about <var>d</var><sub>S</sub>.

Among verbs that eventually regularize, a Middle English citation for irregularity requires two things. The verb has to survive to the middle date and someone has to record its irregular form. The proportion cited among eventual losses thus estimates the product <var>q</var> × <var>d</var><sub>L</sub>. Few citations could mean that few verbs survived or that few survivors were cited. The survival model imposes a common relationship across frequencies.

The published coding puts all 32 uncited losses in the first period. What if some verbs were still irregular in Middle English but went uncited? I gave each frequency class its own citation probability <var>d</var>, common to later losses and modern survivors within the class, with independent uniform priors between zero and one.

Of the 98 modern survivors, 76 have a citation and 22 lack one. Their likelihood contributions are <var>S</var>(<var>H₂</var>) × <var>d</var> and <var>S</var>(<var>H₂</var>) × (1 − <var>d</var>). The 47 cited losses contribute [<var>S</var>(<var>H₁</var>) − <var>S</var>(<var>H₂</var>)] × <var>d</var>. Each of the 32 uncited losses contributes

1 − <var>S</var>(<var>H₁</var>) + [<var>S</var>(<var>H₁</var>) − <var>S</var>(<var>H₂</var>)] × (1 − <var>d</var>).

Here 1 − <var>S</var>(<var>H₁</var>) allows for early loss, while the second term allows an irregular verb to go uncited and regularize later. I integrated the likelihood within each class over its citation probability before combining the classes. I used Gauss–Jacobi quadrature, which integrates the resulting polynomial exactly apart from rounding. The fit uses individual frequencies, a shared <var>β</var> and zero variance in Table S1’s rate multiplier.

The median late-to-early rate ratio was 3.04 [1.42, 8.55] at 1100 and 4.06 [1.97, 10.69] at 1200. Sharing one citation probability across all classes gave 2.13 [1.14, 5.02] and 2.96 [1.62, 6.60]. These estimates depend on treating the missing references as gaps in observation. The original verb table doesn’t say whether grammarians found positive evidence of regular forms or searched equally hard for both groups.

#### What if the two groups had different chances of being cited?

After assigning <var>d</var><sub>S</sub> an independent uniform prior in each class, I multiplied the corresponding odds by a fixed factor <var>r</var> to obtain the odds for late losses. Thus <var>d</var><sub>L</sub> = <var>r</var> × <var>d</var><sub>S</sub> / (1 − <var>d</var><sub>S</sub> + <var>r</var> × <var>d</var><sub>S</sub>). In the likelihood above, I used <var>d</var><sub>S</sub> for modern survivors and <var>d</var><sub>L</sub> for losses.

I use equal odds as a reference and halve or double the odds for late losses to explore both directions. Factors of 4 and 16 approach the limiting case in which every late loss is cited and we recover the published timing.

**Table S5.** Sensitivity to citation odds at the 1100 boundary. Odds compare late losses with modern survivors. The period fit gives the median ratio of annual rates, its central 90% interval and the expected number of the 32 uncited losses that occurred late. A separate constant-rate fit gives the fourfold half-life multiplier.

| Citation odds ratio | Late/early rate | Expected late losses among 32 | Half-life multiplier |
|---:|---:|---:|---:|
| ½ | 4.53 [1.95, 13.14] | 23.4 | 1.96 |
| 1 | 3.04 [1.42, 8.55] | 19.3 | 1.96 |
| 2 | 1.88 [1.02, 4.33] | 13.0 | 1.97 |
| 4 | 1.32 [0.81, 2.41] | 7.1 | 1.99 |
| 16 | 0.99 [0.66, 1.51] | 1.6 | 2.00 |
| Complete | 0.92 [0.62, 1.36] | 0.0 | 2.02 |

Across these assumptions the median rate ratio ranges from 0.92 to 4.53, while the constant-rate multiplier varies only from 1.96 to 2.02 (Figure S1). The examples leave open how far the historical rate ratio might lie outside that range.

![As the assumed citation advantage of late losses grows, the median rate ratio falls from 4.53 to 0.92 while the half-life multiplier stays near two.](results/jole-citation.png)

**Figure S1.** Sensitivity to citation assumptions for the 177 verbs at the 1100 boundary (Table S5). Each row compares the odds of citation for late losses with those for modern survivors. Complete citation means every late loss is cited. The left panel shows posterior medians and central 90% intervals on a logarithmic scale, with a line at equal rates. The right panel uses an expanded linear scale (1.94 to 2.06) for the constant-rate estimates. The dashed line marks the predicted doubling of half-life for a fourfold frequency difference.

I summed over possible numbers of uncited late losses in each class. I integrated over each class’s citation probability with 168 Gauss–Legendre nodes, over <var>α</var> and <var>β</var> with 84 nodes each and over <var>δ</var> with steps of 0.04. For comparison, I used the smaller grid of 111 <var>β</var> values and 141 <var>α</var> values, interpolated the likelihood as a polynomial in the late-loss citation probability and integrated it at 56 nodes. The two calculations agreed on the period quantiles to within 0.2%. The constant-rate calculation used the smaller grid.

The estimated rate ratio also depends on the prior for <var>δ</var>. With equal citation chances, halving the prior standard deviation gave a median rate ratio of 1.91 and doubling it gave 5.00. With complete citation of late losses the corresponding medians were 0.93 and 0.91. For this check I expanded the ranges for <var>α</var> and <var>δ</var> to [−8, 4] and [−8, 8], used 132 nodes for <var>α</var> and <var>β</var> and a step of 0.08 for <var>δ</var>.

<a id="past-forms"></a>

#### Two checks against Middle English forms

Lieberman et al. (2007, Supplement §S1) code *seethe* and *yell* as regular in Middle English. In the [parsed Middle English corpus described below](#historical), the *South English Legendary* has past-tense *sod=e* for cooking fish (CORP145SELT.490) and *+gal* for yelling (CORP145SELT.827 and .2257). I retain the corpus transcription. Compare the present *Se+t=e+t* (DIGBY86BEDE.137) and the infinitive *+gell=e* (CORP145SELT.800). These examples establish use in a text while leaving the date of loss open.

When I checked the [provisional lexical matches](INPUTS.md) for all 32 early losses, fourteen labels matched at least one verb token and nine returned tokens tagged as past tense. A failed match tells us little about a verb’s history.

Moving only *seethe* and *yell* to the later period lowers the constant-rate multiplier from 2.02 to 2.01 and raises the late-to-early rate ratio from 0.92 to 1.02 [0.69, 1.52]. How we interpret [missing citations across the cohort](#citations) matters much more for estimating the change in rate.

<a id="pattern"></a>

### Pattern membership

Why might frequent verbs stay irregular longer? If frequent verbs disproportionately belong to patterns that help speakers maintain irregular forms by analogy, we could observe the same gradient even if repetition itself had no effect.

I removed *arise* with *rise* and, in a separate fit, *stand* with *understand*. I also tested *drag* and *draw* together without assuming that they share a root. No deletion changed the CELEX regression exponent by as much as 0.010 or the individual posterior mean by as much as 0.006. Although these checks cover a few possible shared roots, a pattern shared by many unrelated verbs could have a larger effect.

In an exploratory [Old English crosswalk](INPUTS.md), 125 verbs have exclusively strong labels among the matched entries. Fitting that subset gives a multiplier of 2.13 [1.78, 2.58]. The other 52, including mixed and uncertain links, give 2.09 [1.61, 2.73]. These broad labels can’t resolve dependence within particular patterns.

I drew the labels from Old English conjugation templates in [Kaikki’s extraction of English Wiktionary](https://kaikki.org/dictionary/Old%20English/). The [source list](historical/sources.tsv) identifies the versions. The [matching code](historical/cohort.py) combines descendant entries, English etymologies and earlier headword matches. I call a verb strong or weak here only when all matched class codes agree. These labels alone can’t establish which Middle English variants a grammar should have recorded.

Table S5 assumes a common citation probability for modern survivors within each frequency class. But 65 of the 72 modern survivors with only strong labels have a Middle English citation, compared with one of 13 with only weak labels. The contrast also appears within the third frequency class, with 21 of 24 and one of six respectively.

Thirteen survivors fall outside these two groups. Differences in coverage, classification and composition could all contribute to the contrast in citation rates.

To check sensitivity to this mix, I repeated the timing analysis on the 125 verbs with only strong labels. This changes both the sample and the loss histories. With a boundary at 1100, the published classification gives a median rate ratio of 1.33 [0.82, 2.20]. Equal citation chances give 3.43 [1.50, 9.87]. When the odds of citation for later losses are four times those for modern survivors, the estimate falls to 1.70 [0.96, 3.55].

<a id="historical"></a>

### Historical frequency

The main fits use modern frequency as a stand-in for frequency over twelve centuries. When Lieberman et al. (Supplement, Figure S2) compared CELEX with Middle English corpus frequencies for 50 verbs, five differed more than tenfold. Smaller differences can still move a verb across a class boundary. As the simulations suggest, using individual frequencies can lose its advantage if the frequencies governing survival differed from those we observe.

Of the 145 verbs classified as irregular in Middle English, 67 have entries in the [historical frequency file](INPUTS.md). Ten of these regularize later. I compared CELEX with [*A Parsed Linguistic Atlas of Early Middle English*](https://www.amc.lel.ed.ac.uk/amc-projects-hub/project/p-laeme-a-parsed-linguistic-atlas-of-early-middle-english/) (PLAEME) over this later interval. I selected verbs by their entries in the file, so the sample includes *slit*, whose Middle English count is zero. To retain *slit* when taking logarithms, I added ½ to every Middle English count.

I estimated a median exponent of −0.56 [−0.86, −0.30] with CELEX and −0.32 [−0.60, −0.04] with PLAEME. Adding 0.1 or 1 instead gave −0.24 or −0.36.

To check sensitivity to the sparsest counts, I repeated both fits for the 64 verbs with at least five Middle English occurrences. Adding ½ increases a count of five by 10% and larger counts by less. With nine losses in this sample, the estimates were −0.62 [−0.94, −0.34] with CELEX and −0.52 [−0.96, −0.10] with PLAEME plus ½.

The gap between the two slopes narrows from 0.24 to 0.10 when we omit the three least attested verbs.

I centred log counts within each series and sample. The log cumulative hazard at the geometric mean had a normal prior with mean −2 and standard deviation 2, independent of the usual <var>β</var> prior. I used steps of 0.1 between −10 and 3 for the intercept and 0.02 between −2.4 and 1.6 for <var>β</var>.

The [corpus](https://datashare.ed.ac.uk/items/8e7c5ad9-c030-4944-86b1-7e12545f0158) by Truswell, Alcorn, Donaldson and Wallenberg (2018) draws on Meg Laing’s *A Linguistic Atlas of Early Middle English*. The corpus and derived Middle English aggregates carry the [Creative Commons Attribution–NonCommercial–ShareAlike 4.0 licence](https://creativecommons.org/licenses/by-nc-sa/4.0/).

<a id="detection"></a>

### Detection

To isolate differences in opportunities for detection, I let the irregular share fall from 20% at the middle date to 1% at the final date for every verb. I modelled independent samples with an expected total of <var>N</var> verb occurrences at each date. The irregular count for a verb follows a Poisson distribution with mean <var>N</var> × <var>f</var> × irregular share. All verbs start out irregular. Under the continuity assumption, detection at either date establishes middle irregularity, whereas modern irregularity requires detection at the final date.

For a Poisson count with mean <var>μ</var> the probability of zero is exp(−<var>μ</var>). To miss a verb at the middle date under the continuity rule, we have to miss its irregular forms in both independent samples. Multiplying the two probabilities of zero adds 0.20 and 0.01 in the exponent. The probabilities of a positive classification at the middle and final dates are 1 − exp(−0.21 × <var>N</var> × <var>f</var>) and 1 − exp(−0.01 × <var>N</var> × <var>f</var>).

I maximized the expected log likelihood of the constant-rate individual model. For samples of 100,000, one million and ten million occurrences, the fitted exponents were −0.61, −0.82 and −1.34.

As the sample grows, the expected number of losses by the final date falls from 121 to 57 to 10, with apparent losses increasingly concentrated among rare verbs. With complete detection there’d be no losses to estimate a slope from. Giving each verb the same expected count at each date, <var>N</var> times the cohort’s mean frequency, gives identical classification probabilities and a slope of zero. This example can’t measure bias in the historical grammars.

## Frequency data

I constructed two further series from Kilgarriff’s British National Corpus (BNC) frequency lists. I summed counts across inflected forms, combining verbs that share a spelling even when their meanings differ. BNC0 omits tokens tagged ambiguously between a verb and another part of speech, while BNC0.5 gives them half weight. The denominators are 17,848,146 and 18,590,626 verb occurrences respectively.

The [class ledger](jole-class-counts.csv) gives boundaries and risk sets for all 18 classes across CELEX, BNC0 and BNC0.5. All three series use the same recorded and inferred labels.

The original program uses the four lowest-frequency classes (lines 57–58 and 703). In the half-weight series we can include a fifth. The second most frequent class has counts of 11, 11 and 10, so we can estimate a positive decay rate for it. Fitting the five classes to 174 verbs gives −0.445 with *slink* and −0.441 without it (173 verbs). Although adding the class shifts the starting estimate by 0.090, omitting *slink* still changes it very little.

The BNC list labels 33 occurrences of *slunk* as verb base forms and another 17 as ambiguous between noun and base form. The [matching rules](frequency/bnc.py) miss both sets. Adding 33 to the count of *slink* in BNC0 and 41.5 in BNC0.5 leaves the denominators unchanged, since they already include these tokens.

With this adjustment, the two full individual estimates of <var>β</var> become −0.513 and −0.509. The frequency classes and regression results stay the same. Without the sentences themselves, the tags give us little basis for estimating the share of past uses that were irregular.

<a id="reconstruct"></a>

## Reconstructing the rate

The original paper presents two related calculations. Its Figure 1b compares the initial and final counts separately for Old and Middle English starting points. I obtain rate exponents of −0.517 and −0.483. Its Figure 2b uses dates to estimate half-lives and reports an exponent of about +0.50. Only the dated procedure examined here switches to an earlier end date when a class runs out of survivors.

The [study inputs](INPUTS.md) keep the manuscript and archive counts separate, with denominators of 3,310,984 and 1,775,933 respectively. The frequency column in Lieberman et al.’s supplement already gives proportions. In [study.py](study.py), six equal intervals run from log₁₀(0.99 × minimum) to log₁₀(maximum) + 0.001. The small extensions at either end keep even the most and least frequent verbs strictly inside the range. I re-create boundaries for each source and freeze them within each deletion comparison. Geometric midpoints are 6.983-fold apart for the manuscript.

On the natural-log scale the annual rate for the rarest CELEX class is 0.00215628. With the last date omitted it becomes 0.00095894.

In units of one log-frequency step, the four class centres lie −1.5, −0.5, 0.5 and 1.5 steps from their mean. In a least-squares slope, each response has weight equal to its predictor’s deviation from the mean divided by the sum of squared deviations. The first point’s weight is thus −1.5/5 = −0.3 when we measure frequency in steps. To recover the slope on the log scale, we divide that weight by the spacing between adjacent log centres. Multiplying this weight by the change in log rate gives +0.12508.

The two-endpoint example in the body illustrates the difference in duration. Its long-window rate differs slightly from the fitted three-date rate.

In the [deletion results](historical/cohort_omissions.csv), select `source=CELEX`, `mid=1100` and `edges=frozen`. Each deletion appears twice because a separate ancestral reconstruction uses either five or six classes. Select `bins=5` for one copy of each result. Both copies give the same decay exponent (`beta`), calculated from four classes.

The [switch calculation](historical/cohort_switch.csv) separates the change of dates (`switch_first`) from the subsequent deletion (`delete_second`). The [cohort additions](historical/cohort_source_contrasts.csv) distinguish the regression estimate (`beta`) from the individual posterior mean (`mean`).

<a id="six"></a>

### Including classes with no losses

Of the six CELEX classes, the two outside the original regression have zero decay rates, whose logarithms are undefined. In the grouped likelihood, a class with <var>n</var> survivors out of <var>n</var> contributes the survival probability raised to the power <var>n</var>. Adding those two classes moves the grouped maximum likelihood estimate from −0.449 to −0.472. Omitting *slink* then moves it to −0.510, in the same direction as in the four-class comparison.

After generating the ledger, run `python3 jole-round6-checks/six.py` for the [four- and six-class comparisons](jole-round6-checks/six.py). Each output line gives the number of classes, the deletion indicator (1 omits *slink*), the maximum likelihood estimate, the posterior mean and the central 90% interval.

<a id="cohort"></a>

## Additions to the cohort

Lieberman et al. (2007, Supplement §S1) list 72 other modern irregulars with no recorded Old English source and caution that these zeros may reflect gaps in coverage.

On page 99 of the fourth edition of *An Anglo-Saxon Primer*, Sweet (1887) gives separate strong-verb glossary entries for *beginnan* (*begin*), *becuman* (*become*), and *behealdan* (*behold*). Lieberman et al. (2007) cite Sweet for *begin* and include it in the 177-verb cohort, but assign Old English zeros to *become* and *behold*.

Sweet also classifies *forbēodan* (*forbid*) and *forgiefan* (*forgive*) as strong on page 103 and *wiþstandan* (*withstand*) as strong on page 116. All five verbs, including *withstand*, have Old English zeros in the supplement.

Bosworth (1823, p. 192) illustrates *understand* and *withstand* together as compounds of *stand*. Only *understand* enters the cohort. The availability of separate entries leaves open how the researchers decided which compounds to include.

I added the five Sweet verbs to the cohort. Only *forbid* has a Middle English citation in the supplement, so I inferred continuity for the other four under the study’s convention. The CELEX regression barely changes, from −0.509 to −0.507, and the individual posterior mean moves from −0.506 to −0.503.

With a count of 40 in the manuscript series, *forsake* falls inside the original boundaries of the rarest class. Adding it alone gives counts of 13, 10 and 2. The individual posterior mean moves from −0.506 to −0.491. The regression uses class counts and centres, so replacing *slink* with *forsake* leaves every input to both stages unchanged. The [cohort contrasts](historical/cohort_source_contrasts.csv) report the individual and grouped results.

### What can be reconstructed?

Because these checks start with known modern irregulars, they can’t count missing verbs that regularized or disappeared from the lexicon. If frequent verbs are both better documented and more likely to retain an irregular past, the same variable affects observation and persistence. The examples establish gaps in coverage but give us no estimate of the resulting bias.

The same limitation applies to the ancestral reconstruction in Lieberman et al. (2007, Figure 3). To test whether the ancestral irregulars were a random subset, we’d need to know how many verbs of each frequency could have entered that subset, including regular verbs. The 177 selected irregulars alone can’t supply that denominator.

## Estimation and checking

I sum log survival and log failure probabilities over verbs at risk. In the grouped fit the binomial coefficients are constant in the parameters. To obtain the multiplier interval I transform the two <var>β</var> quantiles in reverse order.

On the fine grid, including both endpoints gives steps of 2.2/221 for <var>β</var> and 7/281 for <var>α</var>.

Figure S2 uses the smaller grid from the [earlier fits](results/posterior.csv). The period model adds 81 values of <var>δ</var> between −4 and 4.

Those steps of 0.1 can obscure whether an interval includes 1. For Table S1 and the [shared-slope comparison of 1100 and 1200](#timing), I integrated over <var>α</var> and <var>β</var> by Gauss–Legendre quadrature of order 84. I integrated a cubic spline through the marginal density of <var>δ</var> at steps of 0.05. Reducing the order to 52 moved every reported ratio quantile by less than 0.001.

<a id="identity"></a>

## Which verb survives?

I chose the rarest CELEX class after seeing how much influence *slink* had on the regression. For those twelve verbs, the constant-rate individual model gives a 73% chance of no survivors and a 21% chance of exactly one. If we condition instead on the nine Middle English survivors, the probability of one rises to 36%. That calculation answers a different question and incorporates information inferred from the very outcome we’re trying to predict.

![All three models give zero survivors the highest probability.](results/jole-prediction.png)

**Figure S2.** Predicted probability that zero, one, or two or more of the rarest CELEX class’s 12 Old English irregulars are still irregular today, from models fitted to the other five frequency classes with both later counts in the rarest class withheld. The three models use class centres, individual frequencies, and individual frequencies with a period change. English has one survivor. Rounding can make the percentages sum to 99 or 101.

I fitted the constant-rate individual model to the verbs outside each withheld group, using the smaller grid. I withheld both later classifications for every verb in the group. For each candidate I multiplied its survival probability by the probability that all the others regularize, then averaged over the posterior. Adding the results gives the [probability of one survivor](zero_predict.py). Dividing each result by that sum gives the candidate’s probability conditional on exactly one survivor.

**Table S6.** Predictions for the rarest class in each series and for the same twelve verbs across series. The last two columns condition on one survivor. Rank 1 marks the most likely survivor. A plus sign includes the additional *slunk* occurrences. The classes stay fixed within each pair.

| Frequencies | Group | Verbs | One survivor | *slink* given one | Rank |
|---|---|---:|---:|---:|---:|
| CELEX | CELEX | 12 | 21.2% | 11.6% | 4 |
| BNC0 | Own | 15 | 31.3% | 2.9% | 12 |
| BNC0 + | Own | 15 | 31.6% | 7.0% | 8 |
| BNC0.5 | Own | 12 | 24.5% | 3.5% | 10 |
| BNC0.5 + | Own | 12 | 25.4% | 10.0% | 4 |
| BNC0 | CELEX | 12 | 31.3% | 1.7% | 11 |
| BNC0 + | CELEX | 12 | 31.5% | 4.9% | 8 |
| BNC0.5 | CELEX | 12 | 29.8% | 1.6% | 11 |
| BNC0.5 + | CELEX | 12 | 30.2% | 5.5% | 7 |

The CELEX and BNC0.5 classes each contain twelve verbs, but their membership differs. With CELEX frequencies, *slink* gets about 1.4 times the equal chance of 1/12. All four BNC fits to the same group put it below that benchmark.

Among the twelve verbs in the rarest CELEX class, *slink* ranked eleventh under both BNC rules. Counting the additional *slunk* tokens moved it to eighth in BNC0 and seventh in BNC0.5. The probability of exactly one survivor changed by less than half a percentage point within each series. The adjustment matters more for predicting which verb survives than for predicting how many survive.

At a given parameter pair, start with the probability that all the verbs regularize. To make *slink* the sole survivor, replace its probability of regularizing with its probability of surviving. If its survival probability is <var>s</var>, this multiplies the original product by its survival odds, <var>s</var>/(1 − <var>s</var>). When <var>β</var> is negative, those odds increase with frequency. The posterior probability of a nonnegative <var>β</var> was below 0.000001 in every fit. In all nine fits the conditional ranking matched the frequency ranking.

To find out whether analogy improves that ranking, we’d need independent classifications of the patterns available to speakers and a test on further groups.

<a id="matched"></a>

## Matched comparisons

In the [paired calculation](jole-round6-checks/paired.txt), I compared the dated regression with two grouped fits. One drops the last interval for the rarest class whenever its final count is zero, while the other keeps both intervals. Both grouped fits succeeded on all 70,000 histories.

On the 4,989 histories where the regression succeeded under the individual-frequency baseline, fitting the counts jointly reduced root mean squared error by 0.0170. Keeping the final zero reduced it by a further 0.0039, for a total reduction of 0.0209. The first difference was positive in all 14 settings and the second in eight.

Both panels of Figure 3 in the article use histories on which all three fits succeeded. To check the comparison between the two grouped fits alone, I also used all 5,000 histories in each setting. Including the eleven additional baseline histories gives a reduction of 0.0039 (Monte Carlo standard error 0.0002).

Keeping the zero helped in eight settings and hurt in six, though three negative estimates were smaller than 0.0006 in magnitude. Under the individual-frequency design, the gain was 0.013 when the true late rate was higher and −0.0005 when it was lower.

The advantage of the full grouped fit over the regression varied with the outcome in the rarest class. In the individual-frequency baseline, the reduction in error among matched histories with one final survivor was 0.010 (standard error 0.001). Among those with none, the reduction was 0.028 (0.001). Splitting histories by the observed outcome changes the comparison, so the article gives the overall result.

<a id="failures"></a>

## Simulation precision and failures

How often did the full individual model’s 90% interval for <var>β</var> include the true exponent? On the coarser simulation grid, the baseline interval included −0.5 in 92% of histories generated at individual frequencies and 88% of those generated at class centres.

The [simulation code](zero_test.py) seeds NumPy’s generator with 42117, −1,000<var>β</var>, −1,000<var>α</var>, 100(<var>δ</var> + 2) and 1100, rounding the parameter terms to integers. Blocks after the first append their starting index. Blocks contain 1,000 histories when <var>δ</var> is zero and up to 300 otherwise. Both frequency designs share the draws. The coverage calculation uses the 111 × 141 grid and the first grid points where cumulative posterior mass reaches 5% and 95%.

For each matched history let <var>e₁</var> and <var>e₂</var> be the two errors in <var>β</var> and <var>R₁</var> and <var>R₂</var> the corresponding root mean squared errors across the <var>n</var> pairs. The [summary code](zero_summary.py) takes the sample standard deviation of <var>e₁</var>²/(2<var>R₁</var>) − <var>e₂</var>²/(2<var>R₂</var>) and divides it by √<var>n</var>. This estimates the Monte Carlo standard error of the difference in root mean squared errors.

**Table S7.** [Failed dated regressions](results/zero_failures.csv) per 5,000 histories in the initial 14 settings. Each column after baseline changes one parameter from <var>β</var> = −0.5, <var>δ</var> = 0 and <var>α</var> = −1.5. The [paired results](results/zero_paired.csv) give the sample sizes for each comparison.

| Generator | Baseline | <var>β</var> −0.35 | <var>β</var> −0.65 | <var>δ</var> −0.6 | <var>δ</var> +0.6 | <var>α</var> −1 | <var>α</var> −2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Class centres | 17 | 4 | 608 | 54 | 6 | 130 | 118 |
| Individual | 11 | 4 | 203 | 25 | 5 | 48 | 87 |

<a id="estimates"></a>

## Estimates with and without *slink*

**Table S8.** Decay exponents behind Figure 2 in the article. The regression and grouped maximum likelihood use the four lowest-frequency classes, with 164 verbs in CELEX and BNC0 and 163 in BNC0.5. The individual posterior means use all 177 verbs. Each deletion removes one verb and leaves the class boundaries fixed. Changes use unrounded estimates.

| Series | Estimator | With *slink* | Without *slink* | Change |
|---|---|---:|---:|---:|
| CELEX | Regression | −0.509 | −0.399 | +0.109 |
| CELEX | Grouped maximum likelihood | −0.449 | −0.489 | −0.040 |
| CELEX | Individual posterior mean | −0.506 | −0.527 | −0.021 |
| BNC0 | Regression | −0.486 | −0.519 | −0.034 |
| BNC0 | Grouped maximum likelihood | −0.470 | −0.516 | −0.045 |
| BNC0 | Individual posterior mean | −0.499 | −0.537 | −0.038 |
| BNC0.5 | Regression | −0.535 | −0.530 | +0.005 |
| BNC0.5 | Grouped maximum likelihood | −0.490 | −0.541 | −0.052 |
| BNC0.5 | Individual posterior mean | −0.493 | −0.533 | −0.040 |

<a id="paired-fits"></a>

![Omitting slink flattens the CELEX regression appreciably. The two BNC0.5 regression lines nearly coincide. Both survival fits steepen in all three series.](results/jole-paired-fits.png)

**Figure S3.** Fitted regularization rates with *slink* (solid blue) and without it (dashed red). Each row uses one frequency series. Both axes use the same logarithmic scales throughout. The numbers give the slopes in Table S8, with *slink* above and without it below. Within each row, all three fits span the centres of the four classes used in the regression. The individual lines show posterior mean log rates over that range.

<a id="multiverse"></a>

## Which conclusions depend on the analysis?

A fourfold difference in frequency predicts roughly a doubling of half-life. Does the same agreement extend to the influence of *slink*? I repeated the comparison with and without *slink* for every combination of the first three choices in Table S9. This is an exploratory multiverse. I chose some of the alternatives after seeing the results. All 18 comparisons draw on the same verb histories.

**Table S9.** Choices in the 18 comparisons and questions examined separately.

| Choice | Alternatives | Where compared |
|---|---|---|
| Frequency | CELEX, BNC with ambiguous tokens omitted (BNC0) or at half weight (BNC0.5) | Figure S4 |
| Middle English date | 1100 or 1200, keeping each verb’s classification fixed | Figure S4 |
| Estimation | Dated regression, grouped survival or individual survival | Figure S4 |
| Observation period | Stop at the middle date for the rarest class or follow it through 2000 | Article, Figures 1 and 3 |
| Shape of the relationship | Straight line, quadratic or smooth curve on logarithmic axes | [Table S10](#shape) |
| Historical evidence | Published classifications, alternative dates of loss or assumptions about missing citations | [Tables S3–S5](#timing) |

The last three choices need separate comparisons. A final count of zero prevents the published regression from using the full period. A curved relationship gives different slopes at different frequencies. Changing the interpretation of a missing citation can change the history we’re trying to predict.

<a id="specifications"></a>

![The half-life multiplier ranges from 1.81 to 2.11. Omitting slink steepens all twelve survival fits and flattens five of the six regressions. The exception is BNC0 at 1100.](results/jole-multiverse.png)

**Figure S4.** Each column pairs two fits. The dots at the bottom identify the frequency series, middle date and method. Read the top point against the left scale for the exponent with *slink* and the right scale for the corresponding half-life ratio at four times the frequency. The dashed line marks doubling. The middle panel orders the columns by the change in exponent when I omit *slink*. Shading marks the columns where the fitted line flattens. The [data file](results/jole-multiverse.csv) gives both estimates for each column.

With *slink* in the sample, the predicted half-life ratio ranges from 1.81 to 2.11. Removing *slink* steepens all twelve survival fits, whereas five of the six regressions flatten. As in Table S8, the regression and grouped model use the four lowest-frequency classes and the individual model starts with all 177 verbs. Class boundaries stay fixed within each pair.

Compare columns 8 and 15. Both regressions use BNC0, where the rarest class falls from 15 irregular verbs to 7 and then to 1. Dating the middle observation to 1100 gives those first eight losses 300 years to occur. Dating it to 1200 gives them 400. The same fall now implies a slower early rate. When the regression drops the final date on losing *slink*, the first choice steepens the fitted line (−0.034) and the second flattens it (+0.011).

The timing of regularization poses a different question. Under the citation assumptions in [Figure S1](#citations), the estimated ratio of late to early rates ranges from 0.92 to 4.53. Even close agreement about the frequency effect leaves considerable room for disagreement about whether regularization sped up.

<a id="shape"></a>

### Does one exponent suffice?

A straight line on logarithmic axes predicts the same half-life ratio whether frequency rises from 10 to 40 occurrences per million verbs or from 1,000 to 4,000. To see whether allowing that ratio to vary improves prediction, I fitted two alternatives to the individual survival model. A quadratic lets the slope change at a constant rate as log frequency increases. A cubic spline lets the slope change more in some frequency ranges than in others.

I kept the published classifications, all 177 verbs and the 1100 boundary. I divided the verbs into ten groups and held out each group in turn. For each held-out verb I took the logarithm of the probability the model assigned to what happened to that verb, whether it regularized early, regularized late or survived to 2000. I repeated the exercise with three partitions, using the same groups for every model.

**Table S10.** Gain in summed log predictive probability over the straight line, averaged across partitions. Positive values favour the curve. Parentheses give approximate paired standard errors across verbs after averaging each verb’s contribution over partitions. Training samples overlap.

| Frequency series | Quadratic | Cubic spline |
|---|---:|---:|
| CELEX | +0.87 (0.87) | +0.82 (0.84) |
| BNC0 | −0.34 (0.69) | −0.41 (0.68) |
| BNC0.5 | +0.01 (0.84) | −0.03 (0.83) |

Both curves predict slightly better with CELEX frequencies. Neither shows a consistent advantage across series. The CELEX spline gives local slopes of −0.35, −0.54 and −0.66 at 10, 100 and 1,000 occurrences per million. The estimated change in slope from 10 to 1,000 is −0.31 [−0.68, 0.06]. At 100 occurrences per million the second derivative of log rate with respect to natural log frequency is −0.066 [−0.153, 0.017]. The data allow some steepening, but a single exponent still gives a useful summary.

I kept the original priors on the intercept and slope at 1,000 occurrences per million. For both curves I centred the prior on zero curvature. Halving and doubling its scale left the largest predictive gains in CELEX. The [calculation notes](frequency-shape/method.txt) give the knots, priors and integration method. The [scores](frequency-shape/scores.csv), [held-out predictions](frequency-shape/heldout.csv) and [derivatives](frequency-shape/derivatives.csv) include all three prior scales.

<a id="reproduce"></a>

## Reproduction instructions

For the public release, start with [the reproducible checks](README.md) and [input requirements](INPUTS.md). The commands below describe the full analysis with the separately prepared inputs. Use a working copy, since the scripts overwrite outputs.

I tested these commands from the project root with Python 3.14.10, NumPy 2.4.2 and SciPy 1.17.0. They regenerate the [class ledger](jole-class-counts.csv) and nineteen text files, overwriting any existing copies of those outputs.

```sh
python3 jole_counts.py > jole-class-counts.csv
sh jole-sensitivity/run.sh
sh jole-round4-checks/run.sh
sh jole-round5-checks/run.sh
python3 jole-round6-checks/paired.py > jole-round6-checks/paired.txt
```

Keep [jole_counts.py](jole_counts.py), `study.py`, `verbs.csv` and all four calculation directories in the project root. The historical directory supplies `cohort_candidates.csv` and `cohort_labels.csv`. The results directory supplies [BNC counts](INPUTS.md), `period_counts.csv`, `zero_paired.csv` and the fourteen saved arrays named `zero_center_0.npz` through `zero_center_6.npz` and `zero_exact_0.npz` through `zero_exact_6.npz`.

The ledger script sends the series, number of classes, cohort size, regression estimates before and after omitting *slink* and loss counts to standard error.

Running [the figure script](jole_figures.py) with Python from the project root regenerates all seven figures and the estimates for Table S8 and Figure S4. It fits the regression and grouped model to the [class ledger](jole-class-counts.csv) and refits the individual model with [the original quadrature](study.py). It checks the regression and individual slopes against the [deletion results](historical/cohort_omissions.csv).

The public plotting script uses the [Source Sans Pro](figure-fonts/LICENSE.txt) fonts in the `figure-fonts` directory, with [Source Sans 3 Italic](figure-fonts/SourceSans3-LICENSE.md) for <var>β</var>. At the full width of 178 mm, labels are 12 pt and panel headings range from 12 to 14 pt.

For Table S10, run `python3 frequency-shape/check.py` and then `python3 frequency-shape/verify.py` from the project root. The [first script](frequency-shape/check.py) overwrites the three CSV files linked in [the section on curvature](#shape). The [second](frequency-shape/verify.py) checks the partitions, scores, derivatives and agreement with the individual estimates in Table S8. Run the figure script first to supply `results/jole-estimates.npy`.

### Sensitivity calculations

Starting from prepared inputs and saved simulation results, the [first runner](jole-sensitivity/run.sh) regenerates the first seven outputs, the [second](jole-round4-checks/run.sh) the next six and the [third](jole-round5-checks/run.sh) the next five. The last command compares the three estimators on identical histories.

| Calculation | Code | Results |
|---|---|---|
| Independent refits and class checks | [Python](jole-sensitivity/independent.py) | [Fits](jole-sensitivity/independent.txt) |
| Timing, alternative classifications and prediction | [Python](jole-sensitivity/objections.py) | [Checks](jole-sensitivity/objections.txt) |
| Period contrast and persistent variation | [Python](jole-sensitivity/periods.py) | [Fits](jole-sensitivity/periods.txt) |
| Separate slopes and class subsets | [Python](jole-sensitivity/split.py) | [Fits](jole-sensitivity/split.txt) |
| Regenerated histories and additional simulations | [Python](jole-sensitivity/simulation.py) | [Estimates](jole-sensitivity/simulation.txt) |
| Paired differences | [Python](jole-sensitivity/check_results.py) | [Agreement](jole-sensitivity/check_results.txt) |
| Alternative integration and detection example | [Python](jole-sensitivity/crosscheck.py) | [Checks](jole-sensitivity/crosscheck.txt) |
| Survivor identity | [Python](jole-round4-checks/identity.py) | [Predictions](jole-round4-checks/identity.txt) |
| Historical counts, inferred labels and detection | [Python](jole-round4-checks/evidence.py) | [Checks](jole-round4-checks/evidence.txt) |
| Shared slope and period change | [Python](jole-round4-checks/period.py) | [Ratios](jole-round4-checks/period.txt) |
| Citation gaps by frequency class | [Python](jole-round4-checks/citation.py) | [Ratios](jole-round4-checks/citation.txt) |
| Independent sum over possible late losses | [Python](jole-round4-checks/citation_check.py) | [Ratios](jole-round4-checks/citation_check.txt) |
| Separate slopes by matrix multiplication | [Python](jole-round4-checks/split_check.py) | [Checks](jole-round4-checks/split_check.txt) |
| Citation odds and timing | [Python](jole-round5-checks/selection.py) | [Fits](jole-round5-checks/selection.txt) |
| Constant rates and direct integration | [Python](jole-round5-checks/conditional.py) | [Fits](jole-round5-checks/conditional.txt) |
| Frequency and survivor rank | [Python](jole-round5-checks/ranking.py) | [Checks](jole-round5-checks/ranking.txt) |
| Timing of two losses | [Python](jole-round5-checks/attested.py) | [Fits](jole-round5-checks/attested.txt) |
| Citation rates by broad label | [Python](jole-round5-checks/strong.py) | [Fits](jole-round5-checks/strong.txt) |
| Matched estimates for three methods | [Python](jole-round6-checks/paired.py) | [Differences](jole-round6-checks/paired.txt) |

I checked the constant-rate estimates in Table S1 by Gauss–Legendre quadrature at orders 120 and 210 using direct differences in survival probabilities. Both integrations reproduced the grid means to within 0.000001. For the original 70,000 histories, a separate calculation of the dated regression and two grouped likelihood fits reproduced all 28 paired sample sizes, error differences and Monte Carlo standard errors. This check reused the random stream and underlying data without independently refitting every simulated Bayesian posterior.

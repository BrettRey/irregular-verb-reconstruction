# Inputs for additional analyses

The [public checks](README.md) run from the files in this repository. Full historical reconstruction and verb-level refitting require separate inputs. This release excludes the source corpora, dictionary extracts and the following working tables. A link to this page in the supplement identifies an input that must be prepared separately.

| Working file | Role and source |
|---|---|
| `verbs.csv` | The 177 verbs in [Lieberman et al. (2007)](https://doi.org/10.1038/nature06137). Keep manuscript and archive counts separate. The manuscript denominator is 3,310,984. Middle and modern indicators equal one for a verb still classified as irregular. |
| `results/bnc_counts.csv` | Kilgarriff BNC frequencies. See [matching code](frequency/bnc.py). The two weights for ambiguous tags are 0 and 0.5. |
| `historical/cohort_labels.csv` | Historical conjugation classes, citations and classifications. See [matching code](historical/cohort.py) and [source credits](historical/sources.tsv). |
| `historical/cohort_candidates.csv` | Additional verbs considered in the cohort sensitivity analysis. |
| `results/period_counts.csv` | Historical frequency comparison using the [Parsed Linguistic Atlas of Early Middle English](https://datashare.ed.ac.uk/items/8e7c5ad9-c030-4944-86b1-7e12545f0158). |
| `results/me_screen.csv` | Provisional Middle English lexical matches discussed in the supplement. |

The headers below give the expected field names in order. Keep verb order consistent with the original study when reproducing simulation draws and cross-validation partitions. Historical matching scripts document the original workflow and assume additional local source files. The full plotting script also requires Matplotlib and the prepared verb and BNC tables. Rendered figures are included.

**`verbs.csv`**

```csv
verb,manuscript,archive,supplement,middle,modern,assumed_middle,table_bin
```

**`results/bnc_counts.csv`**

```csv
mixed_weight,verb,count,denominator,rate,bin,kilgarriff_lemma_count
```

**`results/period_counts.csv`**

```csv
verb,type,oe_base,oe_with_ge,me_lexel,me,me_files,celex,bnc,middle,modern
```

**`results/me_screen.csv`**

```csv
verb,lexel,mapping,tokens,files
```

**`historical/cohort_labels.csv`**

```csv
verb,count,old,middle,modern,oe_ref,me_ref,class_set,strong_keys,wide_split,strong_split,strong_hall,strong_both,strong_prose
```

**`historical/cohort_candidates.csv`**

```csv
verb,oe,bin,celex,middle,modern,prose,seven
```


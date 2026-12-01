# Statistical Limits of iPSC Study Designs

This repository holds the analysis for *Adding iPSC donor lines does not adequately control for genetic heterogeneity*. It examines what a study with three to five donor lines can and cannot show in induced pluripotent stem cell (iPSC) and organoid research.

The analysis combines Monte Carlo simulation, closed-form calculation and measured data. The simulations are set at values measured in published iPSC datasets. The measured data cover human cortex, iPSC-derived astrocytes and neurons, cerebral organoids and mouse models of Alzheimer's disease.

Three to five donors per group are enough for a patient against control contrast only when the difference is about 2 SD across lines. Five donors per group then give 91 to 100% power. The effects measured in Alzheimer's disease cortex are 0.34 SD for the median protein and 0.75 SD for the top tenth, and these need 46 to 79 and 11 to 18 donors per group. These figures assume six organoids per line, and each range comes from the donor ICC.

A large effect does not remove the other limits. Three to five lines cannot measure how much donors differ. Full agreement between them shows only that at least 37 to 55% of people respond in that direction. Five donors include no carrier of a 5% variant in 60% of panels. Analysing organoids as independent samples gives 11 to 54% false positives with one to five donors per group, and adding donors does not correct it.

The analysis does not argue against studies of a defined mutation or of diseases with large effects, and it does not argue that adding lines achieves nothing. It addresses three to five lines applied as a general rule to sporadic disease, where the variants are unknown and the effects are small.

## Repository Structure

| Folder | Contents |
| --- | --- |
| `scripts/` | Ten R scripts, numbered 00 to 09 |
| `tables/` | Tables written by the scripts. All are summaries per gene, per protein or per design, with no individual-level rows |
| `pics/` | Figures written by the scripts |
| `docs/` | A static page with the decision route and the calculations behind it |
| `data/` | Input data. This folder is not tracked |

### `00_empirical_specs.R`
**Measured settings from published iPSC datasets**
* **Donor ICC:** estimated in iPSC RNA and protein (Mirauta 2020), expression arrays and RNA-seq (Kilpinen 2017) and RNA-seq (Carcamo-Orive 2017). Each estimate is given with batch ignored, within batch, and for unrelated lines that share a batch.
* **Variation across lines:** the SD of log2 abundance in iPSCs, macrophages, cardiomyocytes, sensory neurons and cerebral organoids (Zhao 2020), which converts a fold change into SD units.
* **Donor-by-treatment interaction:** estimated in stimulated iPSC macrophages (Alasoo 2018) from two response contrasts that share no sample.
* Writes `tables/empirical_specs.csv`. Scripts 04, 05 and 09 read their measured rows from it. The ICC levels of scripts 01, 02 and 05 are fixed in the code and were chosen to sit on its values.

### `01_MCsimulation.R`
**Monte Carlo simulation of donor variance**
* **Power and precision:** the power to detect donor variance and the range of the ICC estimate, at ICC levels of 10, 20, 35, 50 and 65%. Each level sits on a value measured in script 00, and 65% is the highest median within a batch (62%) rounded up.
* **Exaggeration:** how far a significant ICC estimate overstates the true value (Gelman & Carlin, 2014).
* **Batch and donor confounding:** a hierarchy of donors, batches and organoids, in which a one-way ANOVA counts shared batch as donor variance.
* **Sensitivity:** the same results when donor effects or replicate noise are heavy-tailed, skewed or bimodal, when replicate variance differs between donors, and with three replicates per donor.
* **Clone level:** designs with one or two clones per donor, which show how much of an apparent donor effect is clone and culture.

### `02_analytical_methods.R`
**Closed-form results with no simulation**
* **Design effect (Kish, 1965):** the effective sample size of organoids nested in donors, and the false-positive rate when they are analysed as independent.
* **Variant capture:** the probability that a panel of donors carries an allele of a given frequency, and that it carries it twice.
* **Exact confidence intervals:** intervals for the ICC from the F distribution (Thomas & Hultquist, 1978).
* **Concordance:** what agreement between all donors of a panel bounds about the share of people who respond the same way.

### `03_validation_real_data.R`
**Subsampling of a real dataset**
* Uses the HipSci RNA-seq data of Mirauta et al. (2020), with 202 lines from 151 donors.
* Computes gene-wise ICCs from the 51 donors with two lines, and checks how much of that reference is shared batch.
* Draws studies of 2 to 50 donors and compares their estimates with the reference.

### `04_donor_by_treatment.R`
**Treatment tested across donor lines**
* Simulates a treatment applied to every line, with a response that varies between donors.
* Reports the power for the mean effect, the power to detect the variation between donors, and how often all donors agree in direction.
* Reports how often a panel in full agreement includes a donor whose true response goes the other way.
* Runs the same analysis at the effect sizes and interaction measured in script 00.

### `05_disease_contrast.R`
**Patient lines against control lines**
* **Power and smallest detectable effect:** exact results from the noncentral t distribution, with the donor as the unit.
* **Replicates against donors:** what additional organoids per line are worth, and the ceiling of 1/ICC.
* **Exaggeration:** how far a significant effect overstates the true one, and how often it has the wrong sign.
* **False positives:** the error rate when organoids are analysed as independent.
* **Fold change:** the same results on the fold-change scale, using the SDs measured in script 00.
* **Measured effects:** the same results at the effect sizes measured in Alzheimer's disease cortex by script 08, in protein and in RNA.

### `06_prep.R`
**Protein matrices for the measured systems**
* Builds one matrix per system for human cortex (AMP-AD Diverse Cohorts and ROSMAP), ROSMAP iPSC-derived astrocytes and neurons, cerebral organoids, and mouse brain (MODEL-AD LOAD2, and the 5xFAD and APP knock-in cohorts).
* Builds a matrix of RNA-seq from the dorsolateral prefrontal cortex of AMP-AD Diverse Cohorts, as the human reference for contrasts measured in RNA.
* Writes `data/prep_systems.rds`. This file holds individual-level metadata and stays in `data/`.

### `07_variance.R`
**Where the variance sits**
* Separates technical, within-genome and between-genome variance in each system.
* Estimates the variance between organoids of one line, from five lines with five organoids each at two time points. The variance between organoid lines comes from the Zhao data in script 00.
* Writes `tables/variance_specs.csv` and `tables/variance_per_protein.csv.gz`.

### `08_effects.R`
**Effect sizes in people and in the models**
* Estimates each contrast per protein and compares it with the same contrast after the labels are shuffled.
* Adjusts the contrasts in people for site, sex and age at death.
* Reports the fold changes of Alzheimer's disease in human cortex, and the units per group needed to detect them.
* Reports how far each model contrast agrees with the human one.
* Includes the contrasts of a published RNA-seq study of cerebral organoids from 20 lines, with five lines for each combination of diagnosis and APOE genotype (Zhao 2020). These adjust for sex and age, and are compared with shuffled labels and with the AD contrast of human cortex RNA-seq.
* Writes `tables/effects_summary.csv` and `tables/effects_per_protein.csv.gz`.

### `09_model_systems.R`
**Brain, iPSC-derived cells, organoids and mice on the same axes**
* Compares the variance of the systems, and the units per group each needs to detect the same fold change.
* Compares each contrast with its shuffled-label result and with the human contrast.

## Requirements

The code is written entirely in R and relies on the following libraries:
* `ggplot2`
* `dplyr`
* `tidyr`
* `patchwork`
* `scales`
* `data.table`
* `tibble`

## Usage

Run every script from the root of the repository, because inputs and outputs use relative paths. Figures are written to `pics/` and tables to `tables/`.

The scripts do not run in numerical order from start to finish, because script 05 reads a table written by script 08, and script 09 reads tables written by scripts 07 and 08.

1. `00_empirical_specs.R`
2. `01_MCsimulation.R`, `02_analytical_methods.R`, `03_validation_real_data.R`, `04_donor_by_treatment.R`
3. `06_prep.R`, `07_variance.R`, `08_effects.R`
4. `05_disease_contrast.R`, `09_model_systems.R`

The tables in `tables/` are included, so the scripts differ in what they need.

* **No data needed:** scripts 01, 02, 04, 05 and 09 run from the repository as it is.
* **Public data needed:** scripts 00 and 03.
* **Controlled or unpublished data needed:** scripts 06, 07 and 08.

The analysis draws on several empirical studies. Each goes in its own folder under `data/`.

| Folder | Source | Used by |
| --- | --- | --- |
| `Mirauta/` | Mirauta et al., eLife, 2020, Figure 1 source data 1 to 3 | 00, 03 |
| `Kilpinen1/` | Kilpinen et al., 2017, expression arrays, ArrayExpress E-MTAB-4057 | 00 |
| `Kilpinen2/` | Kilpinen et al., 2017, RNA-seq, Expression Atlas E-ENAD-35 | 00 |
| `Schwartzentruber/` | Schwartzentruber et al., 2018, sensory neurons, Expression Atlas E-ENAD-33 | 00 |
| `Carcamo-Orive/` | Carcamo-Orive et al., 2017, GEO GSE79636 | 00 |
| `Alasoo/` | Alasoo et al., 2018, iPSC macrophages | 00 |
| `Knowles/` | Knowles et al., 2018, iPSC cardiomyocytes | 00 |
| `Bu/` | Zhao et al., Nature Communications, 2020, RNA-seq of cerebral organoids, from the AD Knowledge Portal | 00, 08 |
| `DiverseCohorts/` | AMP-AD Diverse Cohorts, TMT proteomics of frontal and temporal cortex and RNA-seq counts of dorsolateral prefrontal cortex | 06, 07 |
| `rosmap/` | ROSMAP cortex, iPSC-derived astrocytes and iPSC-derived neurons | 06 |
| `mouse/` | MODEL-AD LOAD2, and the 5xFAD and APP knock-in cohorts | 06 |
| `organoids/` | Cerebral organoids of this study | 06 |
| `human_mouse_hcop_fifteen_column.txt` | HCOP table of human and mouse orthologues | 06 |

The AMP-AD and ROSMAP files are held under a data use agreement and cannot be redistributed. The organoid data will be released with the paper.

The expression file of Zhao et al. is distributed as an Excel workbook. The scripts read a CSV copy of it named `ACOM_Gene_Count_CQN_log2RPKM_converted.csv`.

The Monte Carlo results can differ in the second decimal between runs of an edited script, because the random number stream shifts when a step is added.

### Planning a study

`docs/index.html` opens in any browser and needs no installation. It holds a decision route from the research question to a design, and the calculations behind each branch. These cover a comparison within one line, a paired comparison across donors, a contrast between donors, and what a pilot returns when it is used to estimate the ICC. Each reports power together with the smallest detectable fold change, the fold change a significant result would report, and what agreement between donors shows.

## Key Takeaways
1. **Measured scale:** the median donor ICC in published iPSC data is 10% for protein within a TMT batch. For RNA it is 35 to 62% within a batch, and 19% in the one RNA-seq dataset with no batch recorded. With batch ignored the same datasets give 43 to 73%, and unrelated lines that share a batch already show 13 to 56%.
2. **Power for donor variance:** at an ICC of 20%, three donors detect donor variance in 26% of studies and five donors in 38%. At 65% they detect it in 75% and 92%.
3. **Precision:** at a true ICC of 20%, the estimate from three donors ranges from 0 to 63% and is exactly zero in a third of studies. Estimates that reach significance overstate the true value 2.2 times.
4. **Real data:** when a 51-donor dataset is subsampled to three donors, the median ICC of a study ranges from 0 to 76% around a reference of 43%, and 29% of gene-wise estimates are zero.
5. **Replicates:** six organoids from one line are worth 1.4 to 4 independent observations, and no number is worth more than 1/ICC. Analysing organoids as independent gives 11 to 54% false positives.
6. **Genetic coverage:** three donors miss a variant of 5% frequency in 74% of panels and five donors in 60%. Two carriers of that variant are present in 3% and 8% of panels.
7. **Agreement between donors:** at the small responses measured in macrophages, 21 to 31% of donors respond against the mean, and five donors detect that variation in 29 to 60% of studies. A quarter to two fifths of panels in full agreement include a donor who responds the other way. Agreement of three donors shows that at least 37% of people respond that way, and agreement of five shows 55%.
8. **Patient against control contrast:** with six organoids per line and a donor ICC of 10 to 65%, five donors per group give 38 to 79% power at an effect of 1 SD and 91 to 100% at 2 SD. With one sample per line, as in the grid of `docs/index.html`, they give 29% and 79%. A 1.10-fold change needs 14 to 146 donors per group, depending on the cell type and the ICC.
9. **Measured disease effects:** in Alzheimer's disease cortex the median protein differs 1.03-fold and the top tenth differ by 1.10-fold or more. With five donors per group these effects are detected in 10 to 13% and 28 to 44% of studies, and a significant result overstates them 2.5 to 3.1 and 1.4 to 1.7 times. In RNA the same contrast is 0.21 and 0.45 SD, which needs 117 to 203 and 28 to 48 donors per group. These figures take the effect in cortex, in SDs across donors, as the effect across lines, and assume six organoids per line and a donor ICC of 20 to 50%.
10. **A published organoid study:** RNA-seq of cerebral organoids from 20 lines, five for each combination of diagnosis and APOE genotype, shows no difference for AD or for APOE beyond shuffled labels. Its design detects a 1.28-fold change at best.
11. **Model systems:** with one sample per person, line or animal, the same 1.10-fold change needs 23 people per group, 22 astrocyte lines, and 6 to 8 inbred mice. An inbred cohort is a replicated study of one genome, so its smaller number answers a narrower question.

### Why the donor numbers differ between scripts

Three scripts convert the Alzheimer's disease effect in cortex protein into a number per group, and each answers a different question.

| Script | Effect in SD | Samples per donor or line | Median protein | Top tenth |
| --- | --- | --- | --- | --- |
| 08 | The adjusted effect of each protein over its own residual SD, with the shuffled-label value removed (0.34 and 0.75) | One | 133 | 28 |
| 09 | The fold change over the median SD of one sample across donors (0.29 and 0.86) | One | 187 | 23 |
| 05 | As script 08 (0.34 and 0.75) | Six organoids per line, ICC of 20 to 50% | 46 to 79 | 11 to 18 |

Scripts 08 and 09 describe a study of people with one sample each. Script 05 describes an iPSC study, on the assumption that the effect is as large against the spread across lines as it is against the spread across donors in cortex. Six organoids per line then remove part of the variance of each line mean, which is why its numbers are the smallest.

## Conclusion
The field's standing recommendation of 3-5 donors holds under two conditions that are rarely stated. The first is that every donor responds alike. The second is that the effect is large. When a treatment is applied to every line and donors respond identically, five donors give 82% power at an effect of 1 replicate SD and 29% at the small response measured in macrophages. With the variation between donors that was measured, five donors give 34 to 55% power at 1 SD and 85 to 98% at 2 SD.

The recommendation was not designed for the contrast of patient lines against control lines, and there it holds only for a difference of about 2 SD across lines. The effects measured in Alzheimer's disease cortex are several times smaller. At that size a study of 3-5 donors per group rarely detects the effect, and the results that do reach significance overstate it.

The same recommendation is often paired with a second requirement, which is that results must generalise across genetic backgrounds. This is a different statistical question with a different answer. Three to five donors sample little of the relevant variation, cannot estimate how much donors differ, and bound the share of people who respond alike at 37 to 55% even when every line agrees. Power is therefore one of several things a design has to deliver, and a panel that is adequately powered for a mean effect can still say little about the rest.

The alternative is to choose the design from the question. A factor that can be applied to a line can be tested within one line for a claim about that genome, or paired across donors for a claim about people. A known variant can be edited into several lines and tested the same way. A donor attribute with no defined variant needs a number of donors set by the size of the effect, and for sporadic disease that number is in the tens. The route and its calculations are in `docs/index.html`.

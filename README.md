
<!-- README.md is generated from README.Rmd. Please edit that file -->

# Structuring contact matrices only by age biases epidemic model outcomes

This repository contains code and data to reproduce the results in the
article [Structuring contact matrices only by age biases epidemic model
outcomes](https://github.com/cirm-epidemic-surveillance-systems/contact-survey-sample-size/tree/main).

## Abstract

Social contact surveys have established that mixing patterns differ
substantially between age groups, but systematic differences in contact
rates also exist between individuals within the same age group. Both
forms of heterogeneity influence the potential for infectious disease
spread, yet standard age-structured contact matrices capture only the
former. We analyse empirical social contact survey data from France and
Hong Kong with repeat measurements on the same participants. This
enables us to partition the total variance in individual contact rates
into three components: differences between age groups (5-10% of total
variance), stable differences between individuals within the same age
group (30-40%), and day-to-day variation within individuals (50-65%). We
use this decomposition to parameterise an augmented contact matrix model
in which individuals are assigned an activity level drawn from a
lognormal distribution, in addition to their age class. We calculate the
basic reproduction number $R_0$ and the final epidemic size under this
model and show that these depend on both the degree of heterogeneity
between-individuals (after accounting for age) and an assortativity
parameter governing the extent to which individuals preferentially
contact others with a similar activity level. While between-individual
heterogeneity can be estimated from repeat-measurement surveys,
assortativity with respect to social activity cannot be directly
inferred from contact data, as the activity levels of contacts are not
recorded. We quantify how uncertainty of the estimated
between-individual heterogeneity scales with survey sample size,
providing design guidance for future social contact studies. Overall,
our work offers two things: (1) a way to quantify the degree of
heterogeneity between individuals in the same age group from empirical
contact survey data; and (2) a method for incorporating the effects of
this heterogeneity into infectious disease transmission models.

## Version history

- [Preprint (version 1)](preprint_link_here) – results generated using
  the version of this repo archived [here](https://zenodo.org/records/25470997).

## How to use this repo

The results in the paper may be reproduced by running R scripts and
quarto markdown scripts that are located in the `R/` folder.

- `analysis_1_variance_partitioning.qmd` runs the variance partitioning
  analysis on the France and Hong Kong data to produced the results
  shown in Figure 1.
- `eigenvalue_vs_sigma.qmd` and `final_size_vs_sigma.qmd` run the
  activity-only model (for varying values of the heterogenity parameter
  $\sigma$ and assortativity parameter $\alpha$) to produce the results
  shown in Figure 2.
- `analysis_3_real_world_application.qmd` estmiates $\sigma$ for the
  Hong Kong and France datasets and runs the age-activity model for the
  France dataset to produce the results shown in Figure 4.
- `sigma_sample_size_bootstrap.R` runs the bootstrap sub-sampling
  analysis to produce the results shown in Figure 5.
  `sigma_sample_size_figure.R` plots the Figure.
- `analysis_s1_binning_methods.qmd` runs the analysis of the different
  binning methods shown in Supplementary Material.

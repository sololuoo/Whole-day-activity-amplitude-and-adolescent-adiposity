# Data and software sources

## NHANES

The National Center for Health Statistics, Centers for Disease Control and Prevention (CDC), conducted the 2011–2012 and 2013–2014 National Health and Nutrition Examination Surveys. The [input inventory](data/public_inputs.csv) identifies the original public-use files, their source pages and SHA-256 checksums. Participant-level inputs and locally derived observations are excluded from the repository. Users are responsible for following the [NCHS data use agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html).

## CDC growth references

The CDC developed the following resources. They are available free of charge from the original sources linked below. This release preserves the versions used for the BMI sensitivity and validation analyses. The [Stage 14 configuration](analysis/vendor/core/config/stage14_secondary_outcomes_contract.yml) records their source URLs and checksums.

- [CDC 2000 BMI-for-age reference values](https://www.cdc.gov/growthcharts/data/zscore/bmiagerev.csv)
- [CDC 2022 extended BMI-for-age reference values](https://www.cdc.gov/growthcharts/data/extended-bmi/bmi-age-2022.csv)
- [CDC Division of Nutrition, Physical Activity, and Obesity, CDCAnthro R code](https://github.com/CDC-DNPAO/CDCAnthro)

The use of these materials and links does not imply endorsement of this study or repository by CDC, ATSDR, HHS or the United States Government. See [CDC guidance on use of agency materials](https://www.cdc.gov/other/agencymaterials.html). The project's MIT license applies to its original software. Third-party content remains subject to the terms of its respective sources.

## Study outputs

The files under `aggregate/` contain study summaries, analytical specifications and the scripts that combine the results. The manifest in that directory identifies the checked inputs for the aggregate workflow. The source map in the supplementary workbook identifies the inputs used in each table. The files under `figures/frozen_pdf/` provide reference plots for standalone assembly of the supplementary PDF. The main rendering command regenerates plots from the aggregate inputs.

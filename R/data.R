#' Singapore: List of matrices that redistribute newborns to age-class 1 and "no education" category
#'
#' Assigns all newborns to the first age group. The matrices are the same in every period and
#' contain no data from the Wittgenstein Centre; they are used together with the other
#' Singapore data sets (`U_mat_fem_edu`, `F_mat_fem_edu`, `T_mat_fem_edu` and their male
#' counterparts).
#' @docType data
#' @format
#'   A list of 15 matrices, one for each five-year period from 2020-2025 to 2090-2095. Each
#'   is a sparse matrix (`dgCMatrix`) with 21 five-year age groups as rows and 6 education
#'   levels as columns, with ones in the first row.
#' @source
#'   None
"H_mat_edu"

#' Singapore: transition probabilities between education levels, 2020-2090. Females
#'
#' Probability that women move from one education level to another over a five-year step, by
#' age, for Singapore. The transitions are derived from the projected educational attainment
#' of each cohort: at ages 10-14 to 30-34 they take the distribution of a cohort by education
#' in one period to its distribution five years later, moving people only upwards; from age
#' 35 on there are no further transitions.
#' @docType data
#' @format
#'   A list of 15 elements, one for each five-year period from 2020-2025 to 2090-2095. Each
#'   element is a list of 21 matrices, one for each five-year age group (0-4 to 100+), of
#'   6 x 6 education levels (no education, incomplete primary, primary, lower secondary, upper secondary and post-secondary),
#'   with the level of origin in columns and the level of destination in rows.
#' @source
#'   Wittgenstein Centre Human Capital Data Explorer, version 3 (K.C. et al. 2024), scenario
#'   SSP2 with zero migration (SSP2-ZM), downloaded on 1 December 2026 with the R package
#'   `wcde`. The Wittgenstein Centre terms of use apply to these data. The script that builds
#'   the data set is `data-raw/prepare_inputs_singapore.R` in the package repository.
"T_mat_fem_edu"

#' Singapore: transition probabilities between education levels, 2020-2090. Males
#'
#' Probability that men move from one education level to another over a five-year step, by
#' age, for Singapore. The transitions are derived from the projected educational attainment
#' of each cohort: at ages 10-14 to 30-34 they take the distribution of a cohort by education
#' in one period to its distribution five years later, moving people only upwards; from age
#' 35 on there are no further transitions.
#' @docType data
#' @format
#'   A list of 15 elements, one for each five-year period from 2020-2025 to 2090-2095. Each
#'   element is a list of 21 matrices, one for each five-year age group (0-4 to 100+), of
#'   6 x 6 education levels (no education, incomplete primary, primary, lower secondary, upper secondary and post-secondary),
#'   with the level of origin in columns and the level of destination in rows.
#' @source
#'   Wittgenstein Centre Human Capital Data Explorer, version 3 (K.C. et al. 2024), scenario
#'   SSP2 with zero migration (SSP2-ZM), downloaded on 1 December 2026 with the R package
#'   `wcde`. The Wittgenstein Centre terms of use apply to these data. The script that builds
#'   the data set is `data-raw/prepare_inputs_singapore.R` in the package repository.
"T_mat_male_edu"

#' Singapore: fertility rates by age and education, 2020-2090. Females
#'
#' Births of both sexes per person over a five-year step, by age and educational attainment,
#' for Singapore.
#' @docType data
#' @format
#'   A list of 15 matrices, one for each five-year period from 2020-2025 to 2090-2095. Each
#'   is a sparse matrix (`dgCMatrix`) with 21 five-year age groups (0-4 to 100+) as rows and
#'   6 education levels as columns (no education, incomplete primary, primary, lower secondary, upper secondary and post-secondary).
#' @source
#'   Wittgenstein Centre Human Capital Data Explorer, version 3 (K.C. et al. 2024), scenario
#'   SSP2 with zero migration (SSP2-ZM), downloaded on 1 December 2026 with the R package
#'   `wcde`. The Wittgenstein Centre terms of use apply to these data. The script that builds
#'   the data set is `data-raw/prepare_inputs_singapore.R` in the package repository.
"F_mat_fem_edu"

#' Singapore: fertility rates by age and education, 2020-2090. Males
#'
#' Births of both sexes per person over a five-year step, by age and educational attainment,
#' for Singapore. The rates are the same as in `F_mat_fem_edu` (androgynous approximation).
#' @docType data
#' @format
#'   A list of 15 matrices, one for each five-year period from 2020-2025 to 2090-2095. Each
#'   is a sparse matrix (`dgCMatrix`) with 21 five-year age groups (0-4 to 100+) as rows and
#'   6 education levels as columns (no education, incomplete primary, primary, lower secondary, upper secondary and post-secondary).
#' @source
#'   Wittgenstein Centre Human Capital Data Explorer, version 3 (K.C. et al. 2024), scenario
#'   SSP2 with zero migration (SSP2-ZM), downloaded on 1 December 2026 with the R package
#'   `wcde`. The Wittgenstein Centre terms of use apply to these data. The script that builds
#'   the data set is `data-raw/prepare_inputs_singapore.R` in the package repository.
"F_mat_male_edu"

#' Singapore: survival probabilities by age and education, 2020-2090. Females
#'
#' Probability that women survive from one five-year age group to the next, by educational
#' attainment, for Singapore.
#' @docType data
#' @format
#'   A list of 15 matrices, one for each five-year period from 2020-2025 to 2090-2095. Each
#'   is a sparse matrix (`dgCMatrix`) with 21 five-year age groups (0-4 to 100+) as rows and
#'   6 education levels as columns (no education, incomplete primary, primary, lower secondary, upper secondary and post-secondary).
#'   Below age 15 the source has no detail by education and all levels have the same value.
#' @source
#'   Wittgenstein Centre Human Capital Data Explorer, version 3 (K.C. et al. 2024), scenario
#'   SSP2 with zero migration (SSP2-ZM), downloaded on 1 December 2026 with the R package
#'   `wcde`. The Wittgenstein Centre terms of use apply to these data. The script that builds
#'   the data set is `data-raw/prepare_inputs_singapore.R` in the package repository.
"U_mat_fem_edu"

#' Singapore: survival probabilities by age and education, 2020-2090. Males
#'
#' Probability that men survive from one five-year age group to the next, by educational
#' attainment, for Singapore.
#' @docType data
#' @format
#'   A list of 15 matrices, one for each five-year period from 2020-2025 to 2090-2095. Each
#'   is a sparse matrix (`dgCMatrix`) with 21 five-year age groups (0-4 to 100+) as rows and
#'   6 education levels as columns (no education, incomplete primary, primary, lower secondary, upper secondary and post-secondary).
#'   Below age 15 the source has no detail by education and all levels have the same value.
#' @source
#'   Wittgenstein Centre Human Capital Data Explorer, version 3 (K.C. et al. 2024), scenario
#'   SSP2 with zero migration (SSP2-ZM), downloaded on 1 December 2026 with the R package
#'   `wcde`. The Wittgenstein Centre terms of use apply to these data. The script that builds
#'   the data set is `data-raw/prepare_inputs_singapore.R` in the package repository.
"U_mat_male_edu"

#' UK female fertility from 1965 to 2022
#' @docType data
#' @format
#'   list of age by stage matrices, entries give female fert. List starting 1965 ending 2022.
#' @source
#'   HFD and ONS
"Female_parity_fert_list_UK"

#' UK male fertility from 1965 to 2022
#'
#' The same rates as `Female_parity_fert_list_UK` (androgynous approximation).
#' @docType data
#' @format
#'   list of age by stage matrices, entries give male fert. List starting 1965 ending 2022.
#' @source
#'   HFD and ONS
"Male_parity_fert_list_UK"

#' UK female parity transitions from 1965 to 2022
#' @docType data
#' @format
#'   list of age by stage matrices, entries give female parity transitions. List starting 1965 ending 2022.
#' @source
#'   HFD and ONS
"Parity_transfers_by_age_list_UK"

#' UK female parity mortality from 1965 to 2022
#' @docType data
#' @format
#'   list of age by stage matrices, entries give female parity mortality List starting 1965 ending 2022.
#' @source
#'   HFD and ONS
"Female_parity_mortality_list_UK"

#' UK male parity mortality from 1965 to 2022
#' @docType data
#' @format
#'   list of age by stage matrices, entries give male parity mortality List starting 1965 ending 2022.
#' @source
#'   HFD and ONS
"Male_parity_mortality_list_UK"

#' UK parity assign parity at birth
#' @docType data
#' @format
#'   list of matrices which redistributes newborns to age-class 1 and parity 0. No time-variation.
#' @source
#'   None
"Redistribution_by_parity_list_UK"

#' Female swedish survival ratios from 1900 to 2015
#' @docType data
#' @format
#'   A matrix with years as cols and ages (0 to 100 as OAG) as rows.
#'
#' @source
#'   HMD/HFD
"swe_Sx"

#' Female swedish survival probabilities from 1900 to 2015
#' @docType data
#' @format
#'   A matrix with years as cols and ages (0 to 100 as OAG) as rows.
#'
#' @source
#'   HMD/HFD
"swe_px"

#' Swedish age-specific fertility rates from 1900 to 2015
#'
#' Swedish age-specific fertility rates from 1900 to 2015
#' @docType data
#' @format
#'   A matrix with years as cols and ages (0 to 100 as OAG) as rows.
#'
#' @source
#'   HMD/HFD
"swe_asfr"

#' Female swedish population from 1900 to 2015
#'
#' Female swedish population from 1900 to 2015
#' @docType data
#' @format
#'   A matrix with years as cols and ages (0 to 100 as OAG) as rows.
#'
#' @source
#'   HMD/HFD
"swe_pop"

#' Historic and projected survival ratios from Sweden used in Caswell (2021)
#'
#' Historic and projected survival ratios from Sweden used in Caswell (2021)
#' @docType data
#' @format
#'   A matrix U with years as cols and ages as rows.
#'
#' @source
#'   Caswell (2019)
"U_caswell_2021"

#' Historic and projected fertility ratios from Sweden used in Caswell (2021)
#'
#' Historic and projected fertility ratios from Sweden used in Caswell (2021)
#' @docType data
#' @format
#'   A matrix f with years as cols and ages as rows.
#'
#' @source
#'   Caswell (2019)
"f_caswell_2021"

#' Historic and projected mother´s age distribution of childbearing from Sweden used in Caswell (2021)
#'
#' Historic and projected mother´s age distribution of childbearing from Sweden used in Caswell (2021)
#' @docType data
#' @format
#'   A matrix pi with years as cols and ages as rows.
#'
#' @source
#'   Caswell (2019)
"pi_caswell_2021"

#' Female Slovakian survival probabilities by parity stage in 1980 (Caswell, 2021)
#'
#' Female Slovakian survival probabilities by parity stage in 1980 (Caswell, 2021)
#' @docType data
#' @format
#'   A matrix of px with stages as cols and ages as rows.
#'
#' @source
#'   Caswell (2021)
"svk_pxs"

#' Female Slovakian fertility rates by parity stage in 1980 (Caswell, 2021)
#'
#' Female Slovakian fertility rates by parity stage in 1980 (Caswell, 2021)
#' @docType data
#' @format
#'   A matrix of fx with stages as cols and ages as rows.
#'
#' @source
#'   Caswell (2021)
"svk_fxs"

#' Age where assign offspring of individuals in each partity stage, Slovakia in 1980 (Caswell, 2021). All to zero age in this case.
#'
#' Age where assign offspring of individuals in each partity stage, Slovakia in 1980 (Caswell, 2021). All to zero age in this case.
#' @docType data
#' @format
#'   A matrix of ones in ages where assign offspring individuals, with stages as cols and ages as rows.
#'
#' @source
#'   Caswell (2021)
"svk_Hxs"

#' Probability of transition among parity stage for Slovakia in 1980, for each age, conditional on survival (Caswell, 2021).
#'
#' Probability of transition among parity stage for Slovakia in 1980, for each age, conditional on survival (Caswell, 2021).
#' @docType data
#' @format
#' A list of column-stochastic matrix with probabilities of transition among parity stage, for each age, conditional on survival.
#'
#' @source
#'   Caswell (2021)
"svk_Uxs"

#' Output for Slovakia 1980 in Caswell (2020).
#'
#' Output for Slovakia 1980 in Caswell (2020). The data are for 1980; the name of the object
#' says 1990 and is kept so that existing code keeps working.
#' @docType data
#' @format
#' A list with specific kin types age-stage matrix
#'
#' @source
#'   Caswell (2021)
"kin_svk1990_caswell2020"

#' Fertility for France (2012) by sex in Caswell (2022).
#'
#' Fertility for France (2012) by sex in Caswell (2022).
#' @docType data
#' @format
#' A data.frame with age specific fertility rates by age and sex.
#'
#' @source
#'   Caswell (2022)
"fra_asfr_sex"

#' Survival probability for France (2012) by sex in Caswell (2022).
#'
#' Survival probability for France (2012) by sex in Caswell (2022).
#' @docType data
#' @format
#' A data.frame with survival probabilities by age and sex.
#'
#' @source
#'   Caswell (2022)
"fra_surv_sex"

#' DemoKin codes, Caswell (2020) codes, and useful labels.
#'
#' DemoKin codes, Caswell (2020) codes, and useful labels.
#' @docType data
#' @format
#' A data.frame with codes and labels for distinction between kin types.

"demokin_codes"

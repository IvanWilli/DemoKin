# ------------------------------------------------------------------
# Singapore data sets by age and educational attainment, 2020-2090:
#   U_mat_fem_edu, U_mat_male_edu  survival
#   F_mat_fem_edu, F_mat_male_edu  fertility
#   T_mat_fem_edu, T_mat_male_edu  education transitions
# built from the Wittgenstein Centre (WIC) Human Capital Data Explorer,
# version 3 (K.C. et al. 2024), scenario SSP2 with zero migration (SSP2-ZM).
# Each object covers 15 five-year periods (2020-2025 to 2090-2095), 21
# five-year age groups (0-4 to 100+) and 6 education levels.
#
# Run from the package root:
#   Rscript data-raw/prepare_inputs_singapore.R
#
# Input: four csv files in data-raw/. They are not distributed with the
# package (see the WIC terms of use). The files used for the package data
# were downloaded on 1 December 2026 with the R package wcde:
#
#   library(wcde)
#   get <- function(ind, ...) get_wcde(indicator = ind, country_name = "Singapore",
#                                      scenario = 22, version = "wcde-v3", ...)
#   f <- function(ind) file.path("data-raw", paste0("wcde_v3_singapore_ssp2zm_", ind, ".csv"))
#   write.csv(get("epop",  pop_edu = "six"), f("epop"),  row.names = FALSE)  # population (000s) by age, sex, education, year
#   write.csv(get("eassr", pop_edu = "six"), f("eassr"), row.names = FALSE)  # survival ratios by age, sex, education, period (ages 15+)
#   write.csv(get("easfr", pop_edu = "six"), f("easfr"), row.names = FALSE)  # fertility rates (births per 1000 women) by age, education, period
#   write.csv(get("assr"),                   f("assr"),  row.names = FALSE)  # survival ratios by age, sex, period (all education levels)
#
# Output: the six .rda files in data/. The checks at the end of the script
# compare the inputs with WIC and print to the console.
#
# Survival and fertility by education are the same in SSP2 and SSP2-ZM.
# SSP2-ZM is used because, without migration, the change in the educational
# composition of a cohort between two periods comes only from education
# transitions and from differences in survival by education, which is what
# the closed population of the kinship model needs.
# Requires: Matrix.
# ------------------------------------------------------------------

library(Matrix)
data_dir <- "data-raw"
rd <- function(x) read.csv(file.path(data_dir, paste0("wcde_v3_singapore_ssp2zm_", x, ".csv")),
                           stringsAsFactors = FALSE)
epop <- rd("epop"); eassr <- rd("eassr"); easfr <- rd("easfr"); assr <- rd("assr")

edu <- c("No Education", "Incomplete Primary", "Primary",
         "Lower Secondary", "Upper Secondary", "Post Secondary")
periods <- seq(2020, 2090, 5)          # first year of each five-year period
ages <- seq(0, 100, 5)                 # lower bound of each age group
na <- length(ages); ns <- length(edu)
age_label <- function(a) if (a == 100) "100--104" else paste0(a, "--", a + 4)
period_label <- function(t) paste0(t, "-", t + 5)
pick <- function(d, value, ...) {      # one value per education level, in the order of edu
  cond <- list(...); keep <- rep(TRUE, nrow(d))
  for (k in names(cond)) keep <- keep & d[[k]] == cond[[k]]
  x <- d[keep, ]
  if ("education" %in% names(x)) x[[value]][match(edu, x$education)] else x[[value]]
}

# --- Survival: row a = probability of surviving from age group a to a + 1 -----------
# WIC labels survival ratios by the age group at the start of the five-year step
# ("Newborn" = from birth to ages 0-4). In DemoKin, births enter age group 0-4
# without mortality, so the first row combines survival from birth to 0-4 and from
# 0-4 to 5-9. Below age 15 WIC has no education detail: the same value is used for
# all levels. The last row (100+) uses the WIC value for ages 100-104.
build_U <- function(t, s) {
  U <- matrix(NA, na, ns, dimnames = list(ages, paste0("e", 1:ns)))
  for (i in seq_along(ages)) {
    a <- ages[i]
    U[i, ] <- if (a == 0) {
      pick(assr, "assr", sex = s, period = period_label(t), age = "Newborn") *
        pick(assr, "assr", sex = s, period = period_label(t), age = "0--4")
    } else if (a < 15) {
      pick(assr, "assr", sex = s, period = period_label(t), age = age_label(a))
    } else {
      pick(eassr, "eassr", sex = s, period = period_label(t), age = age_label(a))
    }
  }
  stopifnot(!anyNA(U))
  U
}

# --- Fertility: births of both sexes per woman over a five-year step ----------------
build_F <- function(t) {
  Fm <- matrix(0, na, ns, dimnames = list(ages, paste0("e", 1:ns)))
  for (a in seq(15, 45, 5))
    Fm[as.character(a), ] <- 5 * pick(easfr, "easfr", period = period_label(t), age = age_label(a)) / 1000
  Fm
}

# --- Education transitions ------------------------------------------------------------
# Education shares of a cohort (sex s) aged a in year t, from the WIC population.
shares <- function(a, t, s) {
  v <- pick(epop, "epop", sex = s, year = t, age = age_label(a))
  v / sum(v)
}
# Transition matrix (origin level in columns, destination in rows) that takes the
# distribution p0 to p1, moving people only upwards and keeping their rank in the
# cohort: the people with the highest education at age a are those with the highest
# education at a + 1. A person may move up more than one level in one step. If the
# share at or below a level would rise (rounding in the published counts), those
# people stay where they are.
couple <- function(p0, p1) {
  c0 <- c(0, cumsum(p0)); c1 <- c(0, pmin(cumsum(p1), cumsum(p0)))
  c0[ns + 1] <- 1; c1[ns + 1] <- 1
  Tm <- matrix(0, ns, ns)
  for (i in 1:ns) {
    if (p0[i] <= 0) { Tm[i, i] <- 1; next }
    for (j in 1:ns)
      Tm[j, i] <- max(0, min(c0[i + 1], c1[j + 1]) - max(c0[i], c1[j])) / p0[i]
  }
  Tm
}
# Ages 0-4 and 5-9: everyone moves from no education to incomplete primary and from
# incomplete primary to primary (Singapore's Compulsory Education Act; WIC has no
# education detail below age 15). Ages 10-14: girls and boys in primary move to the
# WIC distribution of their cohort at ages 15-19. Ages 15-19 to 30-34: transitions
# from the change in the cohort's distribution between two periods. In DemoKin the
# survival of a step depends on the level at the end of the step, so the shares at
# a + 1 are first divided by survival by level. From age 35 on, WIC cohorts show no
# further change in attainment (checked below), and the matrices are identity matrices.
last_age_with_transitions <- 30
build_T <- function(t, s, U) {
  L <- replicate(na, diag(ns), simplify = FALSE)
  L[[1]][, 1] <- c(0, 1, 0, 0, 0, 0)
  L[[2]][, 2] <- c(0, 0, 1, 0, 0, 0)
  for (a in seq(10, last_age_with_transitions, 5)) {
    i <- a / 5 + 1
    p0 <- if (a == 10) c(0, 0, 1, 0, 0, 0) else shares(a, t, s)
    p1 <- shares(a + 5, t + 5, s) / U[i, ]
    L[[i]] <- couple(p0, p1 / sum(p1))
  }
  L
}

U_f <- lapply(periods, build_U, s = "Female")
U_m <- lapply(periods, build_U, s = "Male")
F_l <- lapply(periods, build_F)
T_f <- Map(build_T, periods, "Female", U_f)
T_m <- Map(build_T, periods, "Male", U_m)

U_mat_fem_edu  <- lapply(U_f, Matrix, sparse = TRUE)
U_mat_male_edu <- lapply(U_m, Matrix, sparse = TRUE)
F_mat_fem_edu  <- lapply(F_l, Matrix, sparse = TRUE)
F_mat_male_edu <- F_mat_fem_edu       # same fertility for men (androgynous approximation)
T_mat_fem_edu  <- unname(T_f)
T_mat_male_edu <- unname(T_m)
# same compression and format as the other *_edu data sets of the package
for (obj in c("U_mat_fem_edu", "U_mat_male_edu", "F_mat_fem_edu", "F_mat_male_edu",
              "T_mat_fem_edu", "T_mat_male_edu"))
  save(list = obj, file = file.path("data", paste0(obj, ".rda")), compress = "bzip2", version = 2)

# ------------------------------------------------------------------
# Checks
# ------------------------------------------------------------------
out <- function(...) cat(..., "\n")
lev <- c("none", "inc.prim", "prim", "low.sec", "upp.sec", "post.sec")
pc <- function(x) paste(sprintf("%5.1f", 100 * x), collapse = "")

# 1. Valid transition matrices
allT <- c(unlist(T_mat_fem_edu, recursive = FALSE), unlist(T_mat_male_edu, recursive = FALSE))
out("1. Transition matrices: smallest entry", min(sapply(allT, min)),
    "; largest deviation of a column sum from 1", signif(max(sapply(allT, function(m) max(abs(colSums(m) - 1)))), 2))
out("   Women, 2020 (origin -> destination: probability):")
for (i in 3:7) {
  m <- T_mat_fem_edu[[1]][[i]]; off <- which(row(m) != col(m) & m > 5e-4, arr.ind = TRUE)
  out("  ", age_label(ages[i]), ":", if (nrow(off)) paste(sprintf("%s -> %s: %.3f", lev[off[, 2]], lev[off[, 1]], m[off]), collapse = "; ") else "none")
}
up <- sapply(seq(35, 60, 5), function(a) {
  p0 <- shares(a, 2020, "Female"); p1 <- shares(a + 5, 2025, "Female") / U_f[[1]][as.character(a), ]
  sum(pmax(0, cumsum(p0) - cumsum(p1 / sum(p1)))[1:5]) })
out("   Upward movement implied by WIC cohorts of women aged 35-60 in 2020 (sum of gains in cumulative shares):",
    paste(sprintf("%.4f", up), collapse = " "))

# 2. The cohort born in 2020, projected through its matrices, against WIC
out("2. Cohort born 2020: model vs WIC SSP2-ZM, % by level (", paste(lev, collapse = ", "), ")")
for (s in c("Female", "Male")) {
  TT <- if (s == "Female") T_mat_fem_edu else T_mat_male_edu
  x <- c(1, 0, 0, 0, 0, 0)
  for (i in 1:10) {
    x <- TT[[i]][[i]] %*% x
    a <- i * 5
    if (a %in% c(15, 20, 25, 30, 50)) out(sprintf("   %-6s age %2d (%d): model %s | WIC %s", s, a, 2020 + a,
                                               pc(x), pc(shares(a, 2020 + a, s))))
  }
}

# 3. Closed projection from the WIC population of 2020 with these inputs, against WIC
pop2020 <- function(s) {
  P <- matrix(0, na, ns)
  for (i in seq_along(ages)) {
    a <- ages[i]
    if (a < 15) P[i, c(1, 2, 3)[a / 5 + 1]] <- epop$epop[epop$sex == s & epop$year == 2020 &
                                                        epop$age == age_label(a) & epop$education == "Total"]
    else P[i, ] <- pick(epop, "epop", sex = s, year = 2020, age = if (a == 100) "100+" else age_label(a))
  }
  P
}
step <- function(P, U, TT) {
  Q <- matrix(0, na, ns)
  for (i in 1:na) { j <- min(i + 1, na); Q[j, ] <- Q[j, ] + as.vector(TT[[i]] %*% P[i, ]) * U[i, ] }
  Q
}
Pf <- pop2020("Female"); Pm <- pop2020("Male")
out("3. Closed projection from the WIC population of 2020 (sex ratio at birth 1.06) vs WIC SSP2-ZM")
for (k in 1:14) {
  B <- sum(F_l[[k]] * Pf)
  Pf <- step(Pf, U_f[[k]], T_f[[k]]); Pm <- step(Pm, U_m[[k]], T_m[[k]])
  Pf[1, 1] <- B / 2.06; Pm[1, 1] <- B * 1.06 / 2.06
  yr <- 2020 + 5 * k
  if (yr %in% c(2050, 2090)) {
    tot_w <- epop$epop[epop$sex == "Both" & epop$age == "All" & epop$year == yr & epop$education == "Total"]
    old_w <- sum(epop$epop[epop$sex %in% c("Male", "Female") & epop$year == yr & epop$education == "Total" &
                           epop$age %in% c(sapply(seq(65, 95, 5), age_label), "100+")])
    out(sprintf("   %d: population (000s) model %.0f, WIC %.0f; aged 65+ model %.0f, WIC %.0f",
                yr, sum(Pf) + sum(Pm), tot_w, sum(Pf[14:21, ]) + sum(Pm[14:21, ]), old_w))
    for (a in c(20, 30, 50, 70))
      out(sprintf("   %d women aged %d, %% by level: model %s | WIC %s", yr, a,
                  pc(Pf[a / 5 + 1, ] / sum(Pf[a / 5 + 1, ])), pc(shares(a, yr, "Female"))))
  }
}

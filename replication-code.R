# =============================================================================
# Replication: Exley & Kessler (2022), "The Gender Gap in Self-Promotion", QJE
# Empirical Methods (UZH, HS 2026), Problem Set 3
#
# Structure
#   0. Setup and helpers
#   1. Main result: Table II (all panels; Panel A = main column)
#   2. Figures I (A-C) and II (A-D)
#   3. Critical evaluation: omitted variable bias (OVB)
#        3a. Textbook OVB: omitting performance (formula check)
#        3b. Demographic controls, Gelbach decomposition, Oster (2019) bounds
#        3c. Beliefs as control ("bad control" / mediator)
#   4. Extensions and robustness
#        4a. Tobit (scale is censored at 0 and 100)
#        4b. Pooled sample with version FE, MTurk vs. Prolific
#        4c. Incentive effect: Self-Promotion vs. Private (randomized, wave 1)
#        4d. Youth sample: GPA / FRPL / minority controls and gap by grade
#        4e. Coefficient plot across all study versions
#
# Usage: set the working directory to the "replication" folder, then
#   Rscript code/replication.R
# Data (from Harvard Dataverse, doi:10.7910/DVN/YSWKHY) are expected in data/.
# Output goes to output/tables and output/figures.
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(haven)      # read Stata files
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(sandwich)   # robust (HC1) standard errors, = Stata vce(robust)
  library(lmtest)
  library(survival)   # Tobit via survreg
  library(patchwork)  # combine plots
})

dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

main      <- read_dta("data/main.dta")       # one row per participant
main_long <- read_dta("data/main_long.dta")  # one row per participant x (uninformed/informed)
youth     <- read_dta("data/youth_long.dta")

FE    <- paste0("ncorr", 1:21)                       # performance dummies (0..20 correct)
FE_Y  <- grep("^ncorr", names(youth), value = TRUE)  # youth: 0..10 correct
OUTC  <- c(perf_ = "Performance", bucket_ = "Performance bucket",
           apply_ = "Willingness to apply", succeed_ = "Success")

# OLS with HC1 robust SEs; returns the coefficient row for `term`
ols <- function(formula, data, term = "female") {
  m  <- lm(formula, data = data)
  ct <- coeftest(m, vcov = vcovHC(m, type = "HC1"))
  data.frame(term = term, b = ct[term, 1], se = ct[term, 2], p = ct[term, 4],
             N = nobs(m), r2 = summary(m)$r.squared)
}
stars <- function(p) ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .1, "*", "")))
fmt   <- function(b, se, p) sprintf("%.2f%s (%.2f)", b, stars(p), se)

# Formula: y ~ female + FE dummies, no constant (exactly as in the authors' run.do)
f_fe <- function(y, x = "female", fe = FE)
  as.formula(paste(y, "~ 0 +", paste(c(x, fe), collapse = " + ")))

# Simple LaTeX table writer (booktabs)
write_tex <- function(df, file, caption = "") {
  cols <- names(df)
  out <- c("\\begin{table}[htbp]\\centering",
           sprintf("\\caption{%s}", caption),
           sprintf("\\begin{tabular}{l%s}", strrep("c", length(cols) - 1)),
           "\\toprule", paste(paste(cols, collapse = " & "), "\\\\"), "\\midrule",
           apply(df, 1, function(r) paste(paste(r, collapse = " & "), "\\\\")),
           "\\bottomrule", "\\end{tabular}",
           "\\par\\footnotesize Robust (HC1) standard errors in parentheses. * p<0.10, ** p<0.05, *** p<0.01.",
           "\\end{table}")
  writeLines(gsub("%", "\\\\%", out), file)
}
ALL_TABS <- list()   # collected for the Word / Excel export at the end
save_tab <- function(df, name, caption) {
  ALL_TABS[[name]] <<- list(df = as.data.frame(df), caption = caption)
  write.csv(df, file.path("output/tables", paste0(name, ".csv")), row.names = FALSE)
  write_tex(df, file.path("output/tables", paste0(name, ".tex")), caption)
}

theme_set(theme_minimal(base_size = 12) +
          theme(legend.position = "bottom", panel.grid.minor = element_blank()))
COLS <- c(Female = "black", Male = "#1f77b4")

unf <- main_long %>% filter(uninform == 1)   # evaluations before performance info

# ---- 1a. Table I: study versions by wave (sample sizes) ---------------------
cnt <- function(v) sum(main[[v]] == 1, na.rm = TRUE)
cell <- function(v, tag) sprintf("%s (N = %s)", tag, format(cnt(v), big.mark = ","))
tab1 <- data.frame(
  Wave = c("Wave 1", "Wave 2", "Wave 3", "Wave 4", "Wave 5", "Youth"),
  `Self-Promotion` = c(cell("t_selfpro", "New"), "", "", "", "", ""),
  Private = c(cell("t_private", "New"), cell("t_private2", "Replication"),
              cell("t_private3", "Replication"), "", cell("t_private5", "Replication"),
              sprintf("Replication (N = %s)", format(n_distinct(youth$subject), big.mark = ","))),
  `Self-Promotion (Risky)` = c(cell("t_risky", "New"), "", "", "", "", ""),
  `Private (Social Norms)` = c("", cell("t_norms2", "New"), "", "", "", ""),
  `Private (Imm. Informed)` = c("", "", cell("t_imm3", "New"), cell("t_imm4", "Replication"), "", ""),
  `Private (Other-Evaluation)` = c("", "", "", cell("t_other4", "New"), "", ""),
  `Private (Verbal)` = c("", "", "", "", cell("t_verbal5", "New"), ""),
  check.names = FALSE)
save_tab(tab1, "table1_study_versions",
         sprintf("Replication of Table I: study versions by wave (total online N = %s)",
                 format(nrow(main), big.mark = ",")))

# ---- 1. Main result: Table II ----------------------------------------------
panels <- c(A = "t_selfpro",  B = "t_risky",  C = "t_private", D = "t_private2",
            E = "t_norms2",   F = "t_private3", J = "t_private5", K = "t_verbal5",
            L = "allself")
labels <- c(A = "Self-Promotion, wave 1", B = "Self-Promotion (Risky), wave 1",
            C = "Private, wave 1", D = "Private, wave 2",
            E = "Private (Social Norms), wave 2", F = "Private, wave 3",
            J = "Private, wave 5", K = "Private (Verbal), wave 5",
            L = "All own math evaluations (pooled)")

tab2_long <- bind_rows(lapply(names(panels), function(p) {
  d <- unf %>% filter(.data[[panels[p]]] == 1)
  bind_rows(lapply(names(OUTC), function(y) {
    r <- ols(f_fe(y), d); r$panel <- p; r$outcome <- y; r
  }))
}))

tab2 <- tab2_long %>%
  mutate(cell = fmt(b, se, p)) %>%
  select(panel, outcome, cell, N) %>%
  pivot_wider(names_from = outcome, values_from = cell) %>%
  mutate(Panel = paste0(panel, ": ", labels[panel])) %>%
  select(Panel, N, all_of(names(OUTC))) %>%
  rename_with(~ OUTC[.x], all_of(names(OUTC)))
save_tab(tab2, "table2_replication",
         "Replication of Table II: Female coefficient, OLS with performance fixed effects")

# Paper values for Panel A, to document the match
paper_A <- data.frame(outcome = names(OUTC), b_paper = c(-12.68, -0.59, -15.31, -15.09),
                      se_paper = c(2.96, 0.13, 3.46, 3.46))
cmpA <- tab2_long %>% filter(panel == "A") %>%
  select(outcome, b, se, N) %>% left_join(paper_A, by = "outcome") %>%
  mutate(outcome = OUTC[outcome], diff_b = round(b - b_paper, 3),
         b = round(b, 2), se = round(se, 2))
save_tab(cmpA, "table2A_vs_paper", "Table II Panel A: replication vs. published values")
cat("\n== Table II Panel A vs. paper ==\n"); print(cmpA)

# ---- 1b. Table III: informed evaluations (after performance information) ----
inf <- main_long %>% filter(inform == 1)
panels3 <- c(A = "t_selfpro", B = "t_risky", C = "t_private", D = "t_private2",
             E = "t_norms2", F = "t_private3", G = "t_imm3", H = "t_imm4",
             I = "t_other4", J = "t_private5", K = "t_verbal5", L = "allself")
labels3 <- c(labels, G = "Private (Immediately Informed), wave 3",
             H = "Private (Immediately Informed), wave 4",
             I = "Private (Other-Evaluation), wave 4")
tab3_long <- bind_rows(lapply(names(panels3), function(p) {
  d <- inf %>% filter(.data[[panels3[p]]] == 1)
  bind_rows(lapply(names(OUTC), function(y) {
    r <- ols(f_fe(y), d); r$panel <- p; r$outcome <- y; r
  }))
}))
tab3 <- tab3_long %>% mutate(cell = fmt(b, se, p)) %>%
  select(panel, outcome, cell, N) %>%
  pivot_wider(names_from = outcome, values_from = cell) %>%
  mutate(Panel = paste0(panel, ": ", labels3[panel])) %>%
  select(Panel, N, all_of(names(OUTC))) %>%
  rename_with(~ OUTC[.x], all_of(names(OUTC)))
save_tab(tab3, "table3_replication",
         "Replication of Table III: informed evaluations, OLS with performance fixed effects")

# ---- 1c. Table IV: youth sample by grade ------------------------------------
tab4_long <- bind_rows(lapply(c("uninform", "inform"), function(j) {
  bind_rows(lapply(names(OUTC), function(y) {
    bind_rows(lapply(6:12, function(g) {
      r <- ols(f_fe(y, fe = FE_Y), youth %>% filter(.data[[j]] == 1, grade == g))
      r$grade <- g; r$outcome <- y; r$timing <- j; r
    }))
  }))
}))
tab4 <- tab4_long %>%
  mutate(Question = paste0(ifelse(timing == "inform", "Informed ", ""), OUTC[outcome]),
         cell = fmt(b, se, p)) %>%
  select(Question, grade, cell) %>%
  pivot_wider(names_from = grade, values_from = cell, names_prefix = "Grade ")
tab4 <- rbind(tab4, c("N", tab4_long %>% filter(timing == "uninform", outcome == "perf_") %>%
                         arrange(grade) %>% pull(N) %>% format(big.mark = ",") %>% trimws()))
save_tab(tab4, "table4_replication",
         "Replication of Table IV: gender gap in evaluations among youth, by grade")

# ---- 2. Figures I and II ----------------------------------------------------
ecdf_plot <- function(d, var, xlab, vline = NULL) {
  d <- d %>% filter(!is.na(.data[[var]])) %>%
    mutate(Gender = ifelse(female == 1, "Female", "Male"))
  g <- ggplot(d, aes(x = .data[[var]], colour = Gender, linetype = Gender)) +
    stat_ecdf(linewidth = 1.1) +
    scale_colour_manual(values = COLS) +
    scale_linetype_manual(values = c(Female = "solid", Male = "dashed")) +
    labs(x = xlab, y = "CDF", colour = NULL, linetype = NULL)
  if (!is.null(vline)) g <- g + geom_vline(xintercept = vline, colour = "grey50")
  g
}

# Figure I: all math versions (waves 1-5, excl. verbal)
mm <- main %>% filter(allmath == 1)
fig1 <- (ecdf_plot(mm, "num_correct", "(A) Performance (correct out of 20)") |
         ecdf_plot(mm, "belief", "(B) Belief about performance") |
         ecdf_plot(mm, "belief_gap", "(C) Belief - Performance", vline = 0) +
           scale_x_continuous(limits = c(-15, 15))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave("output/figures/figure1.pdf", fig1, width = 12, height = 4.5)
ggsave("output/figures/figure1.png", fig1, width = 12, height = 4.5, dpi = 200)

desc1 <- mm %>% group_by(Gender = ifelse(female == 1, "Female", "Male")) %>%
  summarise(N = n(), performance = mean(num_correct), belief = mean(belief),
            belief_minus_perf = mean(belief_gap), .groups = "drop")
ks <- sapply(c("num_correct", "belief", "belief_gap"), function(v)
  suppressWarnings(ks.test(mm[[v]][mm$female == 1], mm[[v]][mm$female == 0])$p.value))
tt <- sapply(c("num_correct", "belief", "belief_gap"), function(v)
  t.test(mm[[v]] ~ mm$female)$p.value)
desc1 <- rbind(desc1 %>% mutate(across(where(is.numeric), ~ round(.x, 2))),
               data.frame(Gender = "t-test p", N = NA, performance = tt[1], belief = tt[2], belief_minus_perf = tt[3]),
               data.frame(Gender = "KS-test p", N = NA, performance = ks[1], belief = ks[2], belief_minus_perf = ks[3]))
save_tab(desc1, "figure1_descriptives", "Figure I: means by gender (paper: women 9.94 / 8.77, men 9.34 / 11.05)")
cat("\n== Figure I descriptives ==\n"); print(desc1)

# Figure II: raw (uninformed) self-evaluations, Self-Promotion version
sp <- main %>% filter(t_selfpro == 1)
fig2 <- (ecdf_plot(sp, "perf_1", "(A) Performance evaluation (0-100)") |
         ecdf_plot(sp, "bucket_1", "(B) Performance bucket (1-6)") |
         ecdf_plot(sp, "apply_1", "(C) Willingness to apply (0-100)") |
         ecdf_plot(sp, "succeed_1", "(D) Success (0-100)")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave("output/figures/figure2.pdf", fig2, width = 14, height = 4.5)
ggsave("output/figures/figure2.png", fig2, width = 14, height = 4.5, dpi = 200)

# ---- 3. Critical evaluation: OVB -------------------------------------------
# 3a. Textbook OVB: what if we did NOT control for performance?
#     Long:  y = b1*female + g*perf + u ;  Short: y = b1s*female + v
#     OVB formula: b1s - b1 = g * delta, where delta = Cov(female, perf)/Var(female)
#     (Here with a linear performance control so the formula holds exactly.)
ovb_one <- function(dA, sample_label) bind_rows(lapply(names(OUTC), function(y) {
  short <- lm(as.formula(paste(y, "~ female")), dA)
  long  <- lm(as.formula(paste(y, "~ female + num_correct")), dA)
  aux   <- lm(num_correct ~ female, dA %>% filter(!is.na(.data[[y]])))
  fe    <- lm(f_fe(y), dA)   # paper: performance dummies (non-linear)
  g <- coef(long)["num_correct"]; delta <- coef(aux)["female"]
  data.frame(Sample = sample_label, Outcome = OUTC[y],
             `Short (no perf.)` = round(coef(short)["female"], 2),
             `Long (linear perf.)` = round(coef(long)["female"], 2),
             `Long (perf. FE, paper)` = round(coef(fe)["female"], 2),
             `gamma (perf. -> eval)` = round(g, 2),
             `delta (female -> perf.)` = round(delta, 2),
             `Bias = gamma*delta` = round(g * delta, 2),
             `Short - Long` = round(coef(short)["female"] - coef(long)["female"], 2),
             check.names = FALSE, row.names = NULL)
}))
ovb_perf <- bind_rows(ovb_one(unf %>% filter(t_selfpro == 1), "Panel A (Self-Promotion)"),
                      ovb_one(unf %>% filter(allself == 1), "Panel L (pooled)"))
save_tab(ovb_perf, "ovb_performance_formula",
         "OVB formula: omitting performance (linear performance control)")
cat("\n== OVB from omitting performance (Panel A sample) ==\n"); print(ovb_perf)

# 3b. Observable controls on the pooled sample (Panel L)
L <- unf %>% filter(allself == 1) %>%
  filter(!is.na(age), !is.na(educ_num), !is.na(feel_repub))
CTRL <- c("age", "educ_num", "feel_repub")

ctrl_tab <- bind_rows(lapply(names(OUTC), function(y) {
  s  <- ols(f_fe(y), L)
  l  <- ols(f_fe(y, c("female", CTRL)), L)
  data.frame(Outcome = OUTC[y], N = s$N,
             `FE only` = fmt(s$b, s$se, s$p),
             `+ age, educ., rep. leaning` = fmt(l$b, l$se, l$p),
             `Change` = round(l$b - s$b, 2), check.names = FALSE)
}))
save_tab(ctrl_tab, "ovb_demographic_controls",
         "Adding demographic controls (pooled own-math evaluations, uninformed)")

# Gelbach (2016) decomposition: how much of (short - long) each control explains
gelbach <- function(y, data, controls) {
  data <- data %>% filter(!is.na(.data[[y]]))   # same sample in all regressions
  long <- lm(f_fe(y, c("female", controls)), data)
  short <- lm(f_fe(y), data)
  parts <- sapply(controls, function(k) {
    aux <- lm(f_fe(k), data)              # delta_k: female -> control k (given FE)
    coef(long)[k] * coef(aux)["female"]   # gamma_k * delta_k
  })
  data.frame(Outcome = OUTC[y], Control = controls,
             contribution = round(parts, 3),
             total_short_minus_long = round(coef(short)["female"] - coef(long)["female"], 3),
             row.names = NULL)
}
gel <- bind_rows(lapply(names(OUTC), gelbach, data = L, controls = CTRL))
save_tab(gel, "ovb_gelbach_decomposition",
         "Gelbach decomposition: contribution of each control to the change in the Female coefficient")

# Oster (2019) bounds: how strong would unobservables have to be?
# beta* = beta_long - delta*(beta_short - beta_long)*(Rmax - R_long)/(R_long - R_short)
# delta_for_zero: proportional selection needed to explain away the whole gap.
oster <- bind_rows(lapply(names(OUTC), function(y) {
  s <- lm(f_fe(y), L); l <- lm(f_fe(y, c("female", CTRL)), L)
  # R2 of models WITH intercept (no-constant lm reports uncentered R2)
  Rs <- summary(lm(update(f_fe(y), . ~ . + 1), L))$r.squared
  Rl <- summary(lm(update(f_fe(y, c("female", CTRL)), . ~ . + 1), L))$r.squared
  bs <- coef(s)["female"]; bl <- coef(l)["female"]
  Rmax <- min(1, 1.3 * Rl)
  bstar <- bl - 1 * (bs - bl) * (Rmax - Rl) / (Rl - Rs)
  d0 <- bl / ((bs - bl) * (Rmax - Rl) / (Rl - Rs))
  data.frame(Outcome = OUTC[y], beta_short = round(bs, 2), beta_long = round(bl, 2),
             R2_short = round(Rs, 3), R2_long = round(Rl, 3), Rmax = round(Rmax, 3),
             `beta* (delta=1)` = round(bstar, 2), `delta for beta=0` = round(d0, 1),
             check.names = FALSE)
}))
save_tab(oster, "ovb_oster_bounds", "Oster (2019) bounds, Rmax = 1.3 x R2(long), delta = 1")
cat("\n== Oster bounds ==\n"); print(oster)

# General math belief is only asked in some waves -> separate sample
Lg <- unf %>% filter(allself == 1, !is.na(general_math))
gm_tab <- bind_rows(lapply(names(OUTC), function(y) {
  s <- ols(f_fe(y), Lg); l <- ols(f_fe(y, c("female", "general_math")), Lg)
  data.frame(Outcome = OUTC[y], N = s$N, `FE only` = fmt(s$b, s$se, s$p),
             `+ general math belief` = fmt(l$b, l$se, l$p), check.names = FALSE)
}))
save_tab(gm_tab, "ovb_general_math_belief",
         "Controlling for general math self-belief (subsample where it is asked)")

# 3c. Beliefs about own performance: confounder or mediator ("bad control")?
bel_tab <- bind_rows(lapply(names(OUTC), function(y) {
  s <- ols(f_fe(y), L); l <- ols(f_fe(y, c("female", "belief")), L)
  data.frame(Outcome = OUTC[y], `FE only` = fmt(s$b, s$se, s$p),
             `+ belief about own score` = fmt(l$b, l$se, l$p),
             `Share of gap explained` = sprintf("%.0f%%", 100 * (1 - l$b / s$b)),
             check.names = FALSE)
}))
save_tab(bel_tab, "ovb_belief_control",
         "Controlling for beliefs about own performance (potential bad control)")

# ---- 4. Extensions and robustness ------------------------------------------
# 4a. Tobit: the 0-100 scales are censored at both ends
tobit_tab <- bind_rows(lapply(c("perf_", "apply_", "succeed_"), function(y) {
  d <- L %>% filter(!is.na(.data[[y]]))
  lo <- ifelse(d[[y]] <= 0, NA, d[[y]]); hi <- ifelse(d[[y]] >= 100, NA, d[[y]])
  X <- as.matrix(d[, c("female", FE)]); X <- X[, colSums(X) > 0]
  tm <- survreg(Surv(lo, hi, type = "interval2") ~ 0 + X, dist = "gaussian")
  o  <- ols(f_fe(y), d)
  data.frame(Outcome = OUTC[y], N = nrow(d),
             `Share at 0 or 100` = sprintf("%.1f%%", 100 * mean(d[[y]] %in% c(0, 100))),
             OLS = fmt(o$b, o$se, o$p),
             Tobit = fmt(coef(tm)["Xfemale"], sqrt(vcov(tm)["Xfemale", "Xfemale"]),
                         2 * pnorm(-abs(coef(tm)["Xfemale"] / sqrt(vcov(tm)["Xfemale", "Xfemale"])))),
             check.names = FALSE)
}))
save_tab(tobit_tab, "robust_tobit", "OLS vs. Tobit (censored at 0 and 100), pooled sample")
cat("\n== Tobit ==\n"); print(tobit_tab)

# 4b. Pooled sample with study-version fixed effects; MTurk (waves 1-4) vs Prolific (wave 5)
vers <- c("t_selfpro", "t_risky", "t_private", "t_private2", "t_norms2", "t_private3", "t_private5")
Lv <- unf %>% filter(allself == 1) %>%
  mutate(version = factor(apply(across(all_of(vers)), 1, function(r) vers[which(r == 1)][1])),
         prolific = as.integer(t_private5 == 1),
         femaleXprolific = female * prolific)
pool_tab <- bind_rows(lapply(names(OUTC), function(y) {
  a <- ols(f_fe(y), Lv)
  b <- ols(as.formula(paste(y, "~ female + version +", paste(FE[-1], collapse = "+"))), Lv)
  c <- lm(as.formula(paste(y, "~ female + femaleXprolific + version +", paste(FE[-1], collapse = "+"))), Lv)
  cc <- coeftest(c, vcov = vcovHC(c, type = "HC1"))
  data.frame(Outcome = OUTC[y], `Pooled (paper, Panel L)` = fmt(a$b, a$se, a$p),
             `+ version FE` = fmt(b$b, b$se, b$p),
             `Female (MTurk)` = fmt(cc["female", 1], cc["female", 2], cc["female", 4]),
             `Female x Prolific` = fmt(cc["femaleXprolific", 1], cc["femaleXprolific", 2], cc["femaleXprolific", 4]),
             check.names = FALSE)
}))
save_tab(pool_tab, "robust_version_fe_platform",
         "Pooled sample: version fixed effects and MTurk vs. Prolific heterogeneity")

# 4c. Do self-promotion incentives change the gap? (versions randomized within wave 1)
w1 <- unf %>% filter(t_selfpro == 1 | t_private == 1)
inc_tab <- bind_rows(lapply(names(OUTC), function(y) {
  m <- lm(f_fe(y, c("female", "t_selfpro", "femaleXt_selfpro")), w1)
  ct <- coeftest(m, vcov = vcovHC(m, type = "HC1"))
  data.frame(Outcome = OUTC[y], N = nobs(m),
             Female = fmt(ct["female", 1], ct["female", 2], ct["female", 4]),
             `Self-Promotion` = fmt(ct["t_selfpro", 1], ct["t_selfpro", 2], ct["t_selfpro", 4]),
             `Female x Self-Promotion` = fmt(ct["femaleXt_selfpro", 1], ct["femaleXt_selfpro", 2], ct["femaleXt_selfpro", 4]),
             check.names = FALSE)
}))
save_tab(inc_tab, "extension_incentives",
         "Effect of self-promotion incentives by gender (wave 1, randomized versions)")

# 4d. Youth sample: gap by grade and with school-record controls (GPA, FRPL, minority)
yu <- youth %>% filter(uninform == 1)
yctrl <- c("overall_gpa_non", "frpl", "minority")
yu_c <- yu %>% filter(if_all(all_of(yctrl), ~ !is.na(.x)))
youth_tab <- bind_rows(lapply(names(OUTC), function(y) {
  a <- ols(f_fe(y, fe = FE_Y), yu_c)
  b <- ols(f_fe(y, c("female", yctrl), fe = FE_Y), yu_c)
  data.frame(Outcome = OUTC[y], N = a$N, `FE only` = fmt(a$b, a$se, a$p),
             `+ GPA, FRPL, minority` = fmt(b$b, b$se, b$p), check.names = FALSE)
}))
save_tab(youth_tab, "extension_youth_controls",
         "Youth sample: adding school-record controls (uninformed evaluations)")

by_grade <- bind_rows(lapply(6:12, function(g) {
  r <- ols(f_fe("perf_", fe = FE_Y), yu %>% filter(grade == g)); r$grade <- g; r
}))
fig_grade <- ggplot(by_grade, aes(grade, b)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_pointrange(aes(ymin = b - 1.96 * se, ymax = b + 1.96 * se)) +
  scale_x_continuous(breaks = 6:12) +
  labs(x = "School grade", y = "Female coefficient (performance evaluation, 0-100)",
       title = "Gender gap in self-evaluation by grade (youth sample, 95% CI)")
ggsave("output/figures/youth_gap_by_grade.png", fig_grade, width = 7, height = 4.5, dpi = 200)
ggsave("output/figures/youth_gap_by_grade.pdf", fig_grade, width = 7, height = 4.5)
write.csv(by_grade, "output/tables/youth_gap_by_grade.csv", row.names = FALSE)

# 4e. Coefficient plot across study versions (performance evaluation)
cp <- tab2_long %>% filter(outcome == "perf_") %>%
  mutate(label = factor(paste0(panel, ": ", labels[panel]),
                        levels = rev(paste0(names(labels), ": ", labels))),
         type = ifelse(panel == "K", "Verbal task (placebo)",
                       ifelse(panel == "L", "Pooled", "Math & science task")))
fig_cp <- ggplot(cp, aes(b, label, colour = type)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_pointrange(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se)) +
  scale_colour_manual(values = c("Math & science task" = "black", "Pooled" = "#d62728",
                                 "Verbal task (placebo)" = "#1f77b4")) +
  labs(x = "Female coefficient, performance evaluation (0-100), 95% CI", y = NULL, colour = NULL)
ggsave("output/figures/coefplot_versions.png", fig_cp, width = 8, height = 5, dpi = 200)
ggsave("output/figures/coefplot_versions.pdf", fig_cp, width = 8, height = 5)

# ---- 5. Export all tables to Word (.docx) and Excel (.xlsx) ----------------
suppressPackageStartupMessages({ library(officer); library(flextable); library(openxlsx) })
ALL_TABS[["youth_gap_by_grade"]] <- list(
  df = by_grade %>% transmute(Grade = grade, N, Female = fmt(b, se, p)),
  caption = "Youth sample: gender gap in performance evaluation by grade")

doc <- read_docx()
for (nm in names(ALL_TABS)) {
  t <- ALL_TABS[[nm]]
  ft <- flextable(t$df) %>% theme_booktabs() %>% fontsize(size = 9, part = "all") %>%
    font(fontname = "Times New Roman", part = "all") %>% autofit()
  ft <- set_table_properties(ft, layout = "autofit", width = 1)
  doc <- doc %>% body_add_par(t$caption, style = "heading 2") %>%
    body_add_flextable(ft)
  if (!nm %in% c("table1_study_versions", "table2A_vs_paper", "figure1_descriptives"))
    doc <- doc %>% body_add_par("Robust (HC1) standard errors in parentheses. * p<0.10, ** p<0.05, *** p<0.01.",
                                style = "Normal")
  doc <- doc %>% body_add_break()
}
print(doc, target = "output/tables/all_tables.docx")

wb <- createWorkbook()
for (nm in names(ALL_TABS)) {
  sh <- substr(nm, 1, 31)
  addWorksheet(wb, sh)
  writeData(wb, sh, ALL_TABS[[nm]]$caption, startRow = 1)
  writeData(wb, sh, ALL_TABS[[nm]]$df, startRow = 3,
            headerStyle = createStyle(textDecoration = "bold", border = "bottom"))
  setColWidths(wb, sh, cols = 1:ncol(ALL_TABS[[nm]]$df), widths = "auto")
}
saveWorkbook(wb, "output/tables/all_tables.xlsx", overwrite = TRUE)

writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
cat("\nDone. Tables in output/tables, figures in output/figures.\n")

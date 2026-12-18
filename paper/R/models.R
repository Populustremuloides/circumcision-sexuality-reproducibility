# Fit the design first. For each question use the matching complete-case domain.
adjustment <- "circ + age10 + I(age10^2) + cycle + race + educ + born_elsewhere"
questions <- c("behavior", "combined", "gay", "bi", "behavior_het", "behavior_gb", "interaction")

model_fit <- function(design, key, restriction = "all") {
  v <- design$variables
  take <- v$eligible
  if (key == "behavior_het") take <- take & v$id %in% 1
  if (key == "behavior_gb") take <- take & v$id %in% 2:3
  outcome <- if (key %in% c("combined","gay","bi")) key else "behavior"
  rhs <- adjustment
  if (key == "interaction") rhs <- paste(rhs, "+ combined + circ:combined")
  if (restriction == "any_sex") take <- take & v$any_sex %in% 1
  if (restriction == "no_ambiguous") take <- take & !v$ambiguous
  if (restriction == "no_screen") take <- take & !v$screen_no
  if (restriction == "common") take <- take & !is.na(v$combined) & !is.na(v$behavior)
  if (restriction == "income") rhs <- paste(rhs, "+ income")
  form <- as.formula(paste(outcome, "~", rhs))
  available <- take & !is.na(v$circ) & !is.na(v[[outcome]])
  sel <- which(available & complete.cases(v[all.vars(form)]))
  domain <- design[sel, ]
  fit <- svyglm(form, design = domain, family = quasibinomial(),
                control = glm.control(epsilon = 1e-12, maxit = 100))
  term <- if (key == "interaction") "circ:combined" else "circ"
  row <- estimate(fit, term, key, domain)
  raw <- NULL
  if (key != "interaction") {
    raw <- do.call(rbind, lapply(0:1, function(k) {
      ix <- which(available & v$circ == k)
      y <- v[[outcome]][ix]
      data.frame(key = key, group = c("intact","circumcised")[k+1],
                 n = length(ix), events = sum(y), pct = 100 * weighted.mean(y, v$wt[ix]))
    }))
  }
  list(row = row, raw = raw, fit = fit, domain = domain)
}

estimate <- function(fit, term, key, domain) {
  b <- coef(fit)[[term]]
  se <- SE(fit)[[term]]
  df <- degf(domain) - fit$rank + 1
  stopifnot(fit$converged, fit$rank == length(coef(fit)), all(is.finite(coef(fit))),
            df == df.residual(fit), df > 0, is.finite(se), se > 0)
  ci <- exp(b + c(-1, 1) * qt(.975, df) * se)
  data.frame(key = key, first_year = min(domain$variables$year),
      last_year = max(domain$variables$year) + 1,
      n = length(unique(domain$variables$seqn)), events = sum(fit$y),
      measure = if (term == "circ") "OR" else "ratio_of_ORs",
      log_estimate = b, se = se, df = df, estimate = exp(b),
      low = ci[1], high = ci[2], p = 2 * pt(-abs(b / se), df))
}

# The two identity fits share heterosexual respondents. Keep their original
# survey clusters and interact every model term with the equation indicator.
pair_contrast <- function(design) {
  v <- design$variables
  stack <- rbind(transform(v, eq = 0, response = bi), transform(v, eq = 1, response = gay))
  ds <- svydesign(id = ~psu, strata = ~stratum, weights = ~wt, nest = TRUE, data = stack)
  form <- as.formula(paste0("response ~ eq * (", adjustment, ")"))
  sub <- ds[which(stack$eligible & complete.cases(stack[all.vars(form)])), ]
  f <- svyglm(form, design = sub, family = quasibinomial(),
              control = glm.control(epsilon = 1e-12, maxit = 100))
  ans <- estimate(f, "eq:circ", "identity_contrast", sub)
  ans$events <- NA_integer_  # No single binary endpoint for this comparison.
  ans
}

# Separate families are intentional. They do not control the entire analysis history.
all_models <- function(full, identity) {
  fits <- setNames(lapply(questions, function(key) {
    model_fit(if (key == "behavior") full else identity, key)
  }), questions)
  rows <- rbind(do.call(rbind, lapply(fits, "[[", "row")), pair_contrast(identity))
  a <- rows$key %in% c("behavior", "combined", "gay", "bi")
  b <- rows$key %in% c("behavior_het", "behavior_gb", "interaction")
  stopifnot(sum(a) == 4, sum(b) == 3, !any(a & b), nrow(rows) == 8)
  rows$family <- ifelse(a, "four_outcomes", ifelse(b, "three_subgroup_tests", "none"))
  rows$holm_family <- NA_real_
  rows$holm_family[a] <- p.adjust(rows$p[a], "holm")
  rows$holm_family[b] <- p.adjust(rows$p[b], "holm")
  rows$bonferroni_four <- NA_real_
  rows$bonferroni_four[a] <- p.adjust(rows$p[a], "bonferroni")
  rows$holm_eight <- p.adjust(rows$p, "holm")
  list(fits = fits, estimates = rows, prevalence = do.call(rbind, lapply(fits, "[[", "raw")))
}

# Different windows overlap. These are diagnostics, not new evidence of replication.
sensitivity <- function(d, full, identity) {
  late <- make_design(d, 2005)
  direct <- make_design(d, 2009)
  original_item <- make_design(d, 2001, 2013)
  check <- function(design, key, rule, keep = "all") {
    e <- model_fit(design, key, keep)$row
    data.frame(check = rule, e)
  }
  rbind(check(direct, "behavior", "direct_question"),
        check(full, "behavior", "exclude_ambiguous", "no_ambiguous"),
        check(full, "behavior", "exclude_screen_zeros", "no_screen"),
        check(identity, "behavior_het", "exclude_ambiguous", "no_ambiguous"),
        check(identity, "behavior", "common_sample", "common"),
        check(identity, "combined", "common_sample", "common"),
        check(original_item, "combined", "original_item"),
        check(full, "behavior", "income_adjusted", "income"),
        check(identity, "combined", "income_adjusted", "income"),
        do.call(rbind, lapply(questions[1:4], function(k) check(late, k, "initial_period"))),
        do.call(rbind, lapply(questions[1:6], function(k)
          check(if (k == "behavior") full else identity, k, "reported_any_sex", "any_sex"))))
}

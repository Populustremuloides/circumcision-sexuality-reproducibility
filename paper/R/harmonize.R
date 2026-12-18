# Keep the full positive-weight examination sample for the survey design.
# Eligibility, item response and complete-case filters are model-specific domains.
read_cycle <- function(y, sources) {
  component <- function(label) {
    path <- sources$local[sources$year == y & sources$component == label]
    stopifnot(length(path) == 1L)
    z <- foreign::read.xport(path)
    stopifnot(!anyNA(z$SEQN), !anyDuplicated(z$SEQN))
    z
  }
  d <- component("DEMO")
  sx <- component("SXQ")
  stopifnot(all(sx$SEQN %in% d$SEQN), all(d$SDDSRVYR == (y - 1997)/2))
  # A demographic left join keeps those without a questionnaire.
  s <- sx[match(d$SEQN, sx$SEQN), ]
  status <- match(s$SXQ280, c(2, 1)) - 1L
  id <- if (y == 1999) rep(NA_integer_, nrow(d)) else if (y == 2015)
    match(s$SXQ296, c(2, 1, 3)) else match(s$SXQ292, 1:3)
  raw_id <- if (y == 1999) NA_integer_ else if (y == 2015) s$SXQ296 else s$SXQ292
  sex_item <- if (y <= 2003) s$SXQ020 else if (y <= 2007) s$SXQ021 else s$SXD021
  any_sex <- match(sex_item, c(2, 1)) - 1L
  screen_no <- y <= 2007 & any_sex %in% 0
  if (y <= 2007) {
    count <- if (y <= 2003) s$SXQ200 else s$SXQ410
    count[count %in% c(77777, 99999)] <- NA_real_
    stopifnot(all(is.na(count) | (count == floor(count) & count >= 0 &
               count <= (if (y <= 2003) 9999 else 2000))),
              !any(screen_no & count > 0, na.rm = TRUE))
    behavior <- as.integer(count > 0)
    behavior[screen_no] <- 0L
  } else {
    behavior <- match(s$SXQ809, c(2, 1)) - 1L
    positive <- s$SXQ410 %in% 1:2000
    stopifnot(!any(positive & behavior %in% 0))
  }
  if (y <= 2005) {
    born <- d$DMDBORN
    valid <- 1:3
  } else if (y <= 2009) {
    born <- d$DMDBORN2
    valid <- c(1, 2, 4, 5)
  } else {
    born <- d$DMDBORN4
    valid <- 1:2
  }
  if (y <= 2001) stopifnot(all((d$WTMEC4YR > 0) == (d$WTMEC2YR > 0)))
  z <- data.frame(seqn = d$SEQN, year = y, strata = d$SDMVSTRA, psu = d$SDMVPSU,
      w2 = d$WTMEC2YR, w4 = if (y <= 2001) d$WTMEC4YR else NA_real_,
      eligible = d$RIAGENDR == 1 & d$RIDAGEYR %in% 20:59,
      age10 = (d$RIDAGEYR - 40) / 10, race = factor(d$RIDRETH1, levels = 1:5),
      educ = factor(d$DMDEDUC2, levels = 1:5),
      born_elsewhere = ifelse(born %in% valid, as.integer(born != 1), NA_integer_),
      circ = status, raw_id = raw_id, behavior = behavior, id = id, combined = as.integer(id > 1),
      gay = match(id, c(1, 2)) - 1L, bi = match(id, c(1, 3)) - 1L,
      screen_no = screen_no, ambiguous = screen_no & d$DMDMARTL %in% c(1:4, 6),
      any_sex = any_sex, income = d$INDFMPIR)
  # Preserve the variables for the ancillary analyses on the same records.
  sxitems <- c("SXQ809","SXQ803","SXQ853","SXQ800","SXQ806","SXD171","SXQ410",
               "SXQ550","SXQ836","SXQ841","SXQ627")
  for(n in sxitems) z[[n]] <- if(y>=2009) s[[n]] else NA_real_
  z$resyears <- if(y>=2009) d$DMDYRSUS else NA_real_
  z$lang <- if(y<2009) NA_real_ else if(y==2009) d$AIALANG else d$AIALANGA
  z[which(z$w2 > 0), ]
}

make_design <- function(records, start, end = 2015) {
  z <- subset(records, year >= start & year <= end)
  z$cycle <- factor(z$year)
  k <- nlevels(z$cycle)
  stopifnot(k == (end - start)/2 + 1, start != 1999 || end >= 2001)
  z$wt <- z$w2 / k
  if (start == 1999) {
    early <- z$year <= 2001
    z$wt[early] <- 2 * z$w4[early] / k
  }
  stopifnot(all(z$wt > 0), !anyNA(z[c("strata","psu")]))
  z$stratum <- interaction(z$cycle, z$strata, drop = TRUE)
  survey::svydesign(id = ~psu, strata = ~stratum, weights = ~wt, nest = TRUE, data = z)
}

cycle_flow <- function(d) {
  do.call(rbind, lapply(split(d, d$year), function(g) {
    x <- g[g$eligible, ]
    valid <- !is.na(x$circ)
    cc <- complete.cases(x[c("age10","race","educ","born_elsewhere")])
    b <- valid & !is.na(x$behavior)
    i <- valid & !is.na(x$id)
    never <- x$any_sex %in% 0
    data.frame(year = g$year[1], design_n = nrow(g), eligible = nrow(x),
        known_status = sum(valid), behavior_raw = sum(b), behavior_model = sum(b & cc),
        identity_raw = if (g$year[1] == 1999) NA else sum(i),
        identity_model = if (g$year[1] == 1999) NA else sum(i & cc),
        no_sex = sum(never), no_sex_known_status = sum(never & valid),
        any_sex = sum(x$any_sex %in% 1), any_sex_known_status = sum(x$any_sex %in% 1 & valid),
        screen_zeros_model = sum(b & cc & x$screen_no), ambiguous_model = sum(b & cc & x$ambiguous))
  }))
}

identity_flow <- function(d) {
  z <- subset(d, eligible & year >= 2001)
  do.call(rbind, lapply(split(z, z$year), function(x) {
    code <- x$raw_id
    counts <- c(heterosexual = sum(x$id %in% 1), gay = sum(x$id %in% 2),
      bisexual = sum(x$id %in% 3), something_else = sum(code %in% 4),
      unsure_5 = sum(code %in% 5), explicit_unknown_6 = sum(code %in% 6),
      refused_7 = sum(code %in% 7), unknown_9 = sum(code %in% 9), absent = sum(is.na(code)))
    stopifnot(sum(counts) == nrow(x))
    data.frame(year = x$year[1], eligible = nrow(x), as.list(counts))
  }))
}

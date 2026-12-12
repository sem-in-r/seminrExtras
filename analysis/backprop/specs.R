mobi_modes <- function(weights) constructs(
  composite("Image",        multi_items("IMAG", 1:5), weights = weights),
  composite("Expectation",  multi_items("CUEX", 1:3), weights = weights),
  composite("Quality",      multi_items("PERQ", 1:7), weights = weights),
  composite("Value",        multi_items("PERV", 1:2), weights = weights),
  composite("Satisfaction", multi_items("CUSA", 1:3), weights = weights),
  composite("Complaints",   single_item("CUSCO")),
  composite("Loyalty",      multi_items("CUSL", 1:3), weights = weights)
)

# PLS is estimated with Mode A (correlation) and Mode B (regression) weights
mobi_mms <- list(PLS_modeA = mobi_modes(mode_A),
                 PLS_modeB = mobi_modes(mode_B))

mobi_sm <- relationships(
  paths(from = "Image",        to = c("Expectation", "Satisfaction", "Loyalty")),
  paths(from = "Expectation",  to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality",      to = c("Value", "Satisfaction")),
  paths(from = "Value",        to = c("Satisfaction")),
  paths(from = "Satisfaction", to = c("Complaints", "Loyalty")),
  paths(from = "Complaints",   to = "Loyalty")
)
corp_rep_modes <- function(driver_weights, outcome_weights) constructs(
  composite("QUAL", multi_items("qual_", 1:8), weights = driver_weights),
  composite("PERF", multi_items("perf_", 1:5), weights = driver_weights),
  composite("CSOR", multi_items("csor_", 1:5), weights = driver_weights),
  composite("ATTR", multi_items("attr_", 1:3), weights = driver_weights),
  composite("COMP", multi_items("comp_", 1:3), weights = outcome_weights),
  composite("LIKE", multi_items("like_", 1:3), weights = outcome_weights),
  composite("CUSA", single_item("cusa")),
  composite("CUSL", multi_items("cusl_", 1:3), weights = outcome_weights)
)

corp_rep_mms <- list(PLS_published = corp_rep_modes(mode_B, mode_A),
                     PLS_modeA     = corp_rep_modes(mode_A, mode_A),
                     PLS_modeB     = corp_rep_modes(mode_B, mode_B))

corp_rep_sm <- relationships(
  paths(from = c("QUAL", "PERF", "CSOR", "ATTR"), to = c("COMP", "LIKE")),
  paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")),
  paths(from = c("CUSA"),         to = c("CUSL"))
)

# Missing values are coded -99 (11 values, all in cusa and cusl_1-3). They are
# mean-replaced once, up front, so that every method sees identical data.
corp_rep <- mean_replacement(replace(corp_rep_data, corp_rep_data == -99, NA))

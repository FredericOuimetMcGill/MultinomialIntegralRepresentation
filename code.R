## ============================================================
## Randomized numerical tests for the main theorem
##
## LHS = exact multinomial finite sum
## RHS = deterministic numerical integration of theorem's RHS
##
## Output saved automatically to:
##   path <- getwd()
##
## Output files:
##   - theorem_test_d2.csv
##   - theorem_test_d2.tex
##   - theorem_test_d3.csv
##   - theorem_test_d3.tex
##   - theorem_test_d4.csv
##   - theorem_test_d4.tex
##   - theorem_test_d5.csv
##   - theorem_test_d5.tex
##   - theorem_test_all_results.csv
##
## No HTML files are generated.
## No xlsx files are generated.
## No timestamp, random seed, or compilation date is inserted
## in the output filenames.
##
## LaTeX tables:
##   - no \scriptsize, \small, etc.
##   - no \resizebox
##   - no fixed-width p{...} columns
##   - captions define L and R
##   - captions state the number of randomized checks
##   - a note below each table says:
##       Errors larger than $10^{-6}$ are highlighted in bold.
##
## Parallelization:
##   - Windows-safe PSOCK cluster
##   - number of workers = detected number of available cores minus 1
##   - all relevant variables/functions are exported explicitly
##   - each randomized case receives its own deterministic seed
## ============================================================

global_start_time <- Sys.time()

## ============================================================
## Hyperparameters
## ============================================================

path <- getwd()

SEED <- 12345

D_VALUES <- c(2L, 3L, 4L, 5L)

## Same number of randomized checks for every dimension.
N_RANDOMIZED_CHECKS_PER_D <- 40L

N_CASES_BY_D <- setNames(
  rep(N_RANDOMIZED_CHECKS_PER_D, length(D_VALUES)),
  as.character(D_VALUES)
)

## Parallel controls.
USE_PARALLEL <- TRUE
USE_LOGICAL_CORES <- TRUE
RESERVE_CORES <- 2L
CLUSTER_TYPE <- "PSOCK"

## n is sampled uniformly from these integer ranges.
## Keep these moderate because the LHS is an exact multinomial sum.
N_RANGE_BY_D <- list(
  `2` = c(12L, 35L),
  `3` = c(12L, 35L),
  `4` = c(12L, 35L),
  `5` = c(12L, 35L)
)

## We sample p_full = (p_1,...,p_d,p_{d+1}) from Dirichlet(alpha,...,alpha),
## then use p = (p_1,...,p_d) in the theorem.
DIRICHLET_ALPHA_P <- 2.0

## Reject p_full if any component is too close to zero.
## This avoids badly conditioned numerical integration cases.
MIN_P_FULL_COMPONENT <- 0.03
MAX_P_RETRIES <- 10000L

## k_i are sampled randomly subject to k_i >= K_MIN and sum(k) <= n - 1.
## The theorem version being tested assumes k_i >= 2.
K_MIN <- 2L
DIRICHLET_ALPHA_K <- 1.0

## Cubature settings for the RHS integral.
CUBATURE_TOL_BY_D <- c(
  `2` = 1e-7,
  `3` = 1e-7,
  `4` = 1e-7,
  `5` = 1e-7
)

MAX_EVAL_BY_D <- c(
  `2` = 1000000L,
  `3` = 2000000L,
  `4` = 4000000L,
  `5` = 4000000L
)

## Thresholds for bolding errors in the LaTeX tables.
ABS_ERROR_BOLD_THRESHOLD <- 1e-6
REL_ERROR_BOLD_THRESHOLD <- 1e-6

## A looser diagnostic comparing the observed difference to the integration error estimate.
INTEGRATION_ERROR_MULTIPLIER <- 50

## Optional pointwise check:
## Compares theorem integrand to the original Dirichlet-type integrand at random points.
DO_POINTWISE_INTEGRAND_CHECK <- TRUE
N_POINTWISE_CHECKS <- 10L

## Safety guard for exact LHS enumeration.
## The number of multinomial states is choose(n+d,d).
MAX_LHS_STATE_COUNT <- 5e6

## Output controls.
WRITE_CSV <- TRUE
WRITE_LATEX <- TRUE

## Automatically install missing packages?
AUTO_INSTALL_PACKAGES <- FALSE

## LaTeX table controls.
LATEX_P_DIGITS <- 3L
LATEX_ERROR_DIGITS <- 3L

## Fixed output prefix.
## This intentionally has no date, time, random seed, or run ID.
OUTPUT_PREFIX <- file.path(path, "theorem_test")

## ============================================================
## Package setup
## ============================================================

maybe_install_package <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (AUTO_INSTALL_PACKAGES) {
      install.packages(pkg)
    }
  }
  
  requireNamespace(pkg, quietly = TRUE)
}

if (any(D_VALUES >= 2L) && !maybe_install_package("cubature")) {
  stop(
    "Package 'cubature' is required. Install it with:\n",
    "install.packages('cubature')"
  )
}

set.seed(SEED)

## ============================================================
## Basic helpers
## ============================================================

detect_available_cores <- function(logical = TRUE) {
  n_cores <- parallel::detectCores(logical = logical)
  
  if (is.na(n_cores) || n_cores < 1L) {
    return(1L)
  }
  
  as.integer(n_cores)
}

make_case_seeds <- function(d, n_cases) {
  as.integer(SEED + 100000L * as.integer(d) + seq_len(n_cases))
}

rdirichlet1 <- function(alpha) {
  z <- rgamma(length(alpha), shape = alpha, rate = 1)
  z / sum(z)
}

vector_to_string <- function(x, digits = 6) {
  paste0("(", paste(formatC(x, format = "f", digits = digits), collapse = ", "), ")")
}

quadform <- function(x, A) {
  drop(crossprod(x, A %*% x))
}

stirling_lambda <- function(m) {
  lgamma(m + 1) - (0.5 * log(2 * pi * m) + m * log(m) - m)
}

log_add_exp <- function(a, b) {
  if (!is.finite(a)) return(b)
  if (!is.finite(b)) return(a)
  
  m <- max(a, b)
  m + log(exp(a - m) + exp(b - m))
}

check_inputs <- function(n, p, k) {
  d <- length(p)
  
  if (length(n) != 1 || !is.finite(n) || n != floor(n) || n <= 0) {
    stop("n must be a positive integer.")
  }
  
  if (length(k) != d) {
    stop("k must have the same length as p.")
  }
  
  if (any(!is.finite(p)) || any(p <= 0) || sum(p) >= 1) {
    stop("p must have positive entries and sum(p) < 1.")
  }
  
  if (any(!is.finite(k)) || any(k != floor(k))) {
    stop("k must contain integers.")
  }
  
  if (any(k < 2) || sum(k) > n - 1) {
    stop("The theorem assumes k_i >= 2 and sum(k) <= n - 1.")
  }
  
  if (n - d <= 0) {
    stop("Need N = n - d > 0.")
  }
  
  invisible(NULL)
}

## ============================================================
## Random case generation
## ============================================================

sample_p <- function(d) {
  alpha <- rep(DIRICHLET_ALPHA_P, d + 1L)
  
  for (attempt in seq_len(MAX_P_RETRIES)) {
    p_full <- rdirichlet1(alpha)
    
    if (min(p_full) >= MIN_P_FULL_COMPONENT) {
      return(p_full[seq_len(d)])
    }
  }
  
  stop("Failed to generate a p vector satisfying MIN_P_FULL_COMPONENT.")
}

sample_k <- function(n, d) {
  slack <- n - 1L - K_MIN * d
  
  if (slack < 0) {
    stop("n is too small to generate k with k_i >= K_MIN and sum(k) <= n - 1.")
  }
  
  probs <- rdirichlet1(rep(DIRICHLET_ALPHA_K, d + 1L))
  extras <- as.vector(rmultinom(1, size = slack, prob = probs))
  
  as.integer(rep(K_MIN, d) + extras[seq_len(d)])
}

sample_case_inputs <- function(d) {
  n_range <- N_RANGE_BY_D[[as.character(d)]]
  
  n_min_required <- K_MIN * d + 1L
  n_low <- max(as.integer(n_range[1]), n_min_required)
  n_high <- as.integer(n_range[2])
  
  if (n_high < n_low) {
    stop("N_RANGE_BY_D is too small for d = ", d, ".")
  }
  
  n <- sample(seq.int(n_low, n_high), size = 1L)
  p <- sample_p(d)
  k <- sample_k(n, d)
  
  list(n = n, p = p, k = k)
}

## ============================================================
## Constants from the theorem
## ============================================================

theorem_constants <- function(n, p, k) {
  check_inputs(n, p, k)
  
  d <- length(p)
  p_ext <- c(p, 1 - sum(p))
  
  N <- n - d
  J <- c(k - 1, n - sum(k))
  
  Sinv <- matrix(0, d, d)
  diag(Sinv) <- 1 / p
  Sinv <- Sinv + matrix(1 / p_ext[d + 1L], d, d)
  
  detSigma <- prod(p_ext)
  
  eps <- J / (N * p_ext) - 1
  tilde_eps <- J[seq_len(d)] / N - p
  
  Lambda_N <- stirling_lambda(N) - sum(stirling_lambda(J))
  
  gamma_tilde <- sum((J / N) * log(J / (N * p_ext))) -
    0.5 * quadform(tilde_eps, Sinv)
  
  Delta_N <- (lgamma(N + d + 1) - lgamma(N + 1) - d * log(N)) +
    Lambda_N -
    0.5 * sum(log1p(eps)) -
    N * gamma_tilde
  
  list(
    n = n,
    d = d,
    p = p,
    p_ext = p_ext,
    k = k,
    N = N,
    J = J,
    eps = eps,
    tilde_eps = tilde_eps,
    Sinv = Sinv,
    detSigma = detSigma,
    Delta_N = Delta_N
  )
}

## ============================================================
## LHS: exact multinomial finite sum
## ============================================================

lhs_multinomial_cum_survival <- function(n, p, k) {
  check_inputs(n, p, k)
  
  d <- length(p)
  p_ext <- c(p, 1 - sum(p))
  K <- cumsum(k)
  
  log_total <- -Inf
  log_n_fact <- lgamma(n + 1)
  
  recurse <- function(i, remaining, x) {
    if (i > d) {
      counts <- c(x, remaining)
      
      if (all(cumsum(counts[seq_len(d)]) >= K)) {
        lp <- log_n_fact -
          sum(lgamma(counts + 1)) +
          sum(counts * log(p_ext))
        
        log_total <<- log_add_exp(log_total, lp)
      }
      
      return(invisible(NULL))
    }
    
    for (xi in 0:remaining) {
      recurse(i + 1L, remaining - xi, c(x, xi))
    }
  }
  
  recurse(1L, n, numeric(0))
  
  if (!is.finite(log_total)) {
    return(0)
  }
  
  exp(log_total)
}

## ============================================================
## RHS: theorem's deterministic numerical integral
## ============================================================

gamma_star <- function(s, cnst) {
  s_ext <- c(s, 1 - sum(s))
  
  if (any(s_ext <= 0)) {
    return(-Inf)
  }
  
  centered <- s - cnst$p
  
  term1 <- sum((cnst$J / cnst$N) * log(s_ext / cnst$p_ext))
  
  brace <- drop(crossprod(cnst$tilde_eps, cnst$Sinv %*% centered)) -
    0.5 * quadform(centered, cnst$Sinv)
  
  term1 - brace
}

log_phi_sigma <- function(y, cnst) {
  -0.5 * quadform(y, cnst$Sinv) -
    0.5 * (cnst$d * log(2 * pi) + log(cnst$detSigma))
}

log_theorem_integrand_s <- function(s, cnst) {
  s_ext <- c(s, 1 - sum(s))
  
  if (any(s_ext <= 0)) {
    return(-Inf)
  }
  
  y <- sqrt(cnst$N) * (cnst$p - s + cnst$tilde_eps)
  
  cnst$Delta_N +
    cnst$N * gamma_star(s, cnst) +
    (cnst$d / 2) * log(cnst$N) +
    log_phi_sigma(y, cnst)
}

## Original Dirichlet-type integrand before the theorem's rewriting.
log_dirichlet_integrand_s <- function(s, cnst) {
  s_ext <- c(s, 1 - sum(s))
  
  if (any(s_ext <= 0)) {
    return(-Inf)
  }
  
  lgamma(cnst$N + cnst$d + 1) -
    sum(lgamma(cnst$J + 1)) +
    sum(cnst$J * log(s_ext))
}

## Map u in [0,1]^d to the theorem's region R_d.
## This uses cumulative coordinates q_i = s_1 + ... + s_i.
map_unit_cube_to_R <- function(u, cnst) {
  d <- cnst$d
  Pcum <- cumsum(cnst$p)
  
  s <- numeric(d)
  q_prev <- 0
  jac <- 1
  
  for (i in seq_len(d)) {
    width <- Pcum[i] - q_prev
    q_i <- q_prev + u[i] * width
    
    s[i] <- q_i - q_prev
    jac <- jac * width
    
    q_prev <- q_i
  }
  
  list(s = s, jac = jac)
}

rhs_integrand_unit_cube <- function(u, cnst) {
  mapped <- map_unit_cube_to_R(u, cnst)
  
  if (!is.finite(mapped$jac) || mapped$jac <= 0) {
    return(0)
  }
  
  logval <- log_theorem_integrand_s(mapped$s, cnst) + log(mapped$jac)
  
  if (!is.finite(logval)) {
    return(0)
  }
  
  exp(logval)
}

rhs_theorem_integral_from_constants <- function(cnst, tol, maxEval) {
  d <- cnst$d
  
  if (d == 1L) {
    f <- function(u) {
      vapply(
        u,
        function(ui) rhs_integrand_unit_cube(c(ui), cnst),
        numeric(1)
      )
    }
    
    out <- integrate(
      f,
      lower = 0,
      upper = 1,
      rel.tol = tol,
      abs.tol = tol,
      subdivisions = 1000L
    )
    
    return(list(
      value = out$value,
      error = out$abs.error
    ))
  }
  
  out <- cubature::adaptIntegrate(
    f = function(u) rhs_integrand_unit_cube(u, cnst),
    lowerLimit = rep(0, d),
    upperLimit = rep(1, d),
    tol = tol,
    maxEval = as.integer(maxEval),
    fDim = 1
  )
  
  list(
    value = as.numeric(out$integral),
    error = as.numeric(out$error)
  )
}

## ============================================================
## Optional pointwise integrand diagnostic
## ============================================================

pointwise_integrand_check_from_constants <- function(cnst, M) {
  if (!DO_POINTWISE_INTEGRAND_CHECK || M <= 0) {
    return(list(max_abs = NA_real_, mean_abs = NA_real_))
  }
  
  diffs <- numeric(M)
  
  for (m in seq_len(M)) {
    u <- runif(cnst$d)
    s <- map_unit_cube_to_R(u, cnst)$s
    
    diffs[m] <- log_theorem_integrand_s(s, cnst) -
      log_dirichlet_integrand_s(s, cnst)
  }
  
  list(
    max_abs = max(abs(diffs)),
    mean_abs = mean(abs(diffs))
  )
}

## ============================================================
## One randomized test case
## ============================================================

test_one_case <- function(d, case_id, case_seed = NULL) {
  if (!is.null(case_seed) && !is.na(case_seed)) {
    set.seed(as.integer(case_seed))
  }
  
  case_seed_out <- if (is.null(case_seed) || is.na(case_seed)) {
    NA_integer_
  } else {
    as.integer(case_seed)
  }
  
  case_start <- Sys.time()
  
  lhs <- NA_real_
  rhs_value <- NA_real_
  rhs_error <- NA_real_
  signed_error <- NA_real_
  abs_error <- NA_real_
  rel_error_lhs <- NA_real_
  rel_error_symmetric <- NA_real_
  pointwise_max_abs <- NA_real_
  pointwise_mean_abs <- NA_real_
  
  pass_abs_threshold <- NA
  pass_rel_threshold <- NA
  pass_strict_thresholds <- NA
  pass_vs_integration_error <- NA
  
  status <- "ok"
  error_message <- ""
  
  inputs <- NULL
  n <- NA_integer_
  p <- rep(NA_real_, d)
  k <- rep(NA_integer_, d)
  p_ext <- rep(NA_real_, d + 1L)
  cnst <- NULL
  lhs_state_count <- NA_real_
  
  tryCatch(
    {
      inputs <- sample_case_inputs(d)
      
      n <- inputs$n
      p <- inputs$p
      k <- inputs$k
      
      p_ext <- c(p, 1 - sum(p))
      
      cnst <- theorem_constants(n, p, k)
      
      lhs_state_count <- choose(n + d, d)
      
      if (lhs_state_count > MAX_LHS_STATE_COUNT) {
        stop(
          "Skipping exact LHS because choose(n+d,d) = ",
          lhs_state_count,
          " exceeds MAX_LHS_STATE_COUNT = ",
          MAX_LHS_STATE_COUNT,
          "."
        )
      }
      
      tol <- CUBATURE_TOL_BY_D[[as.character(d)]]
      maxEval <- MAX_EVAL_BY_D[[as.character(d)]]
      
      lhs <- lhs_multinomial_cum_survival(n, p, k)
      
      rhs <- rhs_theorem_integral_from_constants(
        cnst = cnst,
        tol = tol,
        maxEval = maxEval
      )
      
      rhs_value <- rhs$value
      rhs_error <- rhs$error
      
      signed_error <- rhs_value - lhs
      abs_error <- abs(signed_error)
      
      rel_error_lhs <- abs_error / max(abs(lhs), .Machine$double.eps)
      
      rel_error_symmetric <- 2 * abs_error /
        max(abs(lhs) + abs(rhs_value), .Machine$double.eps)
      
      pointwise <- pointwise_integrand_check_from_constants(
        cnst = cnst,
        M = N_POINTWISE_CHECKS
      )
      
      pointwise_max_abs <- pointwise$max_abs
      pointwise_mean_abs <- pointwise$mean_abs
      
      pass_abs_threshold <- abs_error <= ABS_ERROR_BOLD_THRESHOLD
      pass_rel_threshold <- rel_error_symmetric <= REL_ERROR_BOLD_THRESHOLD
      
      pass_strict_thresholds <- pass_abs_threshold && pass_rel_threshold
      
      pass_vs_integration_error <- abs_error <=
        INTEGRATION_ERROR_MULTIPLIER * (rhs_error + tol)
    },
    error = function(e) {
      status <<- "error"
      error_message <<- conditionMessage(e)
    }
  )
  
  case_end <- Sys.time()
  case_runtime_seconds <- as.numeric(difftime(case_end, case_start, units = "secs"))
  
  if (is.null(cnst)) {
    N_minus_d <- NA_integer_
    J_vec <- rep(NA_integer_, d + 1L)
  } else {
    N_minus_d <- cnst$N
    J_vec <- c(k - 1L, n - sum(k))
  }
  
  p_cols <- as.data.frame(
    as.list(setNames(p, paste0("p", seq_len(d)))),
    check.names = FALSE
  )
  
  k_cols <- as.data.frame(
    as.list(setNames(k, paste0("k", seq_len(d)))),
    check.names = FALSE
  )
  
  J_cols <- as.data.frame(
    as.list(setNames(J_vec, c(paste0("J", seq_len(d)), "J_extra"))),
    check.names = FALSE
  )
  
  out <- data.frame(
    case_id = case_id,
    case_seed = case_seed_out,
    d = d,
    n = n,
    N_minus_d = N_minus_d,
    p_vec = vector_to_string(p),
    p_full_vec = vector_to_string(p_ext),
    p_extra = p_ext[d + 1L],
    k_vec = vector_to_string(k, digits = 0),
    lhs_state_count = lhs_state_count,
    stringsAsFactors = FALSE
  )
  
  out <- cbind(out, p_cols, k_cols, J_cols)
  
  metrics <- data.frame(
    lhs_exact_multinomial = lhs,
    rhs_theorem_integral = rhs_value,
    signed_error_rhs_minus_lhs = signed_error,
    abs_error = abs_error,
    rel_error_lhs = rel_error_lhs,
    rel_error_symmetric = rel_error_symmetric,
    integration_error_estimate = rhs_error,
    pass_abs_threshold = pass_abs_threshold,
    pass_rel_threshold = pass_rel_threshold,
    pass_strict_thresholds = pass_strict_thresholds,
    pass_vs_integration_error = pass_vs_integration_error,
    pointwise_max_abs_log_integrand_diff = pointwise_max_abs,
    pointwise_mean_abs_log_integrand_diff = pointwise_mean_abs,
    cubature_tol = CUBATURE_TOL_BY_D[[as.character(d)]],
    cubature_maxEval = MAX_EVAL_BY_D[[as.character(d)]],
    case_runtime_seconds = case_runtime_seconds,
    status = status,
    error_message = error_message,
    stringsAsFactors = FALSE
  )
  
  cbind(out, metrics)
}

## ============================================================
## LaTeX output with normal-size tables and no column-width restrictions
## ============================================================

latex_vector <- function(x, digits = 3L, integer = FALSE) {
  if (integer) {
    vals <- as.character(as.integer(round(x)))
  } else {
    vals <- formatC(x, format = "f", digits = digits)
  }
  
  paste0("(", paste(vals, collapse = ", "), ")")
}

format_latex_error_cell <- function(x, threshold) {
  if (is.na(x) || !is.finite(x)) {
    return("--")
  }
  
  txt <- formatC(x, format = "e", digits = LATEX_ERROR_DIGITS)
  
  if (abs(x) > threshold) {
    txt <- paste0("\\textbf{", txt, "}")
  }
  
  txt
}

write_latex_table <- function(df, d, file) {
  p_cols <- paste0("p", seq_len(d))
  k_cols <- paste0("k", seq_len(d))
  
  rows <- character(nrow(df))
  
  for (i in seq_len(nrow(df))) {
    p_full_i <- c(
      as.numeric(unlist(df[i, p_cols], use.names = FALSE)),
      as.numeric(df$p_extra[i])
    )
    
    k_i <- as.numeric(unlist(df[i, k_cols], use.names = FALSE))
    
    abs_txt <- format_latex_error_cell(
      df$abs_error[i],
      threshold = ABS_ERROR_BOLD_THRESHOLD
    )
    
    rel_txt <- format_latex_error_cell(
      df$rel_error_symmetric[i],
      threshold = REL_ERROR_BOLD_THRESHOLD
    )
    
    rows[i] <- paste0(
      as.integer(df$case_id[i]), " & ",
      as.integer(df$n[i]), " & ",
      "$", latex_vector(p_full_i, digits = LATEX_P_DIGITS), "$ & ",
      "$", latex_vector(k_i, integer = TRUE), "$ & ",
      abs_txt, " & ",
      rel_txt, " \\\\"
    )
  }
  
  n_checks <- nrow(df)
  
  caption <- paste0(
    "Results from ", n_checks,
    " randomized checks of the main theorem for $d=", d, "$. ",
    "Here $L$ denotes the left side and $R$ denotes the right side of the ",
    "equation in Theorem~\\ref{thm:normal.integral.representation}, and the relative error is ",
    "$2|R-L|/(|R|+|L|)$."
  )
  
  label <- paste0("tab:theorem-checks-d", d)
  
  latex <- c(
    "% Automatically generated by the R theorem-checking script.",
    "% This file is intended to be included in your main LaTeX file.",
    "",
    "\\begin{table}[H]",
    "\\centering",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{", label, "}"),
    "\\vspace{2em}",
    "\\begin{tabular}{r r l l r r}",
    "\\hline",
    "Case & $n$ & $\\bb{p}^+$ & $\\bb{k}$ & Abs. error & Rel. error \\\\",
    "\\hline",
    rows,
    "\\hline",
    "\\end{tabular}",
    "\\par\\vspace{0.5em}",
    "Errors larger than $10^{-6}$ are highlighted in bold.",
    "\\end{table}",
    ""
  )
  
  writeLines(latex, con = file)
}

## ============================================================
## Combine data frames with different columns
## ============================================================

rbind_fill <- function(dfs) {
  all_names <- unique(unlist(lapply(dfs, names), use.names = FALSE))
  
  fixed <- lapply(dfs, function(df) {
    missing <- setdiff(all_names, names(df))
    
    for (nm in missing) {
      df[[nm]] <- NA
    }
    
    df[all_names]
  })
  
  do.call(rbind, fixed)
}

## ============================================================
## Objects to export to Windows PSOCK workers
## ============================================================

PARALLEL_EXPORTS <- c(
  "SEED",
  "N_RANGE_BY_D",
  "DIRICHLET_ALPHA_P",
  "MIN_P_FULL_COMPONENT",
  "MAX_P_RETRIES",
  "K_MIN",
  "DIRICHLET_ALPHA_K",
  "CUBATURE_TOL_BY_D",
  "MAX_EVAL_BY_D",
  "ABS_ERROR_BOLD_THRESHOLD",
  "REL_ERROR_BOLD_THRESHOLD",
  "INTEGRATION_ERROR_MULTIPLIER",
  "DO_POINTWISE_INTEGRAND_CHECK",
  "N_POINTWISE_CHECKS",
  "MAX_LHS_STATE_COUNT",
  "rdirichlet1",
  "vector_to_string",
  "quadform",
  "stirling_lambda",
  "log_add_exp",
  "check_inputs",
  "sample_p",
  "sample_k",
  "sample_case_inputs",
  "theorem_constants",
  "lhs_multinomial_cum_survival",
  "gamma_star",
  "log_phi_sigma",
  "log_theorem_integrand_s",
  "log_dirichlet_integrand_s",
  "map_unit_cube_to_R",
  "rhs_integrand_unit_cube",
  "rhs_theorem_integral_from_constants",
  "pointwise_integrand_check_from_constants",
  "test_one_case"
)

## ============================================================
## Main run
## ============================================================

run_all_tests <- function() {
  cl <- NULL
  
  on.exit({
    if (!is.null(cl)) {
      try(parallel::stopCluster(cl), silent = TRUE)
    }
  }, add = TRUE)
  
  n_available_cores <- detect_available_cores(logical = USE_LOGICAL_CORES)
  
  n_workers <- if (USE_PARALLEL) {
    max(1L, n_available_cores - as.integer(RESERVE_CORES))
  } else {
    1L
  }
  
  use_cluster <- USE_PARALLEL && n_workers > 1L
  
  cat("Starting theorem tests at:", format(global_start_time), "\n")
  cat("Saving output to:", path, "\n")
  cat("Output filenames are fixed and will be overwritten if they already exist.\n")
  cat("Detected cores:", n_available_cores, "\n")
  cat("Reserved cores:", RESERVE_CORES, "\n")
  
  if (use_cluster) {
    cat("Using parallel PSOCK cluster with", n_workers, "workers.\n\n")
    
    cl <- parallel::makeCluster(n_workers, type = CLUSTER_TYPE)
    
    parallel::clusterEvalQ(cl, {
      if (!requireNamespace("cubature", quietly = TRUE)) {
        stop("Package 'cubature' is required on each worker.")
      }
      NULL
    })
    
    export_env <- parent.env(environment())
    
    parallel::clusterExport(
      cl = cl,
      varlist = PARALLEL_EXPORTS,
      envir = export_env
    )
  } else {
    cat("Running sequentially because fewer than 2 workers are available.\n\n")
  }
  
  results_by_d <- list()
  written_files <- character(0)
  
  for (d in D_VALUES) {
    d_name <- as.character(d)
    n_cases <- as.integer(N_CASES_BY_D[[d_name]])
    
    cat("Running d =", d, "with", n_cases, "cases...\n")
    
    case_seeds <- make_case_seeds(d = d, n_cases = n_cases)
    
    if (use_cluster) {
      rows <- parallel::parLapplyLB(
        cl = cl,
        X = seq_len(n_cases),
        fun = function(case_id, d, case_seeds) {
          test_one_case(
            d = d,
            case_id = case_id,
            case_seed = case_seeds[case_id]
          )
        },
        d = d,
        case_seeds = case_seeds
      )
    } else {
      rows <- vector("list", n_cases)
      
      for (case_id in seq_len(n_cases)) {
        cat("  case", case_id, "of", n_cases, "\n")
        
        rows[[case_id]] <- test_one_case(
          d = d,
          case_id = case_id,
          case_seed = case_seeds[case_id]
        )
      }
    }
    
    df_d <- do.call(rbind, rows)
    results_by_d[[d_name]] <- df_d
    
    if (WRITE_CSV) {
      csv_file <- paste0(OUTPUT_PREFIX, "_d", d, ".csv")
      write.csv(df_d, csv_file, row.names = FALSE)
      written_files <- c(written_files, csv_file)
    }
    
    if (WRITE_LATEX) {
      latex_file <- paste0(OUTPUT_PREFIX, "_d", d, ".tex")
      write_latex_table(
        df = df_d,
        d = d,
        file = latex_file
      )
      written_files <- c(written_files, latex_file)
    }
    
    cat("Finished d =", d, "\n\n")
  }
  
  all_results <- rbind_fill(results_by_d)
  
  if (WRITE_CSV) {
    all_csv_file <- paste0(OUTPUT_PREFIX, "_all_results.csv")
    write.csv(all_results, all_csv_file, row.names = FALSE)
    written_files <- c(written_files, all_csv_file)
  }
  
  if (!is.null(cl)) {
    parallel::stopCluster(cl)
    cl <- NULL
    cat("Parallel cluster stopped.\n")
  }
  
  global_end_time <- Sys.time()
  total_runtime_seconds <- as.numeric(difftime(global_end_time, global_start_time, units = "secs"))
  
  cat("\nFinished theorem tests at:", format(global_end_time), "\n")
  cat("Total runtime in seconds:", total_runtime_seconds, "\n\n")
  
  cat("Files written:\n")
  for (f in written_files) {
    cat("  ", f, "\n")
  }
  
  invisible(results_by_d)
}

run_all_tests()
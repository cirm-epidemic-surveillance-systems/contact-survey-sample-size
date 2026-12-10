# Precision of the residual heterogeneity sigma against survey sample size
# (France / French Connection data only).
#
# sigma is estimated with exactly the paper's two-stage method, by calling
# fc_final_size_pipeline() unchanged and keeping its $sigma (stage 1: conmat age
# model; stage 2: Poisson GLMM with a participant random effect, see Methods).
#
# Each replicate:
#   1. re-imputes contact ages (fresh call to process_fc_data_conmat()),
#   2. draws n participants with replacement from the N = 1755 participants,
#      giving each draw a fresh part_id (as resample_participants() does, but
#      with n <= N rather than n = N),
#   3. keeps all of each drawn participant's study days (2, or 4 for the 278
#      who took part in both waves),
#   4. runs the pipeline and records sigma.
# At n = N this is the paper's own participant bootstrap.
#
# Usage: Rscript R/sigma_sample_size_bootstrap.R [reps_per_cell]
# Replicates are saved to data/sigma_sample_size.rds (gitignored, like
# data/boot_analysis_3.rds); delete it to re-run. The figure script reads it.

suppressMessages({
  source("R/packages.R")
  source("R/functions.R")
})

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 100L
out_file <- "data/sigma_sample_size.rds"

# fixed configuration, identical to bootstrap_analysis_3.R / the paper
beta <- 0.1
alpha <- 10
epsilon <- 1
n_activity_bins <- 20
max_age <- 90

fc_population <- age_population(
  data = socialmixr::wpp_age(),
  location_col = country,
  location = c("France"),
  age_col = lower.age.limit,
  year_col = year,
  year = 2010
)

load_fc_participant_data <- function() {
  process_fc_data_conmat() |>
    rename(age_from = part_age, age_to = cont_age) |>
    mutate(setting = "all", part_id = as.character(part_id))
}

canonical_ids <- unique(load_fc_participant_data()$part_id)
N <- length(canonical_ids)

sample_sizes <- c(100, 200, 300, 400, 600, 800, 1000, 1250, 1500, N)
designs <- "all_days"

# draw n participants with replacement, each draw getting a fresh id
resample_n <- function(contact_data, n, design) {
  key <- tibble(new_id = paste0("s", seq_len(n)),
                part_id = sample(canonical_ids, n, replace = TRUE))
  d <- key |>
    left_join(contact_data, by = "part_id", relationship = "many-to-many") |>
    mutate(part_id = new_id) |>
    select(-new_id)
  d
}

one_rep <- function(n, design) {
  d <- resample_n(load_fc_participant_data(), n, design)
  n_days <- nrow(distinct(d, part_id, wave, studyDay))
  warns <- character()
  sigma <- tryCatch(
    withCallingHandlers(
      fc_final_size_pipeline(d, population = fc_population, beta = beta,
                             alpha = alpha, epsilon = epsilon,
                             n_activity_bins = n_activity_bins,
                             max_age = max_age)$sigma,
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NA_real_
  )
  tibble(n = n, design = design, sigma = sigma, participant_days = n_days,
         warning = paste(unique(warns), collapse = " | "))
}

runs <- expand_grid(rep = seq_len(reps), n = sample_sizes, design = designs)

if (supportsMulticore()) {
  plan(multicore, workers = parallel::detectCores() - 1)
} else {
  plan(multisession, workers = parallel::detectCores() - 1)
}

set.seed(2026-12-08)
message(sprintf("%d replicates (%d per cell) on %d workers", nrow(runs), reps,
                nbrOfWorkers()))
t0 <- Sys.time()
replicates <- future_map2_dfr(runs$n, runs$design, one_rep,
                              .options = furrr_options(seed = TRUE, scheduling = 4),
                              .progress = FALSE)
plan(sequential)
message(sprintf("done in %.1f min; %d failed",
                as.numeric(difftime(Sys.time(), t0, units = "mins")),
                sum(is.na(replicates$sigma))))

dir.create("data", showWarnings = FALSE)
saveRDS(list(replicates = replicates, N = N, reps = reps,
             config = list(beta = beta, alpha = alpha, epsilon = epsilon,
                           n_activity_bins = n_activity_bins,
                           max_age = max_age, seed = "2026-12-08",
                           conmat_sha = packageDescription("conmat")$RemoteSha)),
        out_file)
message("saved ", out_file)

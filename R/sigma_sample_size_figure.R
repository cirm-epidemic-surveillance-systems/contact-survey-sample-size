# Figure: precision of sigma against survey sample size (France).
# Reads the replicates written by R/sigma_sample_size_bootstrap.R.
#
# Usage: Rscript R/sigma_sample_size_figure.R [replicates.rds]
# Writes figures/sigma_sample_size.{tif,png} (PLOS: TIFF, Arial, <= 7.5 in wide)
# and figures/sigma_sample_size_summary.csv.

suppressMessages({
  library(tidyverse)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
in_file <- if (length(args) >= 1) args[1] else "data/sigma_sample_size.rds"
out_stem <- "figures/sigma_sample_size"

boot <- readRDS(in_file)
reps <- boot$replicates |> filter(design == "all_days")
N <- boot$N

summary_tbl <- reps |>
  group_by(n) |>
  summarise(
    reps = n(),
    failed = sum(is.na(sigma)),
    not_converged = sum(grepl("converge", warning)),
    mean = mean(sigma, na.rm = TRUE),
    median = median(sigma, na.rm = TRUE),
    sd = sd(sigma, na.rm = TRUE),
    lower95 = quantile(sigma, 0.025, na.rm = TRUE),
    upper95 = quantile(sigma, 0.975, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    width95 = upper95 - lower95,
    # 1/sqrt(n) reference, anchored at the full sample size
    sd_reference = sd[n == N] * sqrt(N / n)
  )

dir.create(dirname(out_stem), showWarnings = FALSE)
write_csv(summary_tbl, paste0(out_stem, "_summary.csv"))
print(summary_tbl, width = Inf)

ink <- "#1F2328"
muted <- "#6E7781"
accent <- "#2A6FDB"
n_breaks <- c(100, 200, 400, 800, N)

theme_set(
  theme_classic(base_size = 9, base_family = "Arial") +
    theme(
      axis.line = element_line(colour = muted, linewidth = 0.3),
      axis.ticks = element_line(colour = muted, linewidth = 0.3),
      axis.text = element_text(colour = ink),
      plot.tag = element_text(face = "bold", size = 10),
      panel.grid.major.y = element_line(colour = "#E6E8EB", linewidth = 0.3)
    )
)

p_est <- ggplot(reps, aes(n, sigma)) +
  geom_hline(yintercept = summary_tbl$median[summary_tbl$n == N],
             colour = muted, linetype = "dashed", linewidth = 0.3) +
  geom_point(position = position_jitter(width = 0.025, height = 0, seed = 1),
             colour = muted, alpha = 0.25, size = 0.5, stroke = 0) +
  geom_linerange(data = summary_tbl,
                 aes(x = n, ymin = lower95, ymax = upper95),
                 inherit.aes = FALSE, colour = accent, linewidth = 0.7) +
  geom_point(data = summary_tbl, aes(n, median), colour = accent, size = 1.6) +
  scale_x_log10(breaks = n_breaks) +
  labs(x = "Participants sampled (n)",
       y = expression("Estimated " * sigma), tag = "A")

p_sd <- ggplot(summary_tbl, aes(n, sd)) +
  geom_line(aes(y = sd_reference), colour = muted, linetype = "dashed",
            linewidth = 0.4) +
  geom_line(colour = accent, linewidth = 0.5) +
  geom_point(colour = accent, size = 1.6) +
  annotate("text", x = 112, y = summary_tbl$sd_reference[1] * 1.04,
           label = "1/sqrt(n)", parse = TRUE, family = "Arial",
           size = 2.6, colour = muted, hjust = 0, vjust = 0) +
  scale_x_log10(breaks = n_breaks) +
  scale_y_log10() +
  labs(x = "Participants sampled (n)",
       y = expression("Bootstrap SD of " * sigma), tag = "B")

fig <- p_est + p_sd

ggsave(paste0(out_stem, ".tif"), fig, device = ragg::agg_tiff,
       width = 7.5, height = 3.2, units = "in", dpi = 300,
       compression = "lzw", bg = "white")
ggsave(paste0(out_stem, ".png"), fig, device = ragg::agg_png,
       width = 7.5, height = 3.2, units = "in", dpi = 300, bg = "white")
message("saved ", out_stem, ".tif/.png")

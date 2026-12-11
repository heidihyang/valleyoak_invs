# load libraries
pacman::p_load(
  tidyverse,   # dplyr, tidyr, ggplot2, readr all in one
  dplyr,       # explicitly for any dplyr:: calls
  ggplot2      # for the MDS plots
)
args <- commandArgs(trailingOnly = TRUE)
rds_file <- "chr1_1000.rds"
min_cor <- 0.8
# extract chromosome number from filename
# e.g. "qlob_10x_snps_chr7.bcflostruct.win100.windows.rds" -> "7"
chr <- gsub(".*chr(\\d+)\\.bcf.*", "\\1", basename(rds_file))
chr <- "1"
# collect outlier coordinate info 
outlier_coordinate_df <- data.frame(
  chr = character(),
  mds = numeric(),
  start_coord = numeric(),
  end_coord = numeric(),
  length = numeric(),
  stringsAsFactors = FALSE
)
# define necessary functions
find_sequential_runs <- function(df) {
  ranges <- list()
  range_count <- 1
  start_index <- 1
  
  for (i in 2:nrow(df)) {
    if (df$n[i] - df$n[i-1] > 10) {
      ranges[[range_count]] <- df[start_index:(i-1), ]
      range_count <- range_count + 1
      start_index <- i
    }
  }
  ranges[[range_count]] <- df[start_index:nrow(df), ]
  return(ranges)
}
win.regions <- readRDS(rds_file)
mds_outlier_tibble <- tibble(
  mds = colnames(win.regions)[5:14],
  outlier_df = vector("list", 10),
  outlier_windows = vector("list", 10)
)

# this will check distribution of window size (in bp)
win.regions |>
  filter((end - start) <= 25000) |> 
  mutate(window_size = end - start) |>
  ggplot(aes(x = window_size)) +
  geom_histogram(bins = 100, fill = "steelblue", color = "white") +
  labs(x = "Window size (bp)", y = "Count") +
  theme_minimal()

# getting first 10 mds coordinates
mds_cols <- colnames(win.regions)[5:14] 
mds_data <- win.regions |> select(all_of(mds_cols))

# variance per axis
mds_variance <- mds_data |>
  summarise(across(everything(), var)) |>
  pivot_longer(everything(), names_to = "mds", values_to = "variance") |>
  arrange(desc(variance))

print(mds_variance)
ggplot(mds_variance, aes(x = reorder(mds, -variance), y = variance)) +
  geom_col() +
  labs(x = "MDS axis", y = "Variance") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

# correlation matrix
# cor_matrix <- cor(mds_data, use = "complete.obs")
# print(round(cor_matrix, 2))

# # visualise correlation matrix
# library(corrplot)
# corrplot(cor_matrix, method = "color", type = "upper", 
#          tl.cex = 0.8, addCoef.col = "black", number.cex = 0.7)


okabe_ito_12 <- c(
  "#E69F00",  # Orange
  "#56B4E9",  # Sky Blue
  "#009E73",  # Bluish Green
  "#F0E442",  # Yellow
  "#0072B2",  # Blue
  "#D55E00",  # Vermillion
  "#CC79A7",  # Reddish Purple
  "#999999",  # Gray
  "#000000",  # Black
  "#88CCEE",  # Light Cyan
  "#AA4499",  # Purple
  "#DDCC77"   # Buff/Tan
)
for (i in 1:nrow(mds_outlier_tibble)) {
  mds_chosen <- mds_outlier_tibble[i, 1] |> pull()
  
  sd_mds <- win.regions |> 
    dplyr::summarize(sd_mds = sd(.data[[mds_chosen]])) |> 
    pull(sd_mds)
  mean_mds <- win.regions |> 
    dplyr::summarize(mean_mds = mean(.data[[mds_chosen]])) |> 
    pull(mean_mds)
  zscore_mds <- win.regions |> 
    mutate(zscore = (.data[[mds_chosen]] - mean_mds) / sd_mds) 
  zscore_outlier_mds <- zscore_mds |> 
    filter(abs(zscore) > 2) |> 
    arrange(start)
  
  # graph MDS coordinate and genomic position
  p <- ggplot(data = zscore_mds, 
              aes(x = mid / 1000000, 
                  y = .data[[mds_chosen]],
                  color = abs(zscore) > 2)) +
    geom_point(alpha = 0.5) +
    scale_color_manual(values = c("gray", okabe_ito_12[as.integer(chr)]),
                       labels = c("≤ 2", "> 2"),
                       name = "|Z-score|") +
    labs(x = "Genomic position (Mb)", 
         y = mds_chosen,
         title = paste("Chr", chr, "MDS values of 100 SNP windows")) +
    theme_minimal()
  print(p)
  #ggsave(filename = paste0("Chr_", chr, "_", mds_chosen, ".png"))
  
  outliers <- zscore_outlier_mds |> 
    dplyr::select(chrom, start, end, mid, mds_chosen, n, zscore)
  mds_outlier_tibble$outlier_df[i] <- list(outliers)
  
  outlier_windows_list <- list(find_sequential_runs(outliers))
  mds_outlier_tibble$outlier_windows[i] <- outlier_windows_list
  
  for (n in 1:length(outlier_windows_list[[1]])) {
    window_df <- outlier_windows_list[[1]][[n]]
    if (nrow(window_df) > 1) {
      start_coord <- window_df$start[1]
      end_coord <- window_df$end[nrow(window_df)]
      length_kb <- (end_coord - start_coord) / 1000  # length in Kb
      window_coords <- data.frame(
        chr = window_df$chrom[1],
        start_coord = start_coord, 
        end_coord = end_coord,
        mds = mds_chosen,
        length_kb = length_kb)
      outlier_coordinate_df <- rbind(outlier_coordinate_df, window_coords)
    }
  }
}

# ── Collapse correlated MDS axes ─────────────────────────────────────────────
# Count outlier windows per MDS axis for use in tie-breaking
mds_counts <- outlier_coordinate_df |>
  count(mds, name = "n_outliers")

# Get the MDS axes that have any outlier regions
active_mds <- unique(outlier_coordinate_df$mds)

# For each pair of MDS axes, correlate their values across all windows
# Since this script runs per-chromosome, win.regions is already one chromosome
pair_cors <- combn(active_mds, 2, simplify = FALSE) |>
  map(\(pair) {
    tmp <- win.regions |>
      select(all_of(pair)) |>
      drop_na()
    
    if (nrow(tmp) < 3) return(NULL)
    
    r <- cor.test(tmp[[pair[1]]], tmp[[pair[2]]])$estimate |> abs()
    tibble(mds1 = pair[1], mds2 = pair[2], correlation = r)
  }) |>
  compact() |>
  bind_rows()

# Greedy removal: drop the MDS with fewer outlier regions from correlated pairs
# Process in descending correlation order
pair_cors_sorted <- pair_cors |> arrange(desc(correlation))

for (i in seq_len(nrow(pair_cors_sorted))) {
  row <- pair_cors_sorted[i, ]
  if (row$correlation < min_cor)        next
  if (!row$mds1 %in% active_mds)       next  # already removed
  if (!row$mds2 %in% active_mds)       next  # already removed
  
  count1 <- mds_counts |> filter(mds == row$mds1) |> pull(n_outliers)
  count2 <- mds_counts |> filter(mds == row$mds2) |> pull(n_outliers)
  
  drop <- if (count1 < count2) row$mds1 else row$mds2
  active_mds <- setdiff(active_mds, drop)
}

# Filter outlier_coordinate_df to only keep uncorrelated MDS axes
outlier_coordinate_df <- outlier_coordinate_df |>
  filter(mds %in% active_mds)

# unique output file per chromosome
write_delim(outlier_coordinate_df, 
            paste0("lostruct_outlier_coordinates_chr", chr, ".txt"), 
            delim = "\t")
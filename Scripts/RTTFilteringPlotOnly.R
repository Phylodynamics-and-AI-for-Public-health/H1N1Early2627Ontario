# Setting up the script
library(tibble)
library(dplyr)
library(tidyr)
library(ggplot2)
set_theme(theme_classic())
update_theme(legend.position = "bottom", legend.title.position = "top")
library(lubridate)
library(ape)
library(scales)
library(ggpubr)
library(ggridges)
library(ggtree)
library(phytools)
library(ape)

# Functions
makeZbandsResiduals <- function(sigma, zLevels = 1:3) {
  # Note: This code was initially generated using MS copilot and
  #      subsequently edited to actually do what it was supposed to do
  bands <- lapply(zLevels, function(z) {
    # outer bands split into lower and upper halves
    lower <- data.frame(
      xmax = (-z + 1) * sigma,
      xmin = -z * sigma,
      fill = -z + 1
      # band = paste0((z-1), "-",z,"σ")
    )

    upper <- data.frame(
      xmin = (z - 1) * sigma,
      xmax = z * sigma,
      fill = z - 1
      # band = paste0(z, "-",(z-1),"σ")
    )

    rbind(lower, upper)
  })

  do.call(rbind, bands)
}

makeZbands <- function(data, sigma, zLevels = 1:3) {
  # Note: This code was initially generated using MS copilot and
  #      subsequently edited to actually do what it was supposed to do
  bands <- lapply(zLevels, function(z) {
    if (z == 1) {
      # central band (0–1σ)
      data.frame(
        x = data$x,
        ymin = data$fit - z * sigma,
        ymax = data$fit + z * sigma,
        fill = z - 1
      )
    } else {
      # outer bands split into lower and upper halves
      lower <- data.frame(
        x = data$x,
        ymax = data$fit - (-z + 1) * sigma,
        ymin = data$fit - z * sigma,
        fill = -z + 1
      )

      upper <- data.frame(
        x = data$x,
        ymin = data$fit + (z - 1) * sigma,
        ymax = data$fit + z * sigma,
        fill = z - 1
      )

      rbind(lower, upper)
    }
  })

  do.call(rbind, bands)
}

makeRttPlot <- function(file, threshold) {
  rttValues <- read.delim(file, header = TRUE) |>
    tibble() |>
    mutate(date = date_decimal(date))

  # Let's calculate the linear model
  model <- rttValues |> lm(formula = distance ~ date)

  predictedModel <- predict(model)

  predictedData <- data.frame(x = rttValues$date, fit = predictedModel) |> tibble()

  # Let's filter based on the residuals
  rttValuesZscores <- rttValues |> mutate(Zscore = rstandard(model), Outlier = ifelse(abs(Zscore) > threshold, "Outlier", "Normal"))

  zscoreBands <- makeZbands(predictedData, summary(model)$sigma, seq.int(1, ceiling(max(abs(rttValuesZscores$Zscore)))))

  outliers <- rttValuesZscores |>
    filter(Outlier == "Outlier") |>
    pull(tip)

  # Let's pull out the predicted dates for each sample now based on their RTT distance
  rttValuesZscores$PredictedDates <- ((rttValuesZscores$distance - coef(model)[1]) / coef(model)[2]) |> as_datetime()

  # Making the plot
  rttPlot <- rttValuesZscores |> ggplot() +
    geom_ribbon(data = zscoreBands, aes(x = x, ymin = ymin, ymax = ymax, fill = fill, group = fill), alpha = 1, colour = NA) +
    geom_point(aes(x = date, y = distance, alpha = Outlier, shape = Outlier), show.legend = TRUE) +
    geom_line(data = predictedData, aes(x = x, y = fit), colour = "black") +
    scale_fill_continuous("Z Score", palette = "RdBu", trans = "reverse") +
    xlab("Date") +
    ylab("RTT Distance") +
    scale_shape_discrete("Status") +
    scale_alpha_manual("Status", values = c("Normal" = 0.125, "Outlier" = 1)) +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))


  list("Plot" = rttPlot, "Data" = rttValuesZscores, "Thresholds" = zscoreBands, "Predicted" = predictedData)
}

residualsData <- function(file) {
  rttValues <- read.delim(file, header = TRUE) |>
    tibble() |>
    mutate(date = date_decimal(date))

  # Let's calculate the linear model
  model <- rttValues |> lm(formula = distance ~ date)
  rttValues <- rttValues |> mutate(residual = residuals(model))

  rttValuesZscores <- rttValues |> mutate(Zscore = rstandard(model))

  zscoreThresholds <- makeZbandsResiduals(summary(model)$sigma, zLevels = seq.int(1, ceiling(max(abs(rttValuesZscores$Zscore)))))

  # predictedModel <- predict(model)

  # predictedData <- data.frame(x = rttValues$date, fit = predictedModel) |> tibble()

  # zscoreBands <- make_zbands(predictedData, summary(model)$sigma, seq.int(1,5))


  list(scores = rttValuesZscores, thresholds = zscoreThresholds)
}

seasonsCases <- function(date) {
  case_when(
    date <= as_date("2023-09-30") ~ "2022/2023",
    date <= as_date("2024-09-30") ~ "2023/2024",
    date <= as_date("2025-09-30") ~ "2024/2025",
    .default = "2025/2026"
  )
}

regionCases <- function(location) {
  case_when(
    location == "BritishColumbia" ~ "Pacific",
    location == "Alberta" ~ "Prairies",
    location == "Saskatchewan" ~ "Prairies",
    location == "Manitoba" ~ "Prairies",
    location == "Ontario" ~ "Central",
    location == "Quebec" ~ "Central",
    location == "NewBrunswick" ~ "Atlantic",
    location == "NovaScotia" ~ "Atlantic",
    location == "PrinceEdwardIsland" ~ "Atlantic",
    location == "NewfoundlandandLabrador" ~ "Atlantic",
    .default = "Vaccine"
  )
}

treePlotting <- function(file, metadata, colours, label) {
  tree <- read.nexus(file)
  tree <- midpoint.root(tree)
  metadataFiltered <- metadata |> filter(Genome %in% tree$tip.label)

  # making the tree
  plottedTree <- ggtree(tree, right = TRUE) %<+% metadataFiltered +
    theme_tree() +
    geom_rootedge(1e-3) +
    geom_treescale(linesize = 1, offset = 2) +
    geom_tippoint(aes(color = factor(Clade), shape = Status, alpha = Status)) + # Color tips by year
    # geom_nodelab(size = 2) +
    scale_colour_manual(values = colours, label) +
    scale_alpha_manual("Status", values = c("Normal" = 0, "Outlier" = 1)) +
    scale_x_continuous(breaks = breaks_pretty(5)) +
    guides(colour = guide_legend(nrow = 2, title.vjust = 0.5, title.hjust = 0.5)) +
    theme(legend.position = "bottom", legend.title.position = "top")


  plottedTree
}

### Lets get the colours sorted ####
colourRamp <- c("#39B54A", "#3193CC", "#B975B7", "#FCAF17", "#F0454B", "#F03093")

# Making the RTT Plots
h1Rtt <- makeRttPlot(file = "../NextcladeRuns/HA20261127/TempestResults.tab", threshold = 3)
n1Rtt <- makeRttPlot("../NextcladeRuns/NA20261127/TempestResults.tab", 3)

zscoreThresholds <- bind_rows(list(
  h1Rtt$Thresholds |> mutate(Subtype = "H1"),
  n1Rtt$Thresholds |> mutate(Subtype = "N1")))

rttPredicted <- bind_rows(list(
  h1Rtt$Predicted |> mutate(Subtype = "H1"),
  n1Rtt$Predicted |> mutate(Subtype = "N1")))

rttResults <- bind_rows(list(
  h1Rtt$Data |> mutate(Subtype = "H1"),
  n1Rtt$Data |> mutate(Subtype = "N1")))

rttPlot <- rttResults |> ggplot() +
  geom_ribbon(data = zscoreThresholds, aes(x = x, ymin = ymin, ymax = ymax, fill = fill, group = fill), alpha = 1, colour = NA) +
  geom_point(aes(x = date, y = distance, alpha = Outlier, shape = Outlier), show.legend = TRUE) +
  geom_line(data = rttPredicted, aes(x = x, y = fit), colour = "black") +
  scale_fill_continuous(latex2exp::TeX("$\\sigma$"), palette = "RdBu", trans = "reverse") +
  facet_wrap("Subtype", ncol = 1) +
  xlab("Date") +
  ylab("RTT Distance") +
  scale_shape_discrete("Status") +
  scale_alpha_manual("Status", values = c("Normal" = 0.125, "Outlier" = 1)) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

# Showing the distances of the predicted dates for the outliers
dateDifferenceDist <- rttResults |>
  mutate(DiffDays = interval(date, PredictedDates) %/% days(1)) |>
  ggplot(aes(x = DiffDays, y = Subtype, fill = Outlier)) +
  geom_density_ridges() +
  scale_fill_manual("Status", values = c("Normal" = "grey90", "Outlier" = "red")) +
  scale_x_continuous(breaks = seq.int(-1095, 1460, 365)) +
  xlab("Sampling vs. Predicted Date (days)") +
  theme(panel.grid.major.x = element_line(colour = "grey50", linetype = 2))

dateDifferentScat <- rttResults |> ggplot(aes(y = PredictedDates, x = date, colour = Outlier, alpha = Outlier, shape = Outlier)) +
  # geom_segment() +
  geom_point() +
  facet_wrap("Subtype", nrow = 1) +
  scale_y_datetime(date_breaks = "1 year", date_labels = "%Y", name = "Predicted Year") +
  scale_x_datetime(date_breaks = "1 year", date_labels = "%Y", name = "Sampling Year") +
  scale_shape_discrete("Status") +
  scale_colour_manual("Status", values = c("Normal" = "black", "Outlier" = "red")) +
  scale_alpha_manual("Status", values = c("Normal" = 0.5, "Outlier" = 1)) +
  theme_bw() +
  theme(legend.position = "bottom", legend.title.position = "top")

ggarrange(dateDifferenceDist, dateDifferentScat, common.legend = TRUE, legend = "bottom", labels = "auto", ncol = 1)
ggsave("../Figures/DateDifferencesRTT.svg", width = 6, height = 4)

# Sorting out the residuals plot now
h1Residuals <- residualsData("../NextcladeRuns/HA/TempestResults.tab")
n1Residuals <- residualsData("../NextcladeRuns/NA/TempestResults.tab")

zscoreThresholds <- h1Residuals$thresholds |> mutate(Subtype = "H1") |>
  bind_rows(n1Residuals$thresholds |> mutate(Subtype = "N1"))

zscoreResidualsPlot <- h1Residuals$scores |> mutate(Subtype = "H1") |>
  bind_rows(n1Residuals$scores |> mutate(Subtype = "N1")) |>
  mutate(Status = ifelse(abs(Zscore) < 3, "Normal", "Outlier")) |>
  ggplot(aes(y = "", x = residual)) +
  facet_wrap("Subtype", ncol = 1) +
  geom_rect(inherit.aes = FALSE, data = zscoreThresholds, aes(xmin = xmin, xmax = xmax, fill = fill, ymin = -Inf, ymax = Inf)) +
  geom_violin() +
  geom_violin(fill = "grey90") +
  geom_vline(aes(xintercept = 0), lty = 2) +
  geom_jitter(height = 0.1, width = 0, aes(shape = Status, alpha = Status)) +
  scale_fill_continuous("Z Score", palette = "RdBu", trans = "reverse") +
  xlab("Residual") +
  scale_shape_discrete("Status") +
  scale_alpha_manual("Status", values = c("Normal" = 0.125, "Outlier" = 1)) +
  theme(
    axis.line.y = element_blank(), axis.text.y = element_blank(),
    axis.title.y = element_blank(), axis.ticks.y = element_blank()
  )

ggarrange(rttPlot, zscoreResidualsPlot, common.legend = TRUE, legend = "bottom", align = "hv", labels = "auto")
ggsave("../Figures/ResidualsZscore.svg", width = 9, height = 6, bg = "white")

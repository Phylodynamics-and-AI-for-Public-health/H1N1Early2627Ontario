# Copyright (C) 2025 – 2026 George S. Long

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# Questions or concerns can be directed to: George.Long@oahpp.ca


library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(rjson)
library(scales)
library(latex2exp)
library(svglite)
library(grid)

# Functions and colours
# setwd("../")
colour <- c("#3193CC", "#F0454B", "#39B54A", "#B975B7", "#F15A22", "#CBA52E")

fubarParsing <- function(hyphyFile) {
  # Extracting the MLE results
  jsonFile <- fromJSON(file = hyphyFile)
  fubarData <- list2DF(jsonFile$MLE$content$`0`) |>
    t() |>
    as_tibble() # Getting the data
  headers <- jsonFile$MLE$headers |> unlist() # getting the headers
  headers <- headers[seq_along(headers) %% 2 == 1]
  headers <- gsub(pattern = "=| |-|/|\\&|(<|</)sup>|;", "", headers)

  fubarData <- fubarData[, seq_along(headers)]
  colnames(fubarData) <- headers
  colnames(fubarData)[4:6] <- c("ProbNegative", "ProbPositive", "BFPositive")

  # Getting ready to plot the data
  fubarData$Codon <- seq_len(nrow(fubarData))

#  fubarPlot <- fubarData |>
#    select(Codon, ProbPositive, ProbNegative) |>
#    pivot_longer(-Codon, values_to = "PosteriorProbability", names_to = "Selection") |>
#    mutate(Selection = gsub("Prob", "", Selection), Significance = ifelse(PosteriorProbability >= 0.9, "Significant", ifelse(PosteriorProbability >= 0.75, "Trending", "Insignificant")), Significance = factor(Significance, levels = c("Insignificant", "Trending", "Significant"))) |>
#    group_by(Codon) |> # filter(PosteriorProbability == max(PosteriorProbability)) |>
#    ggplot(aes(
#      x = Codon, y = PosteriorProbability, yend = PosteriorProbability, xend = Codon, shape = Selection, label = ifelse(Significance %in% c("Significant", "Trending"), Codon, NA),
#      colour = Significance
#    )) +
#    geom_hline(yintercept = c(0.9, 0.75), lty = 2, colour = "black") +
#    geom_point() +
#    geom_text_repel(show.legend = FALSE) +
#    # geom_segment(aes(y = 0)) +
#    scale_colour_manual(values = c("Significant" = "#F0454B", "Trending" = "black", "Insignificant" = "grey70"), "Significance") +
#    scale_shape_manual(values = c("Positive" = 19, "Negative" = 1)) +
#    scale_x_continuous(breaks = extended_breaks(n = 10), limits = c(0, max(fubarData$Codon))) +
#    scale_y_continuous(limits = c(0, 1)) +
#    theme_classic() +
#    ylab(TeX("Posterior"))
#  # guides(colour = guide_none())
#

  # We also want to pull out all the sites that are being affected by selection:
  selectedSites <- fubarData # |> mutate(adjustedProbPostive = p.adjust(ProbPositive, "bonferroni"), adjustedProbNegative = p.adjust(ProbNegative, "bonferroni"))# |> filter(ProbPositive >= 0.9 | ProbNegative >= 0.9)

  # Let's simplify the analyses down below
  analyzed <- fubarData |>
    select(Codon, ProbPositive, ProbNegative) |>
    pivot_longer(-c(Codon), values_to = "PosteriorProbability", names_to = "Selection") |>
    mutate(
      Selection = gsub("Prob", "", Selection),
      Significance = ifelse(PosteriorProbability >= 0.9, "Significant", "Insignificant"),
      adjustedSignificance = ifelse(PosteriorProbability >= 0.9, "Significant", "Insignificant"),
      adjustedSignificance = factor(adjustedSignificance, levels = c("Insignificant", "Significant")),
      Significance = factor(Significance, levels = c("Insignificant", "Significant"))
    ) |>
    group_by(Codon) |>
    filter(PosteriorProbability == max(PosteriorProbability)) |>
    mutate(PosteriorProbability = 1 - PosteriorProbability, Model = "FUBAR") |>
    rename(pvalue = PosteriorProbability) |>
    mutate(adjustedPval = pvalue) # This is being for plotting. Since these aren't pvalues but posterior probabilities, shouldn't need adjusting

  return(list("Sites" = fubarData, "Analyzed" = analyzed))
}

bgmParsing <- function(hyphyFile) {
  # Extracting the MLE results
  jsonFile <- fromJSON(file = hyphyFile)
  bgmData <- list2DF(jsonFile$MLE$content) |>
    t() |>
    as_tibble() # Getting the data
  headers <- jsonFile$MLE$headers |> unlist() # getting the headers
  headers <- headers[seq_along(headers) %% 2 == 1]
  headers <- gsub(pattern = "=| |-|/|\\&|(<|</)sup>|;", "", headers)

  bgmData <- bgmData[, seq_along(headers)]
  colnames(bgmData) <- headers
  colnames(bgmData)[3:5] <- c("2Dependent1", "1Dependent2", "NotIndependent")
  #colnames(bgmData)[4:6] <- c("ProbNegative", "ProbPositive", "BFPositive")

  # Let's simplify the analyses down below
  analyzed <- bgmData |>
      mutate(Significance = ifelse(NotIndependent >= 0.5, "Significant", "Insignificant"))

  return(list("Sites" = bgmData, "Analyzed" = analyzed))
}

# Inclusive contiguous blocks are computed independently for each antigen.
antigenSites <- read.csv("../Data/H1ImportantSitesV4.csv", header = TRUE)

antigenBlocks <- antigenSites |>
  filter(Antigen != "NGS") |>
  distinct(Antigen, Position) |>
  arrange(Antigen, Position) |>
  group_by(Antigen) |>
  mutate(block = cumsum(row_number() == 1L | Position != lag(Position) + 1)) |>
  group_by(Antigen, block) |>
  summarize(start = first(Position), end = last(Position), .groups = "drop") |>
  select(Antigen, start, end)

# Looking at FUBAR
files <- list.files("../hyphyAnalysis/SelectionResults", recursive = TRUE, pattern = "*fubar*", full.names = TRUE, ignore.case = TRUE)

fubarResults <- lapply(files, fubarParsing)
names(fubarResults) <- c("HA_Seg", "NA_Seg")

# Plotting by segment
fubarResults$HA_Seg$Sites |>
    select(Codon, ProbPositive, ProbNegative) |>
    pivot_longer(-c(Codon), values_to = "PosteriorProbability", names_to = "Selection") |>
    mutate(
      Selection = gsub("Prob", "", Selection),
      Significance = ifelse(PosteriorProbability >= 0.9, "Significant", "Insignificant"),
      Significance = factor(Significance, levels = c("Insignificant", "Significant"))
    ) |>
    group_by(Codon) |>
    filter(PosteriorProbability == max(PosteriorProbability))

HAResults <- fubarResults$HA_Seg$Sites |>
    select(Codon, ProbPositive, ProbNegative) |>
    pivot_longer(-c(Codon), values_to = "PosteriorProbability", names_to = "Selection") |>
    mutate(
      Selection = gsub("Prob", "", Selection),
      Significance = ifelse(PosteriorProbability >= 0.9, "Significant", "Insignificant"),
      Significance = factor(Significance, levels = c("Insignificant", "Significant"))
    ) |>
    group_by(Codon) |>
    filter(PosteriorProbability == max(PosteriorProbability))

NAResults <- fubarResults$NA_Seg$Sites |>
    select(Codon, ProbPositive, ProbNegative) |>
    pivot_longer(-c(Codon), values_to = "PosteriorProbability", names_to = "Selection") |>
    mutate(
      Selection = gsub("Prob", "", Selection),
      Significance = ifelse(PosteriorProbability >= 0.9, "Significant", "Insignificant"),
      Significance = factor(Significance, levels = c("Insignificant", "Significant"))
    ) |>
    group_by(Codon) |>
    filter(PosteriorProbability == max(PosteriorProbability))

#HAPlot <- HAResults |>
#  ggplot(aes(x = Codon, y = PosteriorProbability, colour = Selection, shape = Selection,
#  	label = ifelse(Codon %in% c(139,155), Codon, NA), alpha = Selection)) +
#  theme_classic() +
#  geom_hline(yintercept = 0.9, lty = 2) +
#  geom_point(show.legend = TRUE) +
#  geom_text_repel(show.legend = FALSE) +
#  scale_colour_manual(values = c("Negative" = "black", "Positive" = colour[2]), drop = FALSE) +
#  scale_shape_manual(values = c("Positive" = 19, "Negative" = 1), drop = FALSE) +
#  scale_alpha_manual(values = c("Positive" = 1, "Negative" = 0.5)) +
#  ylab(TeX("P(Posterior)")) +
#  theme(legend.position = "bottom", legend.title.position = "top")
#
#NAPlot <- NAResults |>
#  ggplot(aes(x = Codon, y = PosteriorProbability, colour = Selection, shape = Selection,
#  	label = ifelse(PosteriorProbability >= 0.9 & Selection == "Positive", Codon, NA), alpha = Selection)) +
#  theme_classic() +
#  geom_hline(yintercept = 0.9, lty = 2) +
#  geom_point(show.legend = TRUE) +
#  geom_text_repel(show.legend = FALSE) +
#  scale_colour_manual(values = c("Negative" = "black", "Positive" = colour[2]), drop = FALSE) +
#  scale_shape_manual(values = c("Positive" = 19, "Negative" = 1), drop = FALSE) +
#  scale_alpha_manual(values = c("Positive" = 1, "Negative" = 0.5)) +
#  ylab(TeX("P(Posterior)")) +
#  theme(legend.position = "bottom", legend.title.position = "top")
#
#ggarrange(
#  HAPlot + scale_y_continuous(limits = c(min(HAResults$PosteriorProbability, NAResults$PosteriorProbability), max(HAResults$PosteriorProbability, NAResults$PosteriorProbability)), label = label_percent()),
#  NAPlot + scale_y_continuous(limits = c(min(HAResults$PosteriorProbability, NAResults$PosteriorProbability), max(HAResults$PosteriorProbability, NAResults$PosteriorProbability)), label = label_percent()) +
#    theme(axis.title.y = element_blank(), axis.text.y = element_blank()),
#  common.legend = TRUE, legend = "bottom", align= "hv", labels = "auto", ncol = 2
#)
ggsave("../Figures/FUBARSelection.svg", width = 9, height = 6)

# Plotting the results
fubarTable <- HAResults |> mutate(Segment = "HA") |>
  bind_rows(NAResults |> mutate(Segment = "NA"))

write.table(fubarTable, "../Results/FUBARTable.tab", sep = "\t", row.names = FALSE, quote = FALSE)

# Let's now pull out the BGM analysis

files <- list.files("../hyphyAnalysis/SelectionResults", recursive = TRUE, pattern = "*bgm*", full.names = TRUE, ignore.case = TRUE)

bgmResults <- lapply(files, bgmParsing)
names(bgmResults) <- c("HA_Seg", "NA_Seg")

# Plotting by segment
bgmTable <- bgmResults$HA_Seg$Analyzed |> mutate(Segment = "HA") |>
  bind_rows(bgmResults$NA_Seg$Analyzed |> mutate(Segment = "NA"))

write.table(bgmTable, "../Results/BGMTable.tab", sep = "\t", row.names = FALSE, quote = FALSE)

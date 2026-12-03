#!/usr/bin/env Rscript

# Setting up the script
args <- commandArgs(trailingOnly = T)

if(length(args) == 4){
		RTTData <- args[1]
		threshold <- as.integer(args[2])
		alignment <- args[3]
		outPrefix <- args[4]
} else if(length(args) != 3){
	cat("Usage: ./RTTFiltering.R <RTT Data, path> <Zscore Threshold, int> <Alignment, path> <outPrefix, string>\n*Optional variable\n")
	stop("Please provide the required options",call. = F)
}

suppressMessages(library(colorspace))
suppressMessages(library(tibble))
suppressMessages(library(dplyr))
suppressMessages(library(tidyr))
suppressMessages(library(ggplot2))
suppressMessages(library(lubridate))
suppressMessages(library(ape))
suppressMessages(library(scales))
suppressMessages(library(ggpubr))

# Functions
make_zbands <- function(data, sigma, z_levels = 1:3) {
	#Note: This code was initially generated using MS copilot and
	#      subsequently edited to actually do what it was supposed to do
	bands <- lapply(z_levels, function(z) {
		if (z == 1) {
		  # central band (0–1σ)
		  data.frame(
		    x = data$x,
		    ymin = data$fit - z * sigma,
		    ymax = data$fit + z * sigma,
		    fill = z-1
		  )
		}else {
		  # outer bands split into lower and upper halves
		  lower <- data.frame(
		    x = data$x,
		    ymax = data$fit - (-z + 1) * sigma,
		    ymin = data$fit - z * sigma,
		    fill = -z+1
		  )

		  upper <- data.frame(
		    x = data$x,
		    ymin = data$fit + (z - 1) * sigma,
		    ymax = data$fit + z * sigma,
		    fill = z-1
		  )

		  return(rbind(lower, upper))
		}
	})

	return(do.call(rbind, bands))
}
# Let's load in the data!

RTTPlot <- function(file, threshold, alignment, outPrefix){
	RTTValues <- read.delim(file, header = T) |> tibble() |>
		mutate(date = date_decimal(date))

	# Let's calculate the linear model
	model <- RTTValues |> lm(formula = distance ~ date)

	predictedModel <- predict(model)

	predictedData <- data.frame(x = RTTValues$date, fit = predictedModel) |> tibble()

  # Saving the results
  sink(paste0(outPrefix, "RegressionSummary.txt"))
  summary(model)
  sink()

	# Making the bands
	RTTValuesZscores <- RTTValues |> mutate(Zscore = rstandard(model), Outlier = ifelse(abs(Zscore) > threshold, "Outlier", "Normal"))

	zscoreBands <- make_zbands(predictedData, summary(model)$sigma, seq.int(1,ceiling(max(abs(RTTValuesZscores$Zscore)))))

  # Finding the outliers
	outliers <- RTTValuesZscores |> filter(Outlier == "Outlier") |> pull(tip)
         write.table(outliers, file = paste0(outPrefix, "_Outliers.list"), quote = F, row.names =F, col.names = F)

	# Making the plot
	rttPlot <- RTTValuesZscores |> ggplot() +
		geom_ribbon(data = zscoreBands, aes(x = x, ymin = ymin, ymax = ymax, fill = fill, group = fill), alpha = 1, colour = NA) +
		geom_point(aes(x = date, y = distance, alpha = Outlier, shape = Outlier), show.legend = T) + 
		geom_line(data = predictedData, aes(x = x, y = fit), colour = "black") +
		scale_fill_continuous("Z Score", palette = "RdBu", trans = "reverse") +
		xlab("Date") +
		ylab("RTT Distance") +
		scale_shape_discrete("Status") +
		scale_alpha_manual("Status", values = c("Normal" = 0.125, "Outlier" = 1)) +
		theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

  # Plotting the results
  ggsave(paste0(outPrefix, "_", threshold, "SDs_RTTPlot.svg"), rttPlot, width = 6, height = 4)

  # Let's filter the fasta file for the user so that there's one less step to do!
  fastaFile <- read.FASTA(alignment) # Reading it in 

  if(length(outliers)) {
  	fastaFile <- fastaFile[-which(names(fastaFile) %in% outliers)] # Filtering the fasta file
  }

  write.FASTA(fastaFile, paste0(outPrefix, "_", threshold, "SDs_FinalBeastAlignment.fasta"))

  return(list("Plot" = rttPlot, "Data" = RTTValuesZscores, "Thresholds" = zscoreBands, "Predicted" = predictedData))
}


dat <- RTTPlot(RTTData, threshold, alignment, outPrefix)

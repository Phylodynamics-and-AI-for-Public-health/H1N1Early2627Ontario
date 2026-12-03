# Copyright (C) 2026  George S. Long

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

library(ape)
library(dplyr)
library(tidyr)
library(ggplot2)
theme_set(theme_classic())
update_theme(legend.position = "bottom", legend.title.position = "top")
library(gplots)
library(ggridges)
library(ggpubr)
library(coda)
library(lubridate)
library(scales)
library(latex2exp)
library(pbapply)
library(svglite)
library(cowplot)
library(stringr)
library(grid)

source("SharedFunctions.R")

# Functions
kneedle <- function(x, guess = length(x)) {
  # This is an implementation by Zachery Dickson. Comes from https://raghavan.usc.edu/papers/kneedle-simplex11.pdf
  if (is.na(guess) || guess > length(x) / 2) {
    guess <- length(x) / 2
  }
  x <- x[1:(guess * 2)]
  y <- lowess(x)$y
  y0 <- y[1]
  yn <- y[length(y)]
  x0 <- 0
  xn <- length(y) - 1
  m <- (yn - y0) / (xn - x0)
  b <- y0
  d <- abs(y - (m * (x0:xn) + b)) * asin(pi / 4)
  which.max(d) + 1
}

beastLogPartitioning <- function(logFile, partitionNames) { # For when trying to deal with all the possible partitions
  if (length(partitionNames) == 1) { # If there's only one partition!
    chainList <- list(logFile)
  } else {
    partitions <- lapply(colnames(logFile), function(x) { # This is going to help me separate the two partitions. IMPORTANT the first three are columns are going to be the same for both!
      y <- strsplit(x, split = "\\.") |> unlist()
      y[2]
    })
    sharedColumns <- which(is.na(partitions))

    # Now we're getting the columns split into the requisite number of groups
    columnPartition <- unlist(partitions) |> factor()
    columnPartition <- split(seq_along(columnPartition), columnPartition) # The + 3 is because three of the variables are shared

    chainList <- list()
    for (i in seq_along(columnPartition)) { # This is going to be the final part of getting it to work
      tmp <- logFile[, c(sharedColumns, columnPartition[[i]])] # Splitting the DF
      colnames(tmp) <- colnames(tmp) |> sub(pattern = "\\.\\d", replacement = "")
      chainList[[i]] <- tmp
    }
    rm(tmp, i)
  }

  names(chainList) <- partitionNames

  chainList
}

beastLogAnalysis <- function(files, partitionNames, burnInPeriod = NA, diagPlotting = TRUE, plotting = TRUE) {
  if (!any(c(exists("files"), exists("protein")))) {
    stop("Missing an argument!")
  }
  dir.create(path = "Results", showWarnings = FALSE) # Only care if the folder doesn't exist. Don't warn otherwise
  dir.create(path = "Figures", showWarnings = FALSE)

  clusterCount <- min(length(files), parallel:::detectCores() - 1) # How many cores should I use?

  cat("Reading the Beast Files\n")
  logFiles <- pblapply(files, cl = clusterCount, function(x) {
    df <- read.delim(x, comment.char = "#")
    if (colnames(df)[1] == "state") {
      colnames(df)[1] <- "Sample"
    }
    df
  })

  # Figuring out the burn-in
  maxSize <- logFiles[[1]]$Sample |> max()
  stateSize <- logFiles[[1]]$Sample[3] - logFiles[[1]]$Sample[2]

  if (is.na(burnInPeriod)) {
    cat("Figuring out the burn-in with Kneedle\n")
    guessSize <- logFiles[[1]]$Sample[nrow(logFiles[[1]])] / stateSize

    burnInPeriod <- max(pbsapply(logFiles, cl = clusterCount, function(x) {
      kneedle(x$joint, guess = guessSize) * stateSize
    })) # We want to choose the largest here
    # to make sure it's applicable to all our chains
  } else {
    if (burnInPeriod >= max(logFiles[[1]]$Sample)) {
      stop("The burnInPeriod is larger than the log size!")
    } else if (burnInPeriod %% stateSize > 0) {
      warning("The burnInPeriod is not a multiple of the state size.\nGoing to adjust by taking the next highest state available.")
      burnInPeriod <- stateSize * ceiling(burnInPeriod / stateSize)
    }
  }

  # Let's filter it down so that we remove the burn-in!
  beastLogs <- pblapply(logFiles, cl = clusterCount, function(x) {
    x[which(x$Sample == burnInPeriod):nrow(x), ]
  }) # the -1 here is removing the Samples column

  # Need to remove the monotonic sections as they're not interesting. Should be consistent across all runs so only looking at first
  ind <- sapply(beastLogs[[1]], function(x) {
    y <- ifelse(mean(x) == 0 | is.infinite(mean(x)) | is.na(mean(x)) | any(abs(x) > 1e100 | abs(x) < 1e-100), FALSE, TRUE)
    y
  })
  beastLogs <- lapply(beastLogs, function(x) {
    x[ind]
  })

  cat("Converting the tibbles to mcmc. Also concatenating the chains\n")
  beastMCMCs <- pblapply(beastLogs, cl = clusterCount, function(x) {
    x[, -1] |>
      mcmc(start = burnInPeriod, end = max(logFiles[[1]]$Sample), thin = stateSize)
  }) #|>
  # as.mcmc.list()
  combinedChain <- beastLogs |>
    bind_rows() |>
    select(-Sample) |>
    mcmc(thin = stateSize)
  combinedLogs <- combinedChain |> as_tibble()

  # It is at this point where I want to start separating the chains
  cat("Separating the partitions into a list of dataframes\n")
  logList <- beastLogPartitioning(combinedLogs, partitionNames)
  chainList <- beastLogPartitioning(combinedChain, partitionNames)

  # combinedChain <- append_chains(beastMCMCs |> unlist())
  cat("Calculating the ESS and other standard summary statistics\n")
  beastSummarizedList <- pblapply(chainList, cl = clusterCount, function(part) {
    tmp <- tibble(
      Variable = colnames(part),
      ESS = effectiveSize(part),
      Mean = part |> as_tibble() |> sapply(mean),
      SD = part |> as_tibble() |> sapply(sd),
      Median = part |> as_tibble() |> sapply(median),
      HPDLo = HPDinterval(part)[, 1],
      HPDHi = HPDinterval(part)[, 2]
    )
    tmp
  })

  # This is going to print each partition separately. Easier this way to know what you're looking at. Going to combine this with the low ESS filter
  # since I'd have to make an apply command there too
  for (protein in partitionNames) {
    df <- beastSummarizedList[[protein]]
    write.table(df, paste0("Results/", protein, "_Summary.tab"), sep = "\t", quote = FALSE, row.names = FALSE) # Printing everything

    if (any(df$ESS < 200)) {
      lowESS <- df$Variable[which(df$ESS < 200)]
      warn <- paste0("The following variables had an ESS less than 200: ", paste(lowESS, collapse = ", "), ". Please check the summary and trace files.")
      warning(warn)
    }
  }
  rm(df)

  if (diagPlotting) {
    cat("Plotting the traces of your chains. Can take a while...\n")
    multiSummarized <- pblapply(seq_along(beastLogs), cl = clusterCount, function(x) {
      y <- beastMCMCs[[x]]
      out <- tibble(
        Variable = colnames(y),
        ESS = effectiveSize(y),
        Mean = y |> as_tibble() |> sapply(mean),
        SD = y |> as_tibble() |> sapply(sd),
        Median = y |> as_tibble() |> sapply(median),
        HPDLo = HPDinterval(y)[, 1],
        HPDHi = HPDinterval(y)[, 2],
        Chain = x
      )
      out
    }) |>
      bind_rows() #|> t() |> as_tibble()

    # Now we need to separate variables again. This time its going to be rows and the chains need to be pulled apart and recombined again
    multiList <- split.data.frame(multiSummarized, f = multiSummarized$Chain)

    multiList <- lapply(multiList, function(x) {
      y <- x[, -1] |>
        t() |>
        as.data.frame()
      colnames(y) <- x[, 1] |> pull()

      z <- beastLogPartitioning(y, partitionNames)
      z
    })

    multiSummarizedPartitioned <- list()
    for (i in partitionNames) {
      tmp <- NULL
      for (j in seq_along(multiList)) {
        tmp <- tmp |> bind_rows(multiList[[j]][[i]] |> t() |> as.data.frame())
      }
      tmp <- tmp |> mutate(Variable = rownames(tmp), Variable = gsub("\\.\\..*", "", Variable))
      multiSummarizedPartitioned[[i]] <- tmp
    }
    rm(tmp)

    # This is making the caterpillar plots
    diagData <- lapply(seq_along(beastLogs), function(x) {
      beastLogs[[x]] |> mutate(Chain = x)
    }) |>
      bind_rows()
    diagDataList <- beastLogPartitioning(diagData, partitionNames)

    for (protein in partitionNames) {
      cat(paste0("Trace Plot: ", protein, "\n"))
      tracePlot <- diagDataList[[protein]] |>
        pivot_longer(-c(Sample, Chain)) |>
        ggplot(aes(x = Sample, y = value, colour = as.factor(Chain))) +
        facet_wrap("name", scales = "free_y") +
        scale_colour_manual(values = chainColours, "Chain") +
        geom_line(alpha = 0.5) +
        geom_smooth(se = FALSE) +
        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
      ggsave(paste0("Figures/", protein, "_Trace.pdf"), tracePlot, width = 12, height = 9)

      # This is making the distribution plots
      cat(paste0("Distribution Plot: ", protein, "\n"))
      distPlot <- diagDataList[[protein]] |>
        pivot_longer(-c(Sample, Chain), names_to = "Variable") |>
        ggplot(aes(x = value, y = Chain, fill = as.factor(Chain))) +
        facet_wrap("Variable", scales = "free") +
        scale_fill_manual(values = chainColours, "Chain") +
        scale_colour_manual(values = chainColours, "Chain") +
        geom_segment(multiSummarizedPartitioned[[protein]],
          inherit.aes = FALSE,
          mapping = aes(colour = as.factor(Chain), x = HPDLo, xend = HPDHi, y = Chain)
        ) +
        geom_point(multiSummarizedPartitioned[[protein]],
          inherit.aes = FALSE,
          mapping = aes(colour = as.factor(Chain), x = Median, y = Chain)
        ) +
        geom_density_ridges(alpha = 0.5, colour = NA) +
        theme(
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          axis.title.x = element_blank(), axis.title.y = element_blank()
        )
      # geom_smooth(se = F)
      ggsave(paste0("Figures/", protein, "Density.pdf"), distPlot, width = 12, height = 9)
    }
  }

  if (plotting) {
    cat("Preparing the Phylogeny\n")
    cat("Currently limited to using log combiner and tree annotator\n")
    # Getting the files and folders ready
    # It's a little more complicated here since we now need to find *all* the trees present for the partitions
    fileStem <- basename(gsub(".log.gz", "", files)) |> unique()
    fileTrees <- list.files(path, pattern = paste0(".*", fileStem, ".*trees"), recursive = TRUE, full.names = TRUE)

    # Now to split them into their partitions
    # fileTrees <- lapply(partitionNames, function(x){
    # 	       return(fileTrees[grepl(x, fileTrees)])
    # })
    # names(fileTrees) <- partitionNames


    tmp <- strsplit(fileTrees[1], "/")[[1]]
    combinedTreesFolder <- paste(paste(tmp[1:(length(tmp) - 2)], collapse = "/"), "Trees/", sep = "/")
    dir.create(path = combinedTreesFolder, showWarnings = FALSE)

    # Getting the static variables ready for the logcombiner command
    startLogCombiner <- "logcombiner -log"
    resampleSize <- stateSize * 10
    logCombinerBurnIn <- ceiling(burnInPeriod / maxSize * 100) # Due to how they wrote the program, we need to round *up* to the nearest whole integer

    # Similar story for the treeannotator
    startTreeAnnotator <- "treeannotator -burnin 0 -file" # Note that the burnin is zero since the logcombiner will take care of that for us in our trees

    cat(paste0("Creating the ", partitionNames, " tree\n"))

    # Getting the log output ready
    fileOutLogCombiner <- paste0(combinedTreesFolder, partitionNames, "Combined.trees")

    # Now we need to get the files ready
    logCombinerCommand <- paste(
      startLogCombiner, paste(fileTrees, collapse = " -log "), "-b", logCombinerBurnIn,
      "-o", fileOutLogCombiner, "-resample", format(resampleSize, scientific = FALSE)
    )

    # Running the command
    system(logCombinerCommand)

    # Extracting the MCC
    fileOutAnnotator <- paste0(combinedTreesFolder, partitionNames, ".nexus")
    treeAnnotatorCommand <- paste(startTreeAnnotator, fileOutLogCombiner, fileOutAnnotator)

    # Running the command
    system(treeAnnotatorCommand)

    # Deleting the large trees file
    rmCommand <- paste("rm -f", fileOutLogCombiner)
    system(rmCommand)
  }

  cat(paste0(rep("#", 40), collapse = ""), "\n")
  # 	cat("Number of Intervals = ", intervals,"\n")
  cat("Burn-In = ", burnInPeriod, "\n")
  cat(paste0(rep("#", 40), collapse = ""), "\n")
  cat("Diagnostic Plots = ", diagPlotting, "\n")
  cat("Extracted Phylogeny = ", plotting, "\n")
  cat(paste0(rep("#", 40), collapse = ""), "\n")
  cat(paste0(rep("#", 40), collapse = ""), "\n")
  list("LogFiles" = logList, "MCMCChain" = chainList, "Summarized" = beastSummarizedList)
}

bdmmStepParsing <- function(medOrigin, endTimes, steps, mrsd) {
  # We need to get the dates sorted out first
  datesData <- endTimes |>
    select(Variable, Median) |>
    mutate(Median = mrsd - (medOrigin - Median)) |>
    mutate(End = as.Date(date_decimal(Median))) |>
    rename(Date = Median)
  datesData$Start <- as.Date(date_decimal(c(mrsd - medOrigin, datesData$Date[1:(nrow(datesData) - 1)])))

  # This here will make sure we have the final era included
  lastEra <- gsub(".*i", "", datesData$Variable) |>
    as.numeric() |>
    max() + 1
  prefix <- strsplit(datesData$Variable[1], "\\.")[[1]][1]

  datesData[nrow(datesData) + 1, ] <- list(
    Variable = paste0(prefix, ".i", lastEra), Median = mrsd,
    End = as.Date(date_decimal(mrsd)), Start = datesData[nrow(datesData), "End"] |> pull()
  )

  # Now we need to merge the Re values with the dates that we just pulled out
  stepResults <- steps |>
    select(Variable, Median, HPDLo, HPDHi) |>
    inner_join(datesData, by = "Variable")
  stepResults
}

bdmmReParsing <- function(bdmmPrimeResults, mrsd) {
  # Finding the median of the origin
  originbdmmPrime <- bdmmPrimeResults |>
    filter(grepl("origin", Variable)) |>
    pull(Median)
  # We need to get the dates sorted out first
  datesData <- bdmmPrimeResults |>
    filter(grepl("ReSP.*_endtime", Variable)) |>
    select(Variable, Median) |>
    rename(Date = Median) |>
    mutate(Date = mrsd - (originbdmmPrime - Date)) |>
    mutate(End = as.Date(date_decimal(Date)))
  datesData$Start <- c(mrsd - originbdmmPrime, datesData$Date[1:(nrow(datesData) - 1)])
  datesData <- datesData |>
    mutate(Start = as.Date(date_decimal(Start))) |>
    mutate(Variable = gsub("_endtime", "", Variable))

  # This here will make sure we have the final era included
  lastEra <- gsub(".*i", "", datesData$Variable) |>
    as.numeric() |>
    max() + 1
  datesData[nrow(datesData) + 1, ] <- list(
    Variable = paste0("ReSPEpi.i", lastEra), Date = mrsd,
    End = as.Date(date_decimal(mrsd)), Start = datesData[nrow(datesData), "End"] |> pull()
  )

  # Now we need to merger the Re values with the dates that we just pulled out
  reResults <- bdmmPrimeResults |>
    filter(grepl("ReSPEpi.i\\d*$", Variable)) |>
    select(Variable, Median, HPDLo, HPDHi)
  reResults <- inner_join(datesData, reResults)

  reResults
}

bdmmTrajectoryFileReading <- function(filepath, burnin) {
  cat("\nReading in the BDMM Trajectory file. This can take a few minutes.\n")
  cat("Note: this is only reading the population size!\n")

  if (.Platform$OS.type != "unix") {
    stop("This command uses awk to parse the file due to its typical large size. Please figure out another way to do this.")
  }

  command <- paste0("zcat ", filepath, "| awk -f BDMMPrimeTrajectoryParsing.awk -v burnin=", burnin, " | gzip > tmp.tab.gz")

  cat("Running the awk command to summarize the dataframe\n")
  system(command, intern = FALSE)
  cat("Loading in the filtered file\n")
  bdmmData <- read.delim("tmp.tab.gz")

  if ("O" %in% colnames(bdmmData)) { # If we see the O column, we want to remove it
    bdmmData <- bdmmData[, !(colnames(bdmmData) %in% "O")]
  }

  system(paste0("rm tmp.tab.gz"))

  bdmmData
}

bdmmTrajectoryParsing <- function(file, depth, mrsd, burnin, periods = "weeks") {
  # Making sure the mrsd is numeric
  if (class(mrsd) == "Date") {
	mrsd <- decimal_date(mrsd)
  }

  # Loading in the data
  if (length(file) == 1) {
    cat("------------------\n")
    trajectories <- bdmmTrajectoryFileReading(file, burnin) |>
      mutate(across(contains("."), ~ replace_na(.x, 0)))
  } else {
    cat("------------------\n")
    trajectories <- pblapply(file, cl = 1, function(i) {
      bdmmTrajectoryFileReading(i, burnin) |> mutate(Run = i)
    }) |>
      bind_rows() |>
      mutate(across(contains("."), ~ replace_na(.x, 0)))
  }
  cat("------------------\n")

  # Getting the Population size
  # Interpolating between all the points
  cat("Getting the interpolations going\n")

  # Need to figure out the length of the dataframe!
  numPeriods <- case_when(
    periods == "years" ~ floor(depth * 1),
    periods == "months" ~ floor(depth * 365 / 30),
    periods == "weeks" ~ floor(depth * 365 / 7),
    periods == "days" ~ floor(depth * 365 / 1),
    .unmatched = "error"
  )

  ages <- seq(0, depth, length.out = numPeriods)
  if (length(file) == 1) {
    interpolated <- trajectories |>
      group_by(Sample) |>
      reframe(across(contains("."), ~ approx(Age, .x, ages, method = "constant", f = 0, yright = 0)$y), Age = ages)
  } else {
    interpolated <- trajectories |>
      group_by(Run, Sample) |>
      reframe(across(contains("."), ~ approx(Age, .x, ages, method = "constant", f = 0, yright = 0)$y), Age = ages)
    # interpolated <- trajectories |> group_by(Run,Sample) |> reframe(N = approx(age, value, ages, method = "constant", f = 0, yright = 0)$y, age = ages)
  }

  # Translating the ages
  cat("Converting to years\n")
  interpolated$Age <- (mrsd - interpolated$Age) |> date_decimal()

  # Summarizing the results
  cat("Getting the final dataframe\n")
  interpolated <- interpolated |> mutate(Age = as.Date(Age))

  if (length(file) == 1) {
    longInterp <- interpolated |>
      pivot_longer(-c(Sample, Age), names_to = "Variable", values_to = "Value") |>
      select(-c(Sample))
  } else {
    longInterp <- interpolated |>
      pivot_longer(-c(Run, Sample, Age), names_to = "Variable", values_to = "Value") |>
      select(-c(Run, Sample))
  }

  summarizedInterp <- split(longInterp, longInterp$Age) |>
    pblapply(cl = 8, function(x) {
      y <- x |>
        group_by(Variable) |>
        reframe(low = quantile(Value, 0.025), med = median(Value), hi = quantile(Value, 0.975))
      y$Age <- x$Age[1]
      y
    }) |>
    bind_rows()

  list(summarized = summarizedInterp, trajectory = trajectories)
}

growthRatetoR0 <- function(growthRate, meanSI, sdSI) {
  # Converts the exponential growth rate from Beast2 into an R_0 value
  dailyGrowthRate <- growthRate / 365
  a <- meanSI^2 / sdSI^2
  b <- meanSI / sdSI^2
  (1 + dailyGrowthRate / b)^a
}

# Getting the dates sorted out
dates <- readCollectionDates("../Metadata/DatesOnly.txt")

mrsds <- dates |>
  filter(CollectionDate == max(CollectionDate)) |>
  pull(CollectionDate) |>
  unique() |>
  as.Date() |>
  decimal_date()

# Let's next read the EpiNow2 results and get them ready
epiNow2 <- read.csv("../Results/Rt_EpiNow2_weekly.csv") |> 
  mutate(date = as.Date(date)) |>
  rename(Median = median, HPDLo = lower, HPDHi = upper) |>
  mutate(group = "EpiNow2") 

epiNow2Rt <- epiNow2 |> filter(type == "R")
epiNow2Births <- epiNow2 |> filter(type == "infections")
epiNow2Reported <- epiNow2 |> filter(type == "reported_cases")

##### Coalescent Exponential only######
path <- "../XMLs/CoalExp/Runs"

# This is 25/26
files <- list.files(path, pattern = ".*2526.*.log", recursive = TRUE, full.names = TRUE)
ontario2526 <- beastLogAnalysis(files, "Ontario2526", diagPlotting = FALSE, plotting = FALSE, burnInPeriod = 2e6)
growthRateEstimates <- ontario2526$Summarized$Ontario2526 |> filter(Variable == "growthRate") |> select(Mean, starts_with("HPD"))
# Let's calculate R0 now!
R0_2526 <- growthRatetoR0(growthRateEstimates, 3.6, 1.6)

# This is 26/27
files <- list.files(path, pattern = ".*2627.*.log", recursive = TRUE, full.names = TRUE)
ontario2627 <- beastLogAnalysis(files, "Ontario2627", diagPlotting = FALSE, plotting = FALSE, burnInPeriod = 2e6)
growthRateEstimates <- ontario2627$Summarized$Ontario2627 |> filter(Variable == "growthRate") |> select(Mean, starts_with("HPD"))
# Let's calculate R0 now!
R0_2627 <- growthRatetoR0(growthRateEstimates, 3.6, 1.6)

coalescentResults <- bind_rows(R0_2526, R0_2627) |> mutate(Start = c(as.Date("2025-08-01"), as.Date("2026-08-01")),
                                      End = c(as.Date("2026-07-31"), as.Date("2026-10-09")))

coalescentResults

### BDMM Analysis ####
path <- "../BeastResults/"

files <- list.files(path, pattern = "HAAll.*log.gz", recursive = TRUE, full.names = TRUE)
h1BDMM <- beastLogAnalysis(files, "H1N1_BDMM", diagPlotting = FALSE, plotting = FALSE, burnInPeriod = 1e7)

medOrigin <- h1BDMM$Summarized$H1N1_BDMM |>
  filter(grepl("origin", Variable)) |>
  pull(Median)
endTimes <- h1BDMM$Summarized$H1N1_BDMM |>
  filter(grepl("Re.*endtime", Variable)) |>
  mutate(Variable = gsub("_endtime", "", Variable))
steps <- h1BDMM$Summarized$H1N1_BDMM |> filter(grepl("^ReSP.*\\d(?!_endtime)", Variable, perl = TRUE))

otherRe <- bdmmStepParsing(medOrigin, endTimes, steps |> filter(grepl("Other", Variable)) |>
  mutate(Variable = gsub("_.*", "", Variable)), mrsds) |>
  mutate(Group = "Other")
D311Re <- bdmmStepParsing(medOrigin, endTimes, steps |> filter(grepl("D.3.1.1", Variable)) |>
  mutate(Variable = gsub("_.*", "", Variable)), mrsds) |>
  mutate(Group = "D.3.1.1")

BDMMHeight <- h1BDMM$Summarized[[1]] |>
  mutate(MRSD = mrsds) |>
  filter(Variable == "originBDMMPrime") |>
  mutate(Median = MRSD - Median, HPDLo = MRSD - HPDLo, HPDHi = MRSD - HPDHi) |>
  mutate(Median = date_decimal(Median), HPDLo = date_decimal(HPDLo), HPDHi = date_decimal(HPDHi)) |>
  select(HPDLo, HPDHi)

# Plotting the results
finalStep <- D311Re |> bind_rows(otherRe) |> group_by(Group) |> filter(Date == max(Date))

write.table(D311Re |> bind_rows(otherRe), "../Results/ModelledRt.tab", quote = FALSE, row.names = FALSE, sep = "\t")


bdmmLegend <- legendGrob(names(beastColours[-2]), hgap = 0.75, vgap = 0.75,
  pch = 15, gp = gpar(col = beastColours[-2], cex = 3/4), ncol = 2)

epiNow2Legend <- legendGrob("EpiNow2", hgap = 0.75, vgap = 0.75,
  pch = 15, gp = gpar(col = "blue", cex = 3/4), ncol = 2)

bdmmPlot <- D311Re |>
  bind_rows(otherRe) |>
  ggplot(aes(x = Start, xend = End, xmin = Start, xmax = End, y = Median,
    ymin = HPDLo, ymax = HPDHi, colour = Group, fill = Group)) +
  scale_x_date(limits = c(as.Date("2024-07-01"), NA), breaks = breaks_pretty(n = 10)) +
  scale_y_continuous(breaks = extended_breaks(n = 5)) +
  scale_fill_manual(values = beastColours) +
  scale_colour_manual(values = beastColours) +
  geom_hline(yintercept = 1, lty = 2) +
  geom_ribbon(data = epiNow2Rt, aes(x = date, ymin = HPDLo, ymax = HPDHi),
    inherit.aes = FALSE, fill = "skyblue", alpha = 0.25) +
  geom_rect(colour = NA, alpha = 0.25) +
  geom_step() +
  geom_line(data = epiNow2Rt, aes(x = date, y = Median),
    inherit.aes = FALSE, colour = "blue") +
  geom_segment(data = finalStep) +
  ylab(TeX("$R_t$")) +
  xlab("Date") +
  guides(fill = guide_none(), colour = guide_none(),
    custom = guide_custom(bdmmLegend, title = "BDMM-Prime", order = 1),
    custom = guide_custom(epiNow2Legend, title = "EpiNow2", order = 2))

# Plotting the infections
files <- list.files(path, pattern = "*traj*", recursive = TRUE, full.names = TRUE)
BDMMTraj <- bdmmTrajectoryParsing(files, 2.19, mrsds, burnin = 1e7)

BDMMTraj$summarized |>
  filter(grepl("N", Variable)) |>
  filter(grepl("N", Variable)) |>
  separate(Variable, into = c("DELETE", "Strain")) |>
  select(-DELETE) |>
  mutate(Strain = ifelse(Strain == 0, "D.3.1.1", "Other")) |>
  select(Strain, Age, low, med, hi) |>
  write.table("Results/ModelledInfections.tab", quote = FALSE, row.names = FALSE, sep = "\t")

trajPlotLog <- BDMMTraj$summarize |>
  filter(grepl("N", Variable)) |>
  separate(Variable, into = c("DELETE", "Strain")) |>
  select(-DELETE) |>
  mutate(Strain = ifelse(Strain == 0, "D.3.1.1", "Other")) |>
  ggplot(aes(x = Age, y = med, ymin = low, ymax = hi, fill = Strain, colour = Strain)) +
  geom_ribbon(alpha = 0.25, colour = NA) +
  geom_line() +
  geom_ribbon(data = epiNow2Reported, aes(x = date, ymin = HPDLo, ymax = HPDHi),
    inherit.aes = FALSE, fill = "skyblue", alpha = 0.25) +
  geom_line(data = epiNow2Reported, aes(x = date, y = Median),
    inherit.aes = FALSE, colour = "blue") +
  ylab("Modelled\nInfections") +
  xlab("Date") +
  scale_x_date(limits = c(as.Date("2024-07-01"), NA), breaks = breaks_pretty(n = 10), date_labels = "%b %Y") +
  scale_y_log10(labels = label_comma(), guide = "axis_logticks") +
  scale_fill_manual(values = beastColours) +
  scale_colour_manual(values = beastColours) 

birthsPlot <- BDMMTraj$summarize |>
  filter(grepl("B", Variable)) |>
  separate(Variable, into = c("DELETE", "From", "To")) |>
  select(-DELETE) |>
  mutate(From = ifelse(From == 0, "D.3.1.1", "Other")) |>
  mutate(To = ifelse(To == 0, "D.3.1.1", "Other")) |>
  rename(Strain = From) |>
  select(-To) |> 
  ggplot(aes(x = Age, y = med, ymin = low, ymax = hi, fill = Strain, colour = Strain)) +
  geom_ribbon(alpha = 0.25, colour = NA) +
  geom_line() +
  geom_ribbon(data = epiNow2Births, aes(x = date, ymin = HPDLo, ymax = HPDHi),
    inherit.aes = FALSE, fill = "skyblue", alpha = 0.25) +
  geom_line(data = epiNow2Births, aes(x = date, y = Median),
    inherit.aes = FALSE, colour = "blue") +
  ylab("New\nInfections") +
  xlab("Date") +
  scale_x_date(limits = c(as.Date("2024-07-01"), NA), breaks = breaks_pretty(n = 10), date_labels = "%b %Y") +
  #scale_y_log10(labels = label_comma(), guide = "axis_logticks") +
  scale_fill_manual(values = beastColours) +
  scale_colour_manual(values = beastColours) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

ggarrange(bdmmPlot + theme(axis.title.x = element_blank(), axis.text.x = element_blank()),
  trajPlotLog + theme(axis.title.x = element_blank(), axis.text.x = element_blank()),
  birthsPlot, common.legend = TRUE, legend = "bottom", labels = "auto", align = "hv", nrow = 3)
ggsave("../Figures/BDMM.svg", width = 9, height = 6)

# Load required libraries
library(ggplot2)
library(ggnewscale)
library(ggtree)
library(ggridges)
theme_set(theme_classic())
update_theme(legend.position = "bottom", legend.title.position = "top")
library(MASS)
library(treeio)
library(tidytree)
library(dplyr)
library(tidyr)
library(tibble)
library(ggpubr)
library(lubridate)
library(scales)
library(ape)
library(phangorn)
library(phytools)
library(broom)
library(TreeDist)
library(pbapply)
library(ggrepel)
library(grid)
library(coda)
library(stringr)
library(latex2exp)
library(here)

#setwd("Scripts")

source(here("Scripts/SharedFunctions.R"))

### Functions ###
# Beast functions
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

neCalculatorSkyGrid <- function(beastOut, mrsd, fileID) {
    if (!any(c(exists("beastOut"), exists("dates")))) {
      stop("Missing an argument!")
    }
    # Running the BeastLogParser
    combinedLogs <- beastOut$LogFiles[[1]]

    #### Here's where I attempt to get the skyline results
    # Getting the dates sorted out
    # ReSummarized <- lapply(partitionNames, function(protein){ # Now we need to do this for every partition
    cat(paste0("Getting the estimated population sizes \n"))
    #datesProt <- dates |> filter(Partition == protein)

    cat("Getting the dates and skygrid log size\n")
    # Finding the origin and getting the dates
    originLoc <- combinedLogs[, grepl("age.root.", colnames(combinedLogs))] |> as.matrix()

    originDate <- median(originLoc) # This will be used to give us a rough estimate of the intervals
    skygridPopSize <- combinedLogs[, grepl("logPopSize", colnames(combinedLogs))] |> as.matrix()
    cutOff <- combinedLogs[, grepl("skygrid.cutOff", colnames(combinedLogs))] |>
      unlist() |>
      unique() # What's our oldest point?
    skygridSize <- ncol(skygridPopSize) # How many points are we working with?

    cat("Getting the Skyline Grid ready\n")
    datesGrid <- seq(to = mrsd - cutOff, from = mrsd, length.out = skygridSize) # Need to go from most recent to oldest

    cat("Summarizing the results\n")
    skygridPopSizeMCMC <- skygridPopSize |>
      apply(MARGIN = 2, exp) |>
      as.mcmc() # Converting to real values

    neSummarized <- tibble(
      Date = datesGrid,
      Mean = skygridPopSizeMCMC |> as_tibble() |> sapply(mean),
      Median = skygridPopSizeMCMC |> as_tibble() |> sapply(median),
      HPDLo95 = HPDinterval(skygridPopSizeMCMC)[, 1],
      HPDHi95 = HPDinterval(skygridPopSizeMCMC)[, 2],
      HPDLo99 = HPDinterval(skygridPopSizeMCMC, prob = 0.99)[, 1],
      HPDHi99 = HPDinterval(skygridPopSizeMCMC, prob = 0.99)[, 2],
      HPDLo80 = HPDinterval(skygridPopSizeMCMC, prob = 0.80)[, 1],
      HPDHi80 = HPDinterval(skygridPopSizeMCMC, prob = 0.80)[, 2])

    cat("Putting in the tMRCA so that it replicates what we're seeing in Tracer\n")
    tmp <- neSummarized[nrow(neSummarized), ]
    tmp$Date <- originDate
    neSummarized[nrow(neSummarized) + 1, ] <- tmp

    #write.table(neSummarized, paste0("../Results/", fileID, "_NeSkyGrid.tab"), sep = "\t", quote = FALSE, row.names = FALSE)
    neSummarized$Protein <- fileID

    neSummarized

}

# Phylo Functions
inferNodeStates <- function(aceFit, tipStates, minProb = 0.8) {
	levelsAA <- colnames(aceFit$lik.anc)

	# Tips are known (prob = 1); internal nodes use the ancestral likelihoods
	tipProbs <- sapply(levelsAA, function(s) as.numeric(tipStates == s))
	allProbs <- rbind(tipProbs, aceFit$lik.anc) # rows 1..nTips = tips, then internal nodes

	tibble(
		node = seq_len(nrow(allProbs)),
		state = levelsAA[max.col(allProbs, ties.method = "first")],
		prob = apply(allProbs, 1, max)
	) |>
		mutate(state = if_else(prob >= minProb, state, NA_character_))
}

findStateChanges <- function(aceFit, tree, tipStates, minProb = 0.8) {
	nodeStates <- inferNodeStates(aceFit, tipStates, minProb)

	tree$edge |>
		as_tibble(.name_repair = ~ c("parent", "node")) |>
		left_join(nodeStates, by = "node") |>
		left_join(nodeStates, by = c("parent" = "node"), suffix = c("", "Parent")) |>
		filter(state != stateParent, prob >= minProb, probParent >= minProb) |>
		mutate(change = paste0(stateParent, "→", state))
}

### Loading in the metadata ####
metadataLoc <- sapply(c("NextcladeRuns/HA20261127/NextcladeOut/nextclade.tsv",
  "Metadata/DatesOnly20261127.txt",
  "Metadata/Vaccines.tab"), here)
sharedMetadata <- createSharedMetadata(metadataLoc[1], metadataLoc[2], metadataLoc[3])

### Loading in the Beast data ####
beastPhylo <- read.beast(here("XMLs/Skygrid/Runs/MCCTree.nexus"))

beastPhylo@phylo$tip.label <- normalizeGenomeNames(beastPhylo@phylo$tip.label)
metadataFiltered <- sharedMetadata$metadata |>
  filter(Genome %in% beastPhylo@phylo$tip.label) |>
  mutate(cladePlot = ifelse(clade == "D.3.1.1", "D.3.1.1", "Other"))

mrsd <- metadataFiltered$CollectionDate |> as.Date() |> max()

plottedTree <- ggtree(beastPhylo, right = TRUE, mrsd = mrsd) %<+% metadataFiltered +
  theme_tree2() +
  geom_rootedge(0.5) +
  # geom_treescale(linesize = 1, offset = 2) +
  geom_tippoint(aes(color = factor(cladePlot))) + # Color tips by year
  # geom_nodelab(size = 2) +
  scale_colour_manual(values = beastColours, "Subclade") +
  scale_x_continuous(breaks = breaks_pretty(10)) +
  guides(colour = guide_legend(nrow = 2, title.vjust = 0.5, title.hjust = 0.5)) +
  theme(legend.position = "bottom", legend.title.position = "top")

### Calculating the skygrd results
path <- here("XMLs/Skygrid/Runs/")

# Getting the data sorted out
files <- list.files(path, pattern = ".*.log.gz", recursive = TRUE, full.names = TRUE)
h1Beast <- beastLogAnalysis(files, "H1N1", diagPlotting = FALSE, plotting = FALSE, burnInPeriod = 2e6)
h1NeWGS <- neCalculatorSkyGrid(h1Beast, mrsd = decimal_date(mrsd), fileID = "H1N1")


### Now to do the ARC analysis
beastTree <- beastPhylo@phylo

# We also want to pull out the ASR for 139 and 155. Primarily, we're looking for nodes with changes in them
# First, we need to read in the AA alignment
stem <- here("NextcladeRuns/HA20261127/")
sequenceFile <- paste(stem, "HA_3SDs_FinalBeastAlignment.faa", sep = "/")

aaMat <- readAA(file = sequenceFile, bin = FALSE) |>
    select(-Genome) |>
    as.matrix()
colnames(aaMat) <- gsub(".*:", "", colnames(aaMat))

filteredaaMat <- aaMat |>
    as.data.frame() |>
    select(`139`, `155`) |>
    mutate(Sample = rownames(aaMat) |> normalizeGenomeNames(),
      UnNormSample = rownames(aaMat)) |>
    filter(Sample %in% metadataFiltered$Genome)

write.table(filteredaaMat, "../ConstellationsInfo.tab", sep = "\t", quote = FALSE)

# Now let's perform the ASR for these two sites

# ace() matches states to tips by position, so order the states to beastTree's tip order
tipOrder <- match(beastTree$tip.label, filteredaaMat$Sample)
state139 <- filteredaaMat$`139`[tipOrder] |> factor(levels = c("A", "D", "N", "T"))
state155 <- filteredaaMat$`155`[tipOrder] |> factor(levels = c("G", "E"))
names(state139) <- names(state155) <- beastTree$tip.label

ace139 <- ace(x = state139, phy = beastTree, type = "discrete", model = "ER")
ace155 <- ace(x = state155, phy = beastTree, type = "discrete", model = "ER")

# Finds branches where the most likely state differs between parent and child.
# Only calls a change when both ends have probability >= minProb.
# I'm only interested in the chagnes that appear in the nodes, so we need to filer the rest out
changes139 <- findStateChanges(ace139, beastTree, state139, minProb = 0.8) |>
  filter(node > Ntip(beastTree))
changes155 <- findStateChanges(ace155, beastTree, state155, minProb = 0.8) |>
  filter(node > Ntip(beastTree))

print(changes139 |> count(change))
print(changes155 |> count(change))

# Now let's read in the constellations!

# Looking at constellations
constellationCount <- aaMat |>
    as.data.frame() |>
    select(`139`, `155`) |>
    mutate(Sample = normalizeGenomeNames(rownames(aaMat))) |>
    left_join(sharedMetadata$metadata |>
          select(Genome, Season, CladeDesignation, CollectionDate),
          by = c("Sample" = "Genome")) |>
    filter(!is.na(Season), !grepl("Vaccine", CladeDesignation)) |>
    mutate(PlotDate = floor_date(CollectionDate, unit = "month")) |>
    mutate(`139` = paste0(139, ":", `139`), `155` = paste0(155, ":", `155`)) |>
    unite("Constellation", c(`139`, `155`), sep = ";") |>
    group_by(Constellation, PlotDate) |>
    count(name = "Genomes") |>
    group_by(PlotDate) |>
    mutate(Proportion = Genomes / sum(Genomes))

sumCountsGenomes <- constellationCount |> group_by(PlotDate) |> summarize(Genomes = sum(Genomes))

constColours <- c("black", "grey80", "red", "pink", "forestgreen", "lightgreen") |>
    `names<-`(constellationCount |> pull(Constellation) |> unique())

constPlot <- constellationCount |> ggplot(aes(x = PlotDate, y = Proportion, fill = Constellation)) +
    geom_bar(stat = "identity", position = "stack") +
    geom_text(data = sumCountsGenomes, colour = "black",
        inherit.aes = FALSE, mapping = aes(x = PlotDate, y = 1.1, label = Genomes)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.25)) +
    scale_x_datetime(labels = scales::date_format("%b %Y"), date_breaks = "3 months") +
    scale_fill_manual(values = constColours) +
    xlab("")

# Single tree: tips coloured by constellation (same colours as constPlot),
# with state changes at both sites marked on the branches (shape = site)
tipConstellations <- filteredaaMat |>
    mutate(Constellation = paste0("139:", `139`, ";155:", `155`)) |>
    select(label = Sample, Constellation)

# Combine high-confidence ancestral states at both sites for every tree node.
nodeConstellations <- inferNodeStates(ace139, state139, minProb = 0.8) |>
    transmute(node, state139 = state) |>
    left_join(
        inferNodeStates(ace155, state155, minProb = 0.8) |>
            transmute(node, state155 = state),
        by = "node"
    ) |>
    mutate(
        Constellation = if_else(
            !is.na(state139) & !is.na(state155),
            paste0("139:", state139, ";155:", state155),
            NA_character_
        )
    ) |>
    select(node, Constellation)

# One row per change
allChanges <- bind_rows(
    changes139 |> mutate(Site = "139"),
    changes155 |> mutate(Site = "155")
    ) |>
    mutate(changeLabel = paste(Site, change)) |>
    select(node, Site, changeLabel)

# MRCA node of all D.3.1.1 tips, used to place the clade bar and label
d311Tips <- metadataFiltered |>
    filter(clade == "D.3.1.1", Genome %in% beastTree$tip.label) |>
    pull(Genome)
d311Node <- getMRCA(beastTree, d311Tips)
# If D.3.1.1 is paraphyletic, the MRCA spans extra tips; report so this can be checked
message(
  "D.3.1.1: ", length(d311Tips), " tips; MRCA node spans ",
  length(Descendants(beastTree, d311Node, type = "tips")[[1]]), " tips"
)

stateChangeTree <- ggtree(beastPhylo, right = TRUE, mrsd = mrsd, as.Date = TRUE) %<+% tipConstellations +
    theme_tree2() +
    geom_rootedge(60) + # This is in number of days!
    #geom_treescale(linesize = 1, offset = 2) +
    geom_tippoint(aes(colour = Constellation)) +
    scale_colour_manual(values = constColours) +
    guides(colour = guide_none()) +
    new_scale_colour() +
    # Label only internal nodes where a high-confidence site change was identified.
    geom_nodepoint(aes(colour = if_else(posterior >= 0.9, "≥ 90%",
      if_else(posterior >= 0.5, "≥ 50%", NA))), shape = 15)  +
    scale_colour_manual(values = c("≥ 90%" = "black", "≥ 50%" = "grey50"), "Posterior", na.value = NA) +
    geom_label_repel(
      data = \(d) inner_join(d, allChanges, by = "node"),
      aes(x = x, y = y, label = changeLabel), size = 2.5, max.overlaps = Inf
    ) +
    scale_x_date(breaks = breaks_pretty(n = 10), date_labels = "%b %Y") +
    guides(colour = guide_none(), shape = guide_none()) +
    theme(legend.position = "bottom", legend.title.position = "top")

#ggsave("../Figures/StateChanges.svg", stateChangeTree, width = 9, height = 8, bg = "white")

# Now to make a single legend grob
constLegend <- legendGrob(names(constColours), hgap = 0.75, vgap = 0.75,
                           pch = 22,
			   gp = gpar(col = NA, fill = constColours,  cex = 3 / 4), nrow = 2)

posteriorLegend <- legendGrob(c("≥ 90%", "≥ 50%"), hgap = 0.75, vgap = 0.75,
                           pch = 15,
			   gp = gpar(col = c("black", "grey50"),  cex = 3 / 4), nrow = 2)

# Let's pull out the timing of those nodes with shifts in 139 and 155.

skygridCols <- as_tibble(beastPhylo) |>
  filter(node %in% allChanges$node) |>
  left_join(nodeConstellations, by = "node") |>
  unnest_wider(col = "height_0.95_HPD", names_sep = c("_")) |>
  mutate(Date = date_decimal(decimal_date(mrsd) - height),
    DateHi = date_decimal(decimal_date(mrsd) - height_0.95_HPD_1),
    DateLo = date_decimal(decimal_date(mrsd) - height_0.95_HPD_2),
  ) |>
  select(node, DateLo, Date, DateHi, Constellation) |>
  left_join(allChanges, by = "node")

skygridCols |> write.table(here("Results/StateChanges.tab"), sep = "\t", row.names = FALSE, quote = FALSE)

# Plotting the results
skygridPlot <- h1NeWGS |>
	mutate(Date = as.Date(date_decimal(Date))) |>
	ggplot(aes(x = Date, y = Median, ymin = HPDLo95, ymax = HPDHi95)) +
	geom_rect(data = skygridCols, inherit.aes = FALSE, aes(xmin = DateLo, xmax = DateHi, ymin = -Inf, ymax = Inf, fill = Constellation), show.legend = TRUE, alpha = 0.5) +
	geom_vline(data = skygridCols, inherit.aes = FALSE, aes(xintercept = Date, colour = Constellation),
	   show.legend = TRUE, lty = 2) +
	geom_ribbon(alpha = 0.25, colour = NA, fill = "grey50") +
	geom_line(colour = "black") +
  scale_x_date(breaks = breaks_pretty(n = 10), date_labels = "%b %Y") +
  scale_fill_manual(values = constColours) +
  scale_colour_manual(values = constColours) +
	theme(axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1)) +
	ylab(TeX("$N_e$")) +
	xlab("Date")

ggarrange(
  stateChangeTree + guides(shape = guide_none(), colour = guide_none(), fill = guide_none(), custom = guide_custom(posteriorLegend, title = "Node Posterior"), custom = guide_custom(constLegend, title = "Constellation"))
  ,
    ggarrange(constPlot, skygridPlot, labels = c("b", "c"), align = "hv", common.legend = TRUE, legend = "none", ncol = 2),
    labels = c("a", ""), align = "hv", common.legend = TRUE, legend = "bottom", ncol = 1, heights = c(2, 1))
ggsave(here("Figures/Fig1.svg"), width = 12, height = 9)

### Looking at NA now ####
beastPhylo <- read.beast(here("XMLs/Skygrid/Runs/MCCTreeNA.nexus"))

beastPhylo@phylo$tip.label <- normalizeGenomeNames(beastPhylo@phylo$tip.label)
metadataFiltered <- sharedMetadata$metadata |>
  filter(Genome %in% beastPhylo@phylo$tip.label) |>
  mutate(cladePlot = ifelse(clade == "D.3.1.1", "D.3.1.1", "Other"))

mrsd <- metadataFiltered$CollectionDate |> as.Date() |> max()

# Now we need to make sure all of the SHL labels are the same so that we can compare the constellations
naToHaShl <- read.delim(here("RawData/SHL/SHLDatesNice.tab"), header = FALSE, col.names = c("Strain", "HASeg", "NASeg", "Date")) |>
  pull(HASeg, name = NASeg)

tip.label(beastPhylo@phylo) <- sapply(tip.label(beastPhylo@phylo), function(x) {
  if_else(x %in% names(naToHaShl), naToHaShl[x], x)
}) |> unname()

### Calculating the skygrd results
path <- here("XMLs/Skygrid/Runs/")

# Getting the data sorted out
files <- list.files(path, pattern = ".*NA.*.log.gz", recursive = TRUE, full.names = TRUE)
naBeast <- beastLogAnalysis(files, "H1N1", diagPlotting = FALSE, plotting = FALSE, burnInPeriod = 2e6)
naNeWgs <- neCalculatorSkyGrid(naBeast, mrsd = decimal_date(mrsd), fileID = "H1N1")

# Now we need to make sure all of the SHL labels are the same so that we can compare the constellations
naPhylo <- ggtree(beastPhylo, right = TRUE, mrsd = mrsd, as.Date = TRUE) %<+% tipConstellations +
    theme_tree2() +
    geom_rootedge(60) + # This is in number of days!
    #geom_treescale(linesize = 1, offset = 2) +
    geom_tippoint(aes(colour = Constellation)) +
    scale_colour_manual(values = constColours, na.value = "skyblue") +
    guides(colour = guide_none()) +
    new_scale_colour() +
    # Label only internal nodes where a high-confidence site change was identified.
    geom_nodepoint(aes(colour = if_else(posterior >= 0.9, "≥ 90%",
      if_else(posterior >= 0.5, "≥ 50%", NA))), shape = 15)  +
    scale_colour_manual(values = c("≥ 90%" = "black", "≥ 50%" = "grey50"), "Posterior", na.value = NA) +
    scale_x_date(breaks = breaks_pretty(n = 10), date_labels = "%b %Y") +
    guides(colour = guide_none(), shape = guide_none()) +
    theme(legend.position = "bottom", legend.title.position = "top")

skygridPlot <- naNeWgs |>
	mutate(Date = as.Date(date_decimal(Date))) |>
	ggplot(aes(x = Date, y = Median, ymin = HPDLo95, ymax = HPDHi95)) +
	geom_rect(data = skygridCols, inherit.aes = FALSE, aes(xmin = DateLo, xmax = DateHi, ymin = -Inf, ymax = Inf, fill = Constellation), show.legend = TRUE, alpha = 0.5) +
	geom_vline(data = skygridCols, inherit.aes = FALSE, aes(xintercept = Date, colour = Constellation),
    show.legend = TRUE, lty = 2) +
	geom_ribbon(alpha = 0.25, colour = NA, fill = "grey50") +
	geom_line(colour = "black") +
  scale_x_date(breaks = breaks_pretty(n = 10), date_labels = "%b %Y") +
  scale_fill_manual(values = constColours) +
  scale_colour_manual(values = constColours) +
	theme(axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1)) +
	ylab(TeX("$N_e$")) +
	xlab("Date")

ggarrange(
  naPhylo + guides(shape = guide_none(), colour = guide_none(), fill = guide_none(), custom = guide_custom(posteriorLegend, title = "Node Posterior"), custom = guide_custom(constLegend, title = "HA Constellation"))
  ,
    skygridPlot, labels = c("a", "b"), align = "hv", common.legend = TRUE, legend = "bottom", ncol = 1, heights = c(2, 1))
ggsave(here("Figures/NAPhylo.svg"), width = 9, height = 6)

#!/usr/bin/env Rscript

# Setting up the script
args <- commandArgs(trailingOnly = T)

if(length(args) == 2){
		tree <- args[1]
		output <- args[2]
}else if(length(args) == 3){
		setwd(args[1])
		tree <- args[2]
		output <- args[3]
} else if(length(args) < 2){
	cat("Usage: ./TreeLengths.R <CWD*> <Nexus file> <OutputFileStem>\n*Optional variable\n")
	stop("Please provide the required options",call. = F)
}

scriptFile <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
scriptDirectory <- if(length(scriptFile)) dirname(normalizePath(sub("^--file=", "", scriptFile[1]))) else getwd()
source(file.path(scriptDirectory, "SharedFunctions.R"))

# Taking care of the packages
packages <- c("fitdistrplus", "ggplot2", "dplyr", "purrr", "tidyr", "phangorn")
install.packages(setdiff(packages,rownames(installed.packages())))

suppressMessages(library(fitdistrplus))
suppressMessages(library(dplyr))
suppressMessages(library(tidyr))
#library(ggplot2)
#library(treeio)
#library(ggpubr)
suppressMessages(library(ape))
suppressMessages(library(phangorn))
#suppressMessages(library(phytools))
suppressMessages(library(ggtree))

# Reading in the tree
tree <- read.nexus(tree)
tree <- midpoint(tree)

# Let's get the tree lengths!
phyloData <- as_tibble(tree) 

internalNodes <- phyloData |> filter(node > Ntip(tree)) |> pull(node)
externalNodes <- phyloData |> filter(node <= Ntip(tree)) |> pull(label, name = node)
phyloData <- phyloData |> left_join(internalNodeCounts(tree, internalNodes, externalNodes))

# Fitting the branch lengths to an exponential distribution. is.na is being used to catch odd branches
branchLengths <- phyloData |> filter(!is.na(branch.length)) |> pull(branch.length)
expFit <- fitdist(data = branchLengths, distr = "exp")

# Now to perform the filtering
filtLevel <- qexp(0.9995, expFit$estimate) # Want to be very conservative here!
treeData <- phyloData |> mutate(filtered = ifelse(branch.length > filtLevel & numInternal <= 2,"Filtered", "Kept"))

# Plotting the tree with our filtered tips/nodes # requires that you have ggtree installed!
ggtree(tree, right = T) %<+% treeData +
	theme_tree() +
	geom_rootedge(rootedge = 1e-3) +
	geom_treescale(linesize = 1, offset = 2) +
	geom_tippoint(aes(colour = filtered)) +
	geom_nodepoint(aes(colour = filtered), shape = 2) +
	scale_colour_manual(values = c("Filtered" = "red", "Kept" = NA), "Filtered")

ggsave("FilteredTreeTips.svg", width = 9, height = 6)

# Saving the filtered tips
treeData |> filter(filtered == "Filtered") |> pull(descTips) |> 
	strsplit(";") |> unlist() |> unique() |>
	write.table(paste0(output, "LengthFilteredTips.list"), quote = F, row.names = F, col.names = F)


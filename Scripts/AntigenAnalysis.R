library(lubridate)
library(scales)
library(grid)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
theme_set(theme_classic())
update_theme(legend.position = "bottom", legend.title.position = "top")
library(gtools)
library(svglite)
library(phangorn)
library(emmeans)
library(glmmTMB)
library(broom.mixed)

#setwd("Scripts")

source("SharedFunctions.R")

##### Functions #####
pEpitopeExtraction <- function(aaMat, importSites, cladeList) {
  antigens <- importSites$Antigen |> unique()

  antigensList <- sapply(antigens[which(antigens != "RBS")], function(x) {
    importSites |>
      filter(grepl(x, Antigen)) |>
      pull(position)
  }) # Excluding RBS

  # Calculating the pEpitope distances
  pEpitopeComps <- pEpitopeComparison(aaMat, antigensList) |>
    mutate(StartClade = cladeList[Start] |> unlist(), EndClade = cladeList[End] |> unlist())

  vaccinesOnly <- pEpitopeComps |>
    mutate(across(contains("Clade"), ~ gsub("Vaccine_", "", .x))) |>
    filter(grepl("^20", EndClade) | grepl("^20", StartClade), !grepl("^unas", StartClade), !grepl("^unas", EndClade))

  reformattedPairwise <- vaccinesOnly |>
    filter(grepl("^20", StartClade)) |>
    bind_rows(
      vaccinesOnly |>
        filter(!grepl("^20", StartClade)) |>
        mutate(tmp = StartClade, StartClade = EndClade, EndClade = tmp) |>
        mutate(tmp = Start, Start = End, End = tmp) |>
        select(-tmp)
    ) |>
    rename(Vaccine = StartClade, Clade = EndClade) |>
    filter(!grepl("^20", Clade))

  list(vaccOnly = reformattedPairwise, all = pEpitopeComps)
}

readAA <- function(file = file.choose(), bin = TRUE, filt = NULL) {
  # from https://gist.github.com/shaunpwilkinson/2c4ded3c99a3fe8a08d01c8352bac012
  # Has been modified to create a dataframe if binary not requested.
  # Now also filters the positions for you if requested
  x <- readLines(file)
  namelines <- grepl("^>", x)
  f <- cumsum(namelines)
  res <- split(x, f)
  resnames <- sapply(res, function(s) s[1])
  resnames <- gsub("^>", "", resnames)
  resnames <- gsub("\\|.+", "", resnames)
  res <- lapply(res, function(s) paste0(s[-1], collapse = ""))
 
  # Filtering the positions
  if (length(filt) > 1) {
    res <- lapply(res, function(x) {
      resStrings <- strsplit(x, "") |> unlist()
      resStrings <- resStrings[filt] |> paste0(collapse = "")
      resStrings
    })
  }

  names(res) <- resnames
  if (bin) {
    res <- lapply(res, charToRaw)
    class(res) <- "AAbin"
    res
  }else {
    res <- lapply(res, function(x) {
      strsplit(x, "") |>
        unlist()
    }) |>
      bind_rows() |>
      t() |>
      as.data.frame()

    # Finally, this is going to make the parsing easier
    colnames(res) <- paste(gsub(rownames(res)[1], pattern = ".*_", replacement = ""), seq_len(ncol(res)), sep = ":")
    res$Genome <- gsub(":.*|(?<=Reference)_.*", "", rownames(res), perl = TRUE)

    # Now to convert this into a dataframe
    res

  }

}

fluAntigenAnalysis <- function(aaFile, antigenSites, nextStrainData, remove = "none") {
  # The old way made some very key mistakes. This is a fix....
  alignedAA <- readAA(aaFile, bin = FALSE)
  colnames(alignedAA)[1:(ncol(alignedAA) - 1)] <- 1:(ncol(alignedAA) - 1)

  # Removing constant sites so that it is akin to a VCF file
  rownames(alignedAA) <- alignedAA$Genome |> gsub(pattern = "-", replacement = "." )
  alignedAA <- alignedAA[, -which(colnames(alignedAA) == "Genome")]
  alignedAA <- alignedAA |> t()

  # Switching the / and - to .
  colnames(alignedAA) <- gsub("\\W", ".", colnames(alignedAA))

  # Removing excluded strains and monomorphicsites
  if (!("none" %in% remove)) {
    alignedAA <- alignedAA |> select(-contains(eval(remove)))
  }

  alignedAA <- alignedAA[apply(alignedAA, MARGIN = 1, function(x) length(unique(x)) > 1), ]

  # Filtering out the positions which are at least 10% gaps/unknown
  noGaps <- apply(alignedAA, MARGIN = 1, function(x) {
    y <- table(x) |> unlist()
    if (sum(c("X", "AB", "*", "-") %in% names(y))) {
      y <- y / sum(y)
      ind <- which(names(y) %in% c("X", "AB", "*", "-"))
      ifelse(sum(y[ind]) >= 0.1, FALSE, TRUE)
    } else {
      TRUE
    }
  })
  alignedAA <- alignedAA[noGaps, ]

  # Now we're going to figure out the allele distribution per site
  countPerSite <- alignedAA |>
    as.data.frame() |>
    mutate(position = as.numeric(rownames(alignedAA))) |>
    pivot_longer(-position, names_to = "Genome", values_to = "AA") |>
    left_join(antigenSites, relationship = "many-to-many") |>
    mutate(Antigen = replace(Antigen, is.na(Antigen), "Other")) |>
    left_join(nextStrainData, relationship = "many-to-many") |>
    mutate(position = as.numeric(position)) |>
    group_by(Season, CladeDesignation, Antigen, position) |>
    count(AA, name = "Genomes") |>
    pivot_wider(c(Antigen, position, AA),
		names_from = c(Season, CladeDesignation), values_from = Genomes, values_fill = 0) |>
    arrange(Antigen, position, AA) #|>
    #filter(Antigen != "Other")

  # Now, let's take a look at the glycosylation results
	glyco <- nextStrainData |>
    filter(Genome %in% colnames(alignedAA)) |>
    mutate(glycosylation = gsub("HA\\d:", "", glycosylation, perl = TRUE))

  # This groups the clades by their glycosylation site
	glyco <- glyco |>
    group_by(Season, CladeDesignation) |>
    count(glycosylation, name = "Genomes")

  # The glycosylation column is slightly problematic. This breaks it apart and makes it easier to understand
	tmp <- glyco$glycosylation |> sapply(function(x) {
					    x <- strsplit(x, ";") |> unlist()
					    site <- gsub(".*:", "", x)
					    names(site) <- gsub(":.*", "", x)
					    site <- site[mixedsort(names(site))]
					    site
						  }) |>
         bind_rows()

  # Merging the new columns together. A simple bind_cols is needed as we haven't changed the order of the rows
	glyco <- glyco |>
    bind_cols(tmp) |>
    select(-glycosylation) |>
    arrange(CladeDesignation, -Genomes)

  list("Vars" = alignedAA, "antigenDist" = countPerSite, "glycoSites" = glyco)
}

dateConverterOntario <- function(x) {
  dateSplit <- strsplit(x, " ") |> unlist()
  dateSplit[1] <- months[dateSplit[1]]
  paste(dateSplit[c(3, 1, 2)], sep = "-", collapse = "-")
}

calculateEllipses <- function(dat) {
  # Comes from https://stackoverflow.com/questions/30825387/getting-the-parameters-of-a-data-ellipse-produced-by-the-car-package-in-r
  ellInfo <- cov.wt(dat) # Getting the covariance matrix
  eigenInfo <- eigen(ellInfo$cov) # Need to calculate the eigen vectors
  lengths <- sqrt(eigenInfo$values * 2 * qf(0.95, 2, nrow(dat) - 1)) # How long are the eigenvectors for a 95%

  if (is.nan(lengths[2])) {
    warning("Not enough variablity for an ellipse. Preparing a line instead.\n b will be equal to 1e-6")
    lengths[2] <- 1e-6
  }

  # Angle calculation for the major axis
  angle <- atan2(eigenInfo$vectors[1, 2], eigenInfo$vectors[2, 2])

  angle <- -angle

  df <- data.frame("Centre_x" = ellInfo$center[1], "Centre_y" = ellInfo$center[2], "a" = lengths[1], "b" = lengths[2], "angle" = angle)
  # df <- data.frame("Centre" = ellInfo$center, "xmax" = xmax, "xmin" = xmin, "ymax" = ymax, "ymin" = ymin)
  # return(df)
}

pEpitopeComparison <- function(varMat, keySitesList) {
  if (.Platform$OS.type != "unix") {
    cat("This command uses awk to calculate the mean pEpitope distances due to Rs poor memory management.\n
		    Please figure out another way to do this if you're on Windows or MacOS.")
    cat("NB: It is possible to potentially run this function in MacOS if you've installed AWK via homebrew.\n")
    stop("Not running on a UNIX system")
  }

  # Filtering the key sites we're dealing with
  cat("Performing some filtering\n")
  antigenSiteCounts <- lapply(keySitesList, function(x) {
    length(x)
  })
  filteredKeySites <- lapply(keySitesList, function(x) {
    index <- x %in% colnames(varMat)
    x[index]
  })

  # Making the comparisons
  cat("Splitting up the sites\n")
  splitSites <- lapply(filteredKeySites, function(x) {
    mat <- varMat[, as.character(x)]
    listStrings <- apply(mat, MARGIN = 1, function(i) {
      paste0(i, collapse = "")
    })
    listStrings
  })

  # Now we need to check if any of these are X or -
  problematicSeqs <- lapply(splitSites, function(x) {
    names(x)[which(grepl("X|-", x))]
  }) |>
    unlist() |>
    unique()

  if (length(problematicSeqs) > 1) {
    cat(paste0("Identified ", length(problematicSeqs), " sequences with an X or -. Removing them from the analysis\n"))
    splitSites <- lapply(splitSites, function(x) {
      x[!(names(x) %in% problematicSeqs)]
    })
  }

  # Writing the sequences to the disk
  cat("Writing the strings to the disk\n")
  dir.create("TMP", showWarnings = FALSE)
  success <- sapply(names(splitSites), function(site) {
    write.table(splitSites[[site]] |> unlist(), quote = FALSE, file = paste0("TMP/", site, "_", antigenSiteCounts[[site]], ".txt"), col.names = FALSE)
  })

  cat("Calculating the mean pEpitope distance\n######################################\n")
  # Now to run the awk script which will make the comparisons
  system("./pEpitopeMeans.awk TMP/* | gzip > pEpitopeMeans.txt.gz", intern = FALSE)

  if (file.size("pEpitopeMeans.txt.gz") > 20) {
    cat("######################################\nReading in the pEpitope means\n")
    pEpitope <- read.table("pEpitopeMeans.txt.gz", header = FALSE, col.names = c("Start", "End", "CILo", "Mean", "CIHi", "Max"))

    cat("Cleaning up the unneeded files\n")
    system("rm -rf TMP pEpitopeMeans.txt.gz")
    pEpitope
  } else {
    e <- simpleError("The AWK script failed. Please check the error message above to figure out why.")
    tryCatch(stop(e), finally = system("rm -rf TMP pEpitopeMeans.txt.gz"))
  }
}

antigenicPCOA <- function(binaryAA, metadata) {
  # Calculating the distances
  cat("Calculating the distances. Could take a minute or two\n")
  distMat <- dist.ml(binaryAA, model = "FLU") # Calculating the AA distance

  # Performing the PCoA
  cat("Performing the PCoA. Will likely take longer than the distances\n")
  fit <- cmdscale(distMat, eig = TRUE, k = 4, add = TRUE)

  # Now making a tibble so that we have all the results in an easy format
  coord <- fit$points |> as_tibble()
  coord$Genome <- rownames(fit$points)

  # Including the metadata
  coord <- coord |> left_join(metadata)

  # We're also interested in the axis contributions
  contrib <- round(fit$eig / sum(fit$eig) * 100, 2)

  list(PCOA = coord, Contributions = contrib, distance = distMat)
}

lineageSummarizing <- function(pCoa, category) {

  # Looking at the regions
  byCategory <- pCoa |>
    filter(complete.cases(pCoa), !grepl("^20", CladeDesignation)) |>
    group_by(Season, across(any_of(category))) |>
    summarize(across(starts_with("V"), ~ mean(.x)))

  tmp <- pCoa |>
    filter(complete.cases(pCoa), !grepl("^20", CladeDesignation)) |>
    unite(groups, any_of(category), sep = "^") |>
    as.data.frame()

  categoryEllipses <- lapply(split.data.frame(tmp, tmp$groups), function(x) {
    if (nrow(x) < 10) {
      return(NA)
    }
    tmp <- calculateEllipses(x[, 1:2])

    tmp <- tmp |>
      mutate(Group = x$groups[1]) |>
      separate_wider_delim(cols = Group, names = category, delim = "^")
    tmp
  })
  categoryEllipses <- bind_rows(categoryEllipses[which(!is.na(categoryEllipses))])

  # Returning the results
  list("Averages" = byCategory, "Ellipses" = categoryEllipses)
}

h1n1VaccineForm <- function(x) {
  -1.19 * x + 0.53
}

plottingLegendHide <- theme(legend.position = "none") # Making it easy to hide the legend when needed

# Setting up some conversions here
months <- c(1:12)
names(months) <- c("January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December")

# Want to make sure that the vaccine strains stand out
seasonLegend <- legendGrob(names(seasonShapes), hgap = 0.75, vgap = 0.75,
                           pch = seasonShapes,
			   gp = gpar(col = "black", fill = "grey",  cex = 3 / 4), ncol = 2)

coloursLegend <- legendGrob(names(antigenColours), hgap = 0.75, vgap = 0.75,
                           pch = 21,
			   gp = gpar(col = "black", fill = antigenColours,  cex = 3 / 4), ncol = 2)

##### Let's load in the shared metadata and sequence annotations #######
sharedMetadata <- createSharedMetadata(
  "../NextcladeRuns/HA20261127/NextcladeOut/nextclade.tsv",
  "../Metadata/DatesOnly20261127.txt",
  "../Metadata/Vaccines.tab"
)
metadata <- sharedMetadata$metadata
dataSeq <- sharedMetadata$dataSeq

#### H1 Analysis ####
##### Metadata Info ####
stem <- "../NextcladeRuns/HA20261127/"

sequenceFile <- paste(stem, "HA_3SDs_FinalBeastAlignment.faa", sep = "/")

# Let's pull out the glycosylation sites and merge them with the antigenic sites
h1ImportSites <- read.csv("../Data/H1ImportantSitesV3.csv") |> # Carlock & Ross 2026 (DOI: 10.3389/fviro.1867727)
  as_tibble() |>
  rename(position = Position)

h1Results <- fluAntigenAnalysis(sequenceFile, h1ImportSites, metadata)

# noVars <- h1Results$antigenDist |> count(position, name = "Variants")  |> filter(Variants == 1) |> pull(position) |> unique()
write.csv(h1Results$antigenDist, file = "../Results/H1_SiteMuts.csv", row.names = FALSE, quote = FALSE)
write.csv(h1Results$glycoSites, file = "../Results/H1_Glyco.csv", quote = FALSE, row.names = FALSE)

aaMat <- readAA(file = sequenceFile, bin = FALSE) |>
  select(-Genome) |>
  as.matrix()
colnames(aaMat) <- gsub(".*:", "", colnames(aaMat))

# Looking at constellations
constellations <- aaMat |>
  as.data.frame() |>
  select(`139`,`155`) |>
  mutate(Sample = rownames(aaMat) |> gsub(pattern = "-", replacement = ".")) |>
  left_join(metadata |> select(Genome, Season, CladeDesignation, CollectionDate), by = c("Sample" = "Genome")) |>
  filter(!is.na(Season), !grepl("Vaccine", CladeDesignation)) |>
  mutate(PlotDate = floor_date(CollectionDate, unit = "month")) |>
  mutate(`139` = paste0(139, ":", `139`), `155` = paste0(155, ":", `155`)) |>
  unite("Constellation", c(`139`, `155`), sep = ";") 
constelationsVec <- constellations |> pull(Constellation, name = Sample)

constColours <- c("black", "grey80", "red", "pink", "forestgreen", "lightgreen") |>
  `names<-`(constellations |> pull(Constellation) |> unique() |> sort())

constLegend <- legendGrob(names(constColours), hgap = 0.75, vgap = 0.75,
  pch = 22, gp = gpar(col = NA, fill = constColours,  cex = 3 / 4), nrow = 2)

aaBinary <- readAA(file = sequenceFile, bin = TRUE, filt = h1ImportSites |> pull(position) |> unique())
names(aaBinary) <- gsub("/|-", ".", names(aaBinary))
aaBinary <- aaBinary[names(aaBinary) %in% metadata$Genome]

## Plotting
savedLegendCustom <- guides(
  custom = guide_custom(constLegend, title = "Constellation", order = 1),
  custom = guide_custom(seasonLegend, title = "Season", order = 2),
  colour = guide_none(), fill = guide_none(), lty = guide_none()
)

# Pulling out all of the clades so that we can do right the comparisons
cladesOnly <- dataSeq |>
  select(Genome, CladeDesignation) |>
  distinct()
row.names(cladesOnly) <- cladesOnly |>
  pull(Genome) |>
  gsub(pattern = "\\.", replacement = "-")
cladeList <- split(x = cladesOnly$CladeDesignation, f = rownames(cladesOnly))

##### Now to calculate the pEpitope values ####
h1ImportSitesMergedCA <- h1ImportSites |> mutate(Antigen = gsub("\\d", "", Antigen))

h1pEpi <- pEpitopeExtraction(aaMat, h1ImportSitesMergedCA, cladeList)

reformattedPairwiseRegions <- h1pEpi$vaccOnly |>
  mutate(Constellation = constelationsVec[End]) |>
  filter(!grepl("^20", Clade)) |>
  mutate(End = gsub("\\W", ".", End)) |>
  left_join(
    metadata |> select(Genome, Season, CollectionDate),
    by = c("End" = "Genome")
  ) |>
  mutate(Clade = gsub(".*_", "", Clade), Clade = if_else(Clade != "D.3.1.1", "Other", "D.3.1.1"))

# Now to look at the constellations
reformattedPairwiseConst <- reformattedPairwiseRegions |>
  separate(col = Constellation, into = c("139", "155"), sep = ";", remove = F) |>
  mutate(across(c(`139`, `155`), ~ gsub(".*:", "", .x)))  |>
  mutate(`139` = factor(`139`, levels = c("A", "D", "N", "T")),
    `155` = factor(`155`, levels = c("G", "E"))) |>
  #mutate(VE = h1n1VaccineForm(Max)) |>
  filter(Season == Vaccine)

# Calculating the glmmTMB model
h1pEpiResultsConst <- glmmTMB(Max + 1e-6 ~ `139` * `155` + (1 | Season), family = beta_family(), reformattedPairwiseConst)

tidiedResults <- tidy(h1pEpiResultsConst,conf.int = TRUE)

emmeansResults <- emmeans(h1pEpiResultsConst, ~ `155` * `139`)
estimatedDistanceConst <- emmeansResults  |>
  summary(type = "response") |>
  as_tibble() |>
  filter(!is.na(response)) |>
  mutate(
    vaccineEfficacyLower = h1n1VaccineForm(asymp.UCL),
    vaccineEfficacyUpper = h1n1VaccineForm(asymp.LCL),
    response = h1n1VaccineForm(response),
    SE = 1.19 * SE,
    asymp.LCL = vaccineEfficacyLower,
    asymp.UCL = vaccineEfficacyUpper
  ) |>
  select(-vaccineEfficacyLower, -vaccineEfficacyUpper)

estimatedDistanceConst |> write.table("../Results/VEResultsConst.tab", row.names = FALSE, quote = FALSE, sep = "\t")

#### Now, we're going to look for NAI sites! ####
stem <- "../NextcladeRuns/NA20261127/"

sequenceFile <- paste(stem, "NA_3SDs_FinalBeastAlignment.faa", sep = "/")

aaMat <- readAA(file = sequenceFile, bin = FALSE) |>
  select(-Genome) |>
  as.matrix()
colnames(aaMat) <- gsub(".*:", "", colnames(aaMat))

n1NAI <- read.csv("../Data/NAIH1N1.csv") |> as_tibble()  |>
	mutate(position = as.numeric(gsub("[^0-9]","", position))) |> 
	select(-c("Comments", "Amino.acid.substitution")) |> mutate(Antigen = "NAI")

n1NAIidentified <- aaMat[, colnames(aaMat) %in% n1NAI$position] |> as.data.frame() |>
  mutate(Genome = rownames(aaMat)) |>
  pivot_longer(-Genome, names_to = "position", values_to = "AA") |>
  mutate(position = as.numeric(position)) |>
  inner_join(n1NAI, by = c("position", "AA")) |>
  filter(grepl("RI|HRI", Oseltamivir) | grepl("RI|HRI", Zanamivir) | grepl("RI|HRI", Peramivir) | grepl("RI|HRI", Laninamivir)) |>
  left_join(metadata |>
    select(Genome, Season, CollectionDate, clade), by = c("Genome")) |>
  select(-Antigen)

write.table(n1NAIidentified, file = "../Results/NAIIdentified.tab", row.names = FALSE, quote = FALSE, sep = "\t")
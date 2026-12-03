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
library(xml2)
library(XML)

# Need to set the working directory!
#setwd("Scripts/")
#source("SharedFunctions.R")

# Functions

bdmmReSampXMLEdit <- function(xmlInput, df, traj = TRUE) {
	setParameterText <- function(valueNode, timeNode, parameterDF, valueColumn, defaultValue, states, fallbackPerInterval = states) {

		if (states > 2) {
			warning("Script was not tested with more than two states! Please inspect the XML
			to determine if the number of parameters increases linearly or exponentially.")

		}

		# Not every parameter has one value per trait (e.g. the sampling proportion may have a single
		# value per interval). Infer the number of values per interval from the template XML:
		# values = (changeTimes + 1 intervals) * valuesPerInterval.
		dimensionsValue <- as.integer(xml_attr(valueNode, "dimension"))
		dimensionsTime <- as.integer(xml_attr(timeNode, "dimension"))

		# Fallback if the template doesn't give usable dimensions. Callers can supply their own
		# (e.g. migration needs states * (states - 1) rates per interval).
		valuesPerInterval <- fallbackPerInterval
		if (length(dimensionsValue) == 1 && length(dimensionsTime) == 1 &&
			!is.na(dimensionsValue) && !is.na(dimensionsTime) &&
			dimensionsValue %% (dimensionsTime + 1) == 0) {
			valuesPerInterval <- dimensionsValue %/% (dimensionsTime + 1)
			message("There are a total number of ", valuesPerInterval, " values per interval")
		} else if (missing(fallbackPerInterval)) {
			warning("Could not infer values per interval from the template; using the number of traits (", states, ").")
		}

		# One extra interval (the oldest) is filled with the default value
		xml_set_attr(valueNode, "dimension", (nrow(parameterDF) + 1) * valuesPerInterval)
		xml_text(valueNode) <- paste(
			rep(c(parameterDF[[valueColumn]], defaultValue), valuesPerInterval),
			collapse = " "
		)
		xml_set_attr(timeNode, "dimension", nrow(parameterDF))
		xml_text(timeNode) <- paste(parameterDF$Height, collapse = " ")
	}

	# Let's extract the traits in case they're present
	traits <- xml_find_all(xmlInput, ".//typeTraitSet[starts-with(@id, 'typeTraitSet.t:')]")

	if(length(traits)) {
		numTraits <- xml_attr(traits, "value") |>
			strsplit(split = ",") |>
			lapply(function(x){gsub(pattern = ".*=", replacement = "", x)}) |>
			unlist() |>
			unique() |>
			length()
	} else {
		numTraits <- 1
	}

	# First, let's take care of the Re values
	reDF <- df |> filter(!(is.na(Re)))

	reNode <- xml_find_all(xmlInput, ".//parameter[starts-with(@id,'ReEpi.t:')]")
	timeNode <- xml_find_all(xmlInput, ".//parameter[starts-with(@id,'ReChangeTimesEpi.t:')]")

	# Set the Re values and change times
	cat("Setting up Re values\n")
	setParameterText(reNode, timeNode, reDF, "Re", "1.0", numTraits)

	# Now, let's take care of the Sampling rate
	cat("Setting up sampling values\n")
	samplingDF <- df |> filter(!(is.na(SampProp)))
	samplingNode <- xml_find_all(xmlInput, ".//parameter[starts-with(@id,'samplingProportionEpi.t:')]")
	timeNode <- xml_find_all(xmlInput, ".//parameter[starts-with(@id,'samplingProportionChangeTimesEpi.t:')]")
	setParameterText(samplingNode, timeNode, samplingDF, "SampProp", "0.1", numTraits)

	# Let's now check if there's a migration section!
	migrationNode <- xml_find_all(xmlInput, ".//parameter[starts-with(@id,'migrationRateEpi.t:')]")

	if (length(migrationNode) > 0) {
		migrationDF <- df |> filter(!(is.na(Migration)))
		timeNode <- xml_find_all(xmlInput, ".//parameter[starts-with(@id,'migrationRateChangeTimesEpi.t:')]")

		# Without a change-times node the migration rate is constant, so BEAST expects one interval.
		# Editing it would give more values than intervals (invalid XML), so leave the template as is.
		if (length(timeNode) > 0) {
			cat("Setting up migration values\n")
			# A rate matrix has n * (n - 1) off-diagonal rates per interval
			setParameterText(migrationNode, timeNode, migrationDF, "Migration", "1.0", numTraits,
				fallbackPerInterval = numTraits * (numTraits - 1))
		} else {
			cat("No migration change times in the template; leaving the migration rate unchanged\n")
		}
	}

	# If running BDMM prime, you'll likely want to ensure that the trajectory file is created. We're going to toggle it here:
	if (traj) {
		trajNode <- xml_find_all(xmlInput, ".//logger[starts-with(@id,'trajLogger')]")
		xml_set_attr(trajNode, "enableLogger", "true")
	}

	xmlInput
}

monthlyIntervals <- function(dates) {
	start <- dates |> max() # Want our youngest date to be at the top
	end <- dates |> min() |> floor_date(unit = "month") # Want the beginning of our last interval at the bottom
	x <- interval(end, start)

	# How many months are we dealing with?
	totMonth <- x / months(1) |> floor()

	# Getting the first partial period
	firstInt <- decimal_date(start) - decimal_date(floor_date(start, unit = "month"))

	# Getting all the months
	rangeOfmonths <- floor_date(start, unit = "month") - months(1:totMonth)

	heights <- c(firstInt, decimal_date(start) - decimal_date(rangeOfmonths))

	# Let's make future works easier by showing what this looks like with the dates attached!
	datesData <- data.frame(Date = date_decimal(decimal_date(start) - heights),
				Height = heights)

	datesData$Date <- datesData$Date |> round_date(unit = "day") |> date()

	datesData
}

heightPreparation <- function(fastaFile, metadata) {
	# Pulling out the samples present
	seqNames <- read.FASTA(fastaFile) |> names()

	# Now need to filter the data
	metadataFiltered <- metadata |> filter(Genome %in% seqNames)

	datesData <- monthlyIntervals(metadataFiltered$Date)
	datesData
}

seasonsCases <- function(date) {
  case_when(
    date < as.Date("2023-08-01") ~ "Vaccine",
    date <= as.Date("2023-07-31") ~ "2022/2023",
    date <= as.Date("2024-07-31") ~ "2023/2024",
    date <= as.Date("2025-07-31") ~ "2024/2025",
    date <= as.Date("2026-07-31") ~ "2025/2026",
    .default = "2026/2027"
  )
}

# Let's get the metadata loaded in
dates <- read.delim("../Metadata/DatesOnly20261127.txt", header = FALSE, col.names = c("Genome", "Date")) |>
	mutate(Date = as.Date(Date))

### Looking at H1 ####
fastaFile <- "../NextcladeRuns/HA20261127/HA_3SDs_FinalBeastAlignment.fasta"
includedSeqs <- read.FASTA(fastaFile) |> names()
dates <- dates |> filter(Genome %in% includedSeqs)

datesData <- heightPreparation(fastaFile, dates)

# Want to also read in the testing data so that we can callibrate the sampling proportions more accurately
testingData <- read.delim("../Data/TestingDataIAV.tab", header = TRUE) |>
	as_tibble() |>
	mutate(Date = mdy(Start.of.time.period), Season = seasonsCases(Date)) |>
	group_by(Season) |>
	summarize(Cases = sum(Total.number.of.positive.tests)) |>
	mutate(AscertainmentCorrection = Cases * 5) |>
	filter(Season %in% c("2025/2026", "2026/2027"))

samplingProp <- dates |>
	mutate(Season = seasonsCases(Date)) |>
	count(Season, name = "Sequenced") |>
	left_join(testingData) |>
	mutate(SampProp = Sequenced / AscertainmentCorrection,
		Date = as.Date(c("2025-08-01", "2026-08-01")))

# Now to edit the XML file
xmlInput <- read_xml("../XMLs/BDMM/HA_BDMM_NoKHS.xml")

heightsReChange <- datesData |>
	left_join(samplingProp |> select(Date, SampProp)) |>
	mutate(Re = "1.0",
	Migration = "1.0") |>
	filter(Date != "2026-10-01")

xmlOut <- bdmmReSampXMLEdit(xmlInput, heightsReChange)
write_xml(xmlOut, "../XMLs/BDMM/HA_BDMM_NoKHS_MODIFIED.xml")

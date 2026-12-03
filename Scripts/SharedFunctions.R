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
normalizeGenomeNames <- function(genome) {
  genome <- sub("\\|.*", "", genome)
  gsub("\\W", ".", genome)
}

readNextclade <- function(path, subtype, includeSubclade = TRUE) {
  data <- read.delim(path, header = TRUE)
  columns <- if (includeSubclade) {
    c("seqName", "clade", "short.clade", "subclade", "glycosylation")
  } else {
    c("seqName", "clade", "glycosylation")
  }

  data |>
    dplyr::select(dplyr::all_of(columns)) |>
    dplyr::rename(Genome = seqName) |>
    dplyr::mutate(
      Genome = normalizeGenomeNames(Genome),
      Subtype = subtype
    )
}

readCollectionDates <- function(path) {
  read.delim(
    path,
    header = FALSE,
    col.names = c("Genome", "CollectionDate")
  ) |>
    dplyr::mutate(
      Genome = normalizeGenomeNames(Genome),
      CollectionDate = as.Date(CollectionDate)
    ) |>
    dplyr::distinct()
}

seasonsCases <- function(date) {
  dplyr::case_when(
    date < as.Date("2023-08-01") ~ "Vaccine",
    date <= as.Date("2024-07-31") ~ "2023/2024",
    date <= as.Date("2025-07-31") ~ "2024/2025",
    date <= as.Date("2026-07-31") ~ "2025/2026",
    .default = "2026/2027"
  )
}

createSharedMetadata <- function(nextcladePath, datesPath, vaccinePath) {
  dataSeq <- readNextclade(nextcladePath, "H1N1") |>
    dplyr::filter(nchar(clade) > 0) |>
    tidyr::unite(CladeDesignation, short.clade, subclade)

  metadata <- readCollectionDates(datesPath)
  vaccineStrains <- read.delim(vaccinePath, header = TRUE)

  vaccineDF <- dataSeq[dataSeq$Genome %in% vaccineStrains$Genome, ] |>
    dplyr::left_join(dplyr::select(vaccineStrains, Genome, Seasons)) |>
    dplyr::mutate(Seasons = gsub(".*;", "", Seasons)) |>
    dplyr::rename(Season = Seasons) |>
    dplyr::mutate(CladeDesignation = paste("Vaccine", Season, sep = "_"))

  vaccineMeta <- vaccineDF |>
    dplyr::inner_join(metadata)

  metadata <- metadata |>
    dplyr::filter(!(Genome %in% vaccineStrains$Genome)) |>
    dplyr::mutate(Season = seasonsCases(CollectionDate)) |>
    dplyr::left_join(dataSeq, by = "Genome") |>
    dplyr::bind_rows(vaccineMeta) |>
    dplyr::filter(!is.na(clade))

  dataSeq <- dataSeq |>
    dplyr::filter(!(Genome %in% vaccineStrains$Genome)) |>
    dplyr::bind_rows(vaccineDF)

  list(metadata = metadata, dataSeq = dataSeq)
}

lineageColours <- c("D.3.1.1" = "#42A866", "Other" = "grey50")
antigenColours <- c(lineageColours[1], "Vaccine" = "black", lineageColours[2])
beastColours <- c(lineageColours[1], "Vaccine" = "gray30", lineageColours[2])
seasonShapes <- c("2025/2026" = 21, "2026/2027" = 22)
chainColours <- c("Black", "#3193CC", "#F0454B", "#39B54A", "#B975B7", "#F15A22", "#CBA52E")

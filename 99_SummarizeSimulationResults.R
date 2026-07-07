LoadOrInstallPackages <- function(PackageNames) {
  for (PackageName in PackageNames) {
    if (!requireNamespace(PackageName, quietly = TRUE)) {
      install.packages(PackageName)
    }
    suppressPackageStartupMessages(
      library(PackageName, character.only = TRUE)
    )
  }
}

LoadOrInstallPackages(c(
  "dplyr",
  "readr"
))

FormatBatchTimestamp <- function() {
  format(Sys.time(), "%Y%m%d_%H%M%S")
}

AddMissingColumns <- function(DataFrame, ColumnNames) {
  MissingColumns <- setdiff(ColumnNames, names(DataFrame))
  
  for (ColumnName in MissingColumns) {
    DataFrame[[ColumnName]] <- NA
  }
  
  DataFrame
}

OutputDir <- "CmsdlSimulationResults"
UseOnlyConvergedFits <- TRUE

ResultFiles <- list.files(
  OutputDir,
  pattern = "^SimulationResults_.*\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(ResultFiles) == 0) {
  stop("No simulation result files found. Check OutputDir.")
}

cat("Found", length(ResultFiles), "simulation result files.\n")

RequiredColumns <- c(
  "SourceFile",
  "BatchId",
  "BatchTimestamp",
  "ScenarioId",
  "ScenarioLabel",
  "ScenarioType",
  "ReplicateIndex",
  "ObservationCount",
  "Model",
  "ModelType",
  "Beta0True",
  "BetaTreatmentTrue",
  "XiTrue",
  "AlphaMarginTrue",
  "AlphaTrue",
  "DeltaCmsdlTrue",
  "EtaCmsdlTrue",
  "DeltaOutlierTrue",
  "MinOffset",
  "MaxOffset",
  "XiPriorMean",
  "XiPriorSize",
  "EtaPriorShape",
  "EtaPriorRate",
  "ZeroConst",
  "NumChains",
  "StartBurnin",
  "StartSample",
  "Adapt",
  "Thin",
  "ThinSample",
  "MaxTime",
  "CrashRetry",
  "JagsMethod",
  "PsrfThreshold",
  "MonitorLogLik",
  "ContaminationCount",
  "ObservedMean",
  "ObservedSd",
  "ObservedMin",
  "ObservedMax",
  "SampleMode",
  "FitStatus",
  "FitCrashed",
  "ErrorMessage",
  "WarningCount",
  "WarningMessages",
  "FitSeconds",
  "MaxPsrf",
  "MinEss",
  "ConvergenceFlag",
  "McmcDrawCount",
  "Parameter",
  "ParameterLabel",
  "TrueValue",
  "PosteriorMean",
  "PosteriorMedian",
  "PosteriorMode",
  "PosteriorSd",
  "Lower95",
  "Upper95",
  "CrILength"
)

Results <- dplyr::bind_rows(
  lapply(
    ResultFiles,
    function(FilePath) {
      ThisData <- readr::read_csv(
        FilePath,
        show_col_types = FALSE,
        progress = FALSE
      ) %>%
        mutate(SourceFile = FilePath)
      
      AddMissingColumns(ThisData, RequiredColumns)
    }
  )
)

Results <- AddMissingColumns(Results, RequiredColumns)

ScenarioGroupingVariables <- c(
  "ScenarioId",
  "ScenarioLabel",
  "ScenarioType",
  "ObservationCount",
  "Beta0True",
  "BetaTreatmentTrue",
  "XiTrue",
  "AlphaMarginTrue",
  "DeltaCmsdlTrue",
  "EtaCmsdlTrue",
  "DeltaOutlierTrue",
  "MinOffset",
  "MaxOffset",
  "XiPriorMean",
  "XiPriorSize",
  "EtaPriorShape",
  "EtaPriorRate",
  "ZeroConst",
  "NumChains",
  "StartBurnin",
  "StartSample",
  "Adapt",
  "Thin",
  "ThinSample",
  "MaxTime",
  "CrashRetry",
  "JagsMethod",
  "PsrfThreshold",
  "MonitorLogLik"
)

FitLog <- Results %>%
  select(
    SourceFile,
    BatchId,
    BatchTimestamp,
    all_of(ScenarioGroupingVariables),
    ReplicateIndex,
    Model,
    ModelType,
    FitStatus,
    FitCrashed,
    ErrorMessage,
    WarningCount,
    WarningMessages,
    FitSeconds,
    MaxPsrf,
    MinEss,
    ConvergenceFlag,
    McmcDrawCount
  ) %>%
  distinct()

CrashSummary <- FitLog %>%
  group_by(
    across(all_of(ScenarioGroupingVariables)),
    Model,
    ModelType
  ) %>%
  summarise(
    RequestedFits = n(),
    CompletedFits = sum(FitStatus == "Completed", na.rm = TRUE),
    CrashedFits = sum(FitStatus != "Completed", na.rm = TRUE),
    WarningFits = sum(WarningCount > 0, na.rm = TRUE),
    ConvergedFits = sum(ConvergenceFlag == TRUE, na.rm = TRUE),
    NonconvergedFits = sum(
      FitStatus == "Completed" & (is.na(ConvergenceFlag) | ConvergenceFlag != TRUE),
      na.rm = TRUE
    ),
    MedianFitSeconds = median(FitSeconds, na.rm = TRUE),
    MaxFitSeconds = max(FitSeconds, na.rm = TRUE),
    .groups = "drop"
  )

ParameterRows <- Results %>%
  filter(Parameter != "__FIT_FAILURE__") %>%
  filter(!is.na(TrueValue)) %>%
  mutate(
    FitUsable = FitStatus == "Completed" &
      FitCrashed == FALSE &
      ifelse(UseOnlyConvergedFits, ConvergenceFlag == TRUE, TRUE),
    PointEstimate = ifelse(
      Parameter == "Xi" & !is.na(PosteriorMode),
      PosteriorMode,
      PosteriorMedian
    ),
    Covered = Lower95 <= TrueValue & Upper95 >= TrueValue
  ) %>%
  filter(FitUsable)

PerformanceSummary <- ParameterRows %>%
  group_by(
    across(all_of(ScenarioGroupingVariables)),
    Model,
    ModelType,
    Parameter,
    ParameterLabel
  ) %>%
  summarise(
    AnalysisRows = n(),
    MeanTrueValue = mean(TrueValue, na.rm = TRUE),
    MeanEstimate = mean(PointEstimate, na.rm = TRUE),
    MedianEstimate = median(PointEstimate, na.rm = TRUE),
    Bias = mean(PointEstimate - TrueValue, na.rm = TRUE),
    RMSE = sqrt(mean((PointEstimate - TrueValue)^2, na.rm = TRUE)),
    MeanPosteriorSd = mean(PosteriorSd, na.rm = TRUE),
    MeanCrILength = mean(CrILength, na.rm = TRUE),
    Coverage = mean(Covered, na.rm = TRUE),
    MeanMaxPsrf = mean(MaxPsrf, na.rm = TRUE),
    MinMinEss = min(MinEss, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(
    ScenarioId,
    ModelType,
    factor(
      Parameter,
      levels = c(
        "Beta[1]",
        "Beta[2]",
        "Alpha",
        "AlphaMargin",
        "Xi",
        "Delta",
        "EtaCont",
        "AlphaCont"
      )
    )
  )

TreatmentEffectSummary <- PerformanceSummary %>%
  filter(Parameter == "Beta[2]")

Timestamp <- FormatBatchTimestamp()
SummaryDir <- file.path(OutputDir, "Summaries")
dir.create(SummaryDir, showWarnings = FALSE, recursive = TRUE)

PerformanceFile <- file.path(
  SummaryDir,
  paste0("SimulationPerformanceSummary_", Timestamp, ".csv")
)

CrashFile <- file.path(
  SummaryDir,
  paste0("SimulationCrashSummary_", Timestamp, ".csv")
)

TreatmentFile <- file.path(
  SummaryDir,
  paste0("SimulationTreatmentEffectSummary_", Timestamp, ".csv")
)

FitLogFile <- file.path(
  SummaryDir,
  paste0("SimulationFitLogCombined_", Timestamp, ".csv")
)

readr::write_csv(PerformanceSummary, PerformanceFile)
readr::write_csv(CrashSummary, CrashFile)
readr::write_csv(TreatmentEffectSummary, TreatmentFile)
readr::write_csv(FitLog, FitLogFile)

cat("\n")
cat("Simulation summaries written to:\n")
cat(PerformanceFile, "\n")
cat(CrashFile, "\n")
cat(TreatmentFile, "\n")
cat(FitLogFile, "\n")

cat("\n")
cat("Crash summary\n")
cat("-------------\n")
print(CrashSummary)

cat("\n")
cat("Treatment effect summary\n")
cat("------------------------\n")
print(TreatmentEffectSummary)

FormatLatexNumber <- function(Value, Digits = 2, MissingText = "--") {
  if (length(Value) == 0 || is.na(Value) || !is.finite(Value)) {
    return(MissingText)
  }
  
  formatC(
    Value,
    format = "f",
    digits = Digits
  )
}

EscapeLatexText <- function(TextVector) {
  TextVector <- as.character(TextVector)
  TextVector[is.na(TextVector)] <- ""
  TextVector <- gsub("\\", "\\textbackslash{}", TextVector, fixed = TRUE)
  TextVector <- gsub("_", "\\_", TextVector, fixed = TRUE)
  TextVector <- gsub("%", "\\%", TextVector, fixed = TRUE)
  TextVector <- gsub("&", "\\&", TextVector, fixed = TRUE)
  TextVector
}

FormatModelLabel <- function(Model, ModelType) {
  ModelText <- paste(Model, ModelType)
  ModelLower <- tolower(ModelText)
  
  ifelse(
    grepl("contaminated|cmsdl", ModelLower) & !grepl("uncontaminated", ModelLower),
    "cMSDL",
    ifelse(
      grepl("uncontaminated|msdl", ModelLower),
      "MSDL",
      as.character(Model)
    )
  )
}

FormatScenarioLetter <- function(ScenarioId) {
  ScenarioText <- as.character(ScenarioId)
  ScenarioText[is.na(ScenarioText)] <- ""
  substr(ScenarioText, 1, 1)
}

BuildSimulationTreatmentEffectLatexTable <- function(
    TreatmentEffectSummary,
    SummaryDir,
    Timestamp,
    UseOnlyConvergedFits = TRUE
) {
  DisplayData <- TreatmentEffectSummary %>%
    mutate(
      ScenarioDisplayRaw = FormatScenarioLetter(ScenarioId),
      ModelDisplay = FormatModelLabel(Model, ModelType),
      ModelOrder = ifelse(ModelDisplay == "MSDL", 1, 2)
    ) %>%
    arrange(
      ScenarioDisplayRaw,
      ObservationCount,
      ModelOrder
    )
  
  ScenarioRows <- DisplayData %>%
    select(ScenarioDisplayRaw, ObservationCount) %>%
    distinct() %>%
    arrange(ScenarioDisplayRaw, ObservationCount)
  
  GetModelValue <- function(ThisData, ModelName, ColumnName) {
    Values <- ThisData[[ColumnName]][ThisData$ModelDisplay == ModelName]
    Values <- Values[!is.na(Values)]
    
    if (length(Values) == 0) {
      return(NA_real_)
    }
    
    Values[1]
  }
  
  WideRows <- vector("list", nrow(ScenarioRows))
  RowLines <- character(nrow(ScenarioRows))
  
  for (RowIndex in seq_len(nrow(ScenarioRows))) {
    ThisScenario <- ScenarioRows$ScenarioDisplayRaw[RowIndex]
    ThisObservationCount <- ScenarioRows$ObservationCount[RowIndex]
    
    ThisData <- DisplayData %>%
      filter(
        ScenarioDisplayRaw == ThisScenario,
        ObservationCount == ThisObservationCount
      )
    
    ThisWideRow <- data.frame(
      Scenario = ThisScenario,
      ObservationCount = ThisObservationCount,
      MsdlBias = GetModelValue(ThisData, "MSDL", "Bias"),
      MsdlRmse = GetModelValue(ThisData, "MSDL", "RMSE"),
      MsdlMeanCrILength = GetModelValue(ThisData, "MSDL", "MeanCrILength"),
      MsdlCoverage = GetModelValue(ThisData, "MSDL", "Coverage"),
      CmsdlBias = GetModelValue(ThisData, "cMSDL", "Bias"),
      CmsdlRmse = GetModelValue(ThisData, "cMSDL", "RMSE"),
      CmsdlMeanCrILength = GetModelValue(ThisData, "cMSDL", "MeanCrILength"),
      CmsdlCoverage = GetModelValue(ThisData, "cMSDL", "Coverage"),
      stringsAsFactors = FALSE
    )
    
    WideRows[[RowIndex]] <- ThisWideRow
    
    RowLines[RowIndex] <- paste0(
      EscapeLatexText(ThisWideRow$Scenario), " & ",
      ThisWideRow$ObservationCount, " & ",
      FormatLatexNumber(ThisWideRow$MsdlBias, Digits = 4), " & ",
      FormatLatexNumber(ThisWideRow$MsdlRmse, Digits = 4), " & ",
      FormatLatexNumber(ThisWideRow$MsdlMeanCrILength, Digits = 4), " & ",
      FormatLatexNumber(ThisWideRow$MsdlCoverage, Digits = 3), " & ",
      FormatLatexNumber(ThisWideRow$CmsdlBias, Digits = 4), " & ",
      FormatLatexNumber(ThisWideRow$CmsdlRmse, Digits = 4), " & ",
      FormatLatexNumber(ThisWideRow$CmsdlMeanCrILength, Digits = 4), " & ",
      FormatLatexNumber(ThisWideRow$CmsdlCoverage, Digits = 3),
      " \\\\" 
    )
  }
  
  WideTableData <- dplyr::bind_rows(WideRows)
  
  TrueValues <- sort(unique(na.omit(DisplayData$MeanTrueValue)))
  
  TrueValueText <- if (length(TrueValues) == 1) {
    paste0(" The true treatment effect was ", FormatLatexNumber(TrueValues[1], Digits = 1), ".")
  } else {
    ""
  }
  
  ConvergenceText <- if (UseOnlyConvergedFits) {
    " Summaries use converged usable fits only."
  } else {
    ""
  }
  
  AnalysisRowsRange <- range(DisplayData$AnalysisRows, na.rm = TRUE)
  
  AnalysisRowsText <- if (all(is.finite(AnalysisRowsRange))) {
    if (AnalysisRowsRange[1] == AnalysisRowsRange[2]) {
      paste0(
        " Each model, scenario, and sample-size combination contributed ",
        AnalysisRowsRange[1],
        " fits."
      )
    } else {
      paste0(
        " Across model, scenario, and sample-size combinations, ",
        AnalysisRowsRange[1],
        " to ",
        AnalysisRowsRange[2],
        " fits contributed."
      )
    }
  } else {
    ""
  }
  
  TableLines <- c(
    "\\begin{table}[htbp]",
    "    \\centering",
    "    \\begin{threeparttable}",
    "        \\caption{Simulation performance for the treatment-effect parameter.}",
    "        \\label{tab:simulation-treatment-effect}",
    "        \\small",
    "        \\setlength{\\tabcolsep}{3.5pt}",
    "        \\begin{tabular}{@{}lrrrrr@{\\hspace{0.9em}}rrrr@{}}",
    "            \\toprule",
    "            & & \\multicolumn{4}{c}{MSDL} & \\multicolumn{4}{c}{cMSDL} \\\\",
    "            \\cmidrule(lr){3-6} \\cmidrule(lr){7-10}",
    "            Scenario & $n$ & Bias & RMSE & CrI len. & Cov. & Bias & RMSE & CrI len. & Cov. \\\\",
    "            \\midrule",
    paste0("            ", RowLines),
    "            \\bottomrule",
    "        \\end{tabular}",
    "        \\begin{tablenotes}",
    "            \\small",
    paste0(
      "            \\item Notes:",
      ConvergenceText,
      AnalysisRowsText,
      " Bias and RMSE are based on posterior medians for the treatment-effect parameter.",
      " CrI len. denotes the mean 95\\% credible interval length.",
      " Cov. denotes empirical coverage of the 95\\% credible interval.",
      TrueValueText
    ),
    "        \\end{tablenotes}",
    "    \\end{threeparttable}",
    "\\end{table}"
  )
  
  StableFile <- file.path(
    SummaryDir,
    "SimulationTreatmentEffectTable.tex"
  )
  
  TimestampedFile <- file.path(
    SummaryDir,
    paste0("SimulationTreatmentEffectTable_", Timestamp, ".tex")
  )
  
  writeLines(TableLines, StableFile)
  writeLines(TableLines, TimestampedFile)
  
  list(
    TableData = WideTableData,
    LongTableData = DisplayData,
    StableFile = StableFile,
    TimestampedFile = TimestampedFile
  )
}

SimulationTreatmentEffectLatexTable <- BuildSimulationTreatmentEffectLatexTable(
  TreatmentEffectSummary = TreatmentEffectSummary,
  SummaryDir = SummaryDir,
  Timestamp = Timestamp,
  UseOnlyConvergedFits = UseOnlyConvergedFits
)

cat("\n")
cat("Simulation treatment-effect LaTeX table written to:\n")
cat(SimulationTreatmentEffectLatexTable$StableFile, "\n")
cat(SimulationTreatmentEffectLatexTable$TimestampedFile, "\n")

SimulationSummaryOutputs <- list(
  PerformanceSummary = PerformanceSummary,
  CrashSummary = CrashSummary,
  TreatmentEffectSummary = TreatmentEffectSummary,
  FitLog = FitLog,
  SimulationTreatmentEffectLatexTable = SimulationTreatmentEffectLatexTable
)

saveRDS(
  SimulationSummaryOutputs,
  file = file.path(SummaryDir, paste0("SimulationSummaryOutputs_", Timestamp, ".rds"))
)
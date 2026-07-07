CommandArgs <- commandArgs(trailingOnly = FALSE)
FileArg <- CommandArgs[grepl("^--file=", CommandArgs)]
ScriptDir <- if (length(FileArg) > 0) dirname(normalizePath(sub("^--file=", "", FileArg[1]))) else getwd()
source(file.path(ScriptDir, "00_CmsdlSimulationFunctions.R"))

BatchReplicateCount <- 50

Config <- BuildSimulationConfig(
  ScenarioId = "D02_MuCenteredUniform_N150",
  ScenarioLabel = "Scenario D02: misspecified mu-centered symmetric uniform outliers, n = 150",
  ScenarioType = "MisspecifiedMuCenteredUniform",
  ObservationCount = 150,
  BatchReplicateCount = BatchReplicateCount,
  OutputDir = "CmsdlSimulationResults",
  Beta0True = 2,
  BetaTreatmentTrue = -4,
  XiTrue = 0L,
  AlphaMarginTrue = 8,
  DeltaOutlierTrue = 0.05,
  MinOffset = 25L,
  MaxOffset = 80L,
  NumChains = 3,
  StartBurnin = 4000,
  StartSample = 10000,
  Adapt = 1000,
  Thin = 1,
  MaxTime = "45 minutes",
  CrashRetry = 1,
  JagsMethod = "parallel",
  PsrfThreshold = 1.10,
  MonitorLogLik = FALSE
)

RunSimulationBatch(Config)

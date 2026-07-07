CommandArgs <- commandArgs(trailingOnly = FALSE)
FileArg <- CommandArgs[grepl("^--file=", CommandArgs)]
ScriptDir <- if (length(FileArg) > 0) dirname(normalizePath(sub("^--file=", "", FileArg[1]))) else getwd()
source(file.path(ScriptDir, "00_CmsdlSimulationFunctions.R"))

BatchReplicateCount <- 50

Config <- BuildSimulationConfig(
  ScenarioId = "E02_HighBurdenCmsdl_N150",
  ScenarioLabel = "Scenario E02: high-burden cMSDL contamination, n = 150",
  ScenarioType = "Cmsdl",
  ObservationCount = 150,
  BatchReplicateCount = BatchReplicateCount,
  OutputDir = "CmsdlSimulationResults",
  Beta0True = 2,
  BetaTreatmentTrue = -4,
  XiTrue = 0L,
  AlphaMarginTrue = 8,
  DeltaCmsdlTrue = 0.20,
  EtaCmsdlTrue = 5,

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

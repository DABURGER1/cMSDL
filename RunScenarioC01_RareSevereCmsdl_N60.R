CommandArgs <- commandArgs(trailingOnly = FALSE)
FileArg <- CommandArgs[grepl("^--file=", CommandArgs)]
ScriptDir <- if (length(FileArg) > 0) dirname(normalizePath(sub("^--file=", "", FileArg[1]))) else getwd()
source(file.path(ScriptDir, "00_CmsdlSimulationFunctions.R"))

BatchReplicateCount <- 50

Config <- BuildSimulationConfig(
  ScenarioId = "C01_RareSevereCmsdl_N60",
  ScenarioLabel = "Scenario C01: rare severe cMSDL contamination, n = 60",
  ScenarioType = "Cmsdl",
  ObservationCount = 60,
  BatchReplicateCount = BatchReplicateCount,
  OutputDir = "CmsdlSimulationResults",
  Beta0True = 2,
  BetaTreatmentTrue = -4,
  XiTrue = 0L,
  AlphaMarginTrue = 8,
  DeltaCmsdlTrue = 0.05,
  EtaCmsdlTrue = 8,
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

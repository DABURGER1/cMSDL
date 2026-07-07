CommandArgs <- commandArgs(trailingOnly = FALSE)
FileArg <- CommandArgs[grepl("^--file=", CommandArgs)]
ScriptDir <- if (length(FileArg) > 0) dirname(normalizePath(sub("^--file=", "", FileArg[1]))) else getwd()
source(file.path(ScriptDir, "00_CmsdlSimulationFunctions.R"))

# Edit this file to create additional reviewer-requested scenarios.
# ScenarioType must be one of:
#   "CleanMsdl"
#   "Cmsdl"
#   "MisspecifiedMuCenteredUniform"

BatchReplicateCount <- 50

Config <- BuildSimulationConfig(
  ScenarioId = "Custom01",
  ScenarioLabel = "Custom scenario",
  ScenarioType = "Cmsdl",
  ObservationCount = 60,
  BatchReplicateCount = BatchReplicateCount,
  OutputDir = "CmsdlSimulationResults",
  Beta0True = 2,
  BetaTreatmentTrue = -4,
  XiTrue = 0L,
  AlphaMarginTrue = 8,
  DeltaCmsdlTrue = 0.15,
  EtaCmsdlTrue = 5,
  DeltaOutlierTrue = NA_real_,
  MinOffset = NA_integer_,
  MaxOffset = NA_integer_,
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

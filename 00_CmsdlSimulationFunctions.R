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
  "rjags",
  "runjags",
  "coda",
  "dplyr",
  "cli"
))

PrintSimulationTracker <- function(ReplicateIndex, BatchReplicateCount, ScenarioId, ModelType = NULL) {
  TrackerText <- paste0(
    "REPLICATE ",
    ReplicateIndex,
    " OF ",
    BatchReplicateCount
  )
  
  if (!is.null(ModelType)) {
    TrackerText <- paste0(TrackerText, " | MODEL: ", ModelType)
  }
  
  cli::cli_rule()
  cli::cli_text("{.strong {.bg_magenta {.white  {TrackerText}  }}}")
  cli::cli_text("{.strong Scenario: {ScenarioId}}")
  cli::cli_rule()
}

FormatBatchTimestamp <- function() {
  format(Sys.time(), "%Y%m%d_%H%M%S")
}

GetSampleMode <- function(X) {
  CountTable <- table(X)
  ModeValues <- as.integer(names(CountTable)[CountTable == max(CountTable)])
  min(ModeValues)
}

GetPosteriorModeDiscrete <- function(X) {
  CountTable <- table(as.integer(round(X)))
  ModeValues <- as.integer(names(CountTable)[CountTable == max(CountTable)])
  min(ModeValues)
}

AppendCsv <- function(DataFrame, FilePath) {
  WriteHeader <- !file.exists(FilePath)
  utils::write.table(
    DataFrame,
    file = FilePath,
    sep = ",",
    row.names = FALSE,
    col.names = WriteHeader,
    append = !WriteHeader,
    qmethod = "double"
  )
}

GetConfigValue <- function(Config, Name, Default = NA) {
  if (Name %in% names(Config)) {
    return(Config[[Name]])
  }
  Default
}

BuildSimulationConfig <- function(
    ScenarioId,
    ScenarioLabel,
    ScenarioType,
    ObservationCount,
    BatchReplicateCount,
    OutputDir = "CmsdlSimulationResults",
    Beta0True = 2,
    BetaTreatmentTrue = -4,
    XiTrue = 0L,
    AlphaMarginTrue = 8,
    DeltaCmsdlTrue = NA_real_,
    EtaCmsdlTrue = NA_real_,
    DeltaOutlierTrue = NA_real_,
    MinOffset = NA_integer_,
    MaxOffset = NA_integer_,
    XiPriorMean = 25,
    XiPriorSize = 1.315789,
    EtaPriorShape = 0.001,
    EtaPriorRate = 0.001,
    ZeroConst = 1000,
    NumChains = 3,
    StartBurnin = 4000,
    StartSample = 10000,
    Adapt = 1000,
    Thin = 1,
    ThinSample = FALSE,
    MaxTime = "45 minutes",
    CrashRetry = 1,
    JagsMethod = "parallel",
    SilentJags = TRUE,
    PsrfThreshold = 1.10,
    MonitorLogLik = FALSE
) {
  if (!(ScenarioType %in% c("CleanMsdl", "Cmsdl", "MisspecifiedMuCenteredUniform"))) {
    stop("ScenarioType must be CleanMsdl, Cmsdl, or MisspecifiedMuCenteredUniform.")
  }
  if (ObservationCount %% 2 != 0) {
    stop("ObservationCount must be even so treatment groups are balanced.")
  }
  if (BatchReplicateCount < 1 || BatchReplicateCount != as.integer(BatchReplicateCount)) {
    stop("BatchReplicateCount must be a positive integer.")
  }
  if (ScenarioType == "Cmsdl") {
    if (!is.finite(DeltaCmsdlTrue) || DeltaCmsdlTrue <= 0 || DeltaCmsdlTrue >= 1) {
      stop("DeltaCmsdlTrue must be in (0, 1) for Cmsdl scenarios.")
    }
    if (!is.finite(EtaCmsdlTrue) || EtaCmsdlTrue <= 1) {
      stop("EtaCmsdlTrue must be larger than 1 for Cmsdl scenarios.")
    }
  }
  if (ScenarioType == "MisspecifiedMuCenteredUniform") {
    if (!is.finite(DeltaOutlierTrue) || DeltaOutlierTrue <= 0 || DeltaOutlierTrue >= 1) {
      stop("DeltaOutlierTrue must be in (0, 1) for misspecified outlier scenarios.")
    }
    if (!is.finite(MinOffset) || !is.finite(MaxOffset) || MinOffset < 1 || MaxOffset < MinOffset) {
      stop("MinOffset and MaxOffset must define a positive integer offset range.")
    }
  }
  if (!is.finite(EtaPriorShape) || EtaPriorShape <= 0) {
    stop("EtaPriorShape must be positive.")
  }
  if (!is.finite(EtaPriorRate) || EtaPriorRate <= 0) {
    stop("EtaPriorRate must be positive.")
  }
  
  list(
    ScenarioId = ScenarioId,
    ScenarioLabel = ScenarioLabel,
    ScenarioType = ScenarioType,
    ObservationCount = as.integer(ObservationCount),
    BatchReplicateCount = as.integer(BatchReplicateCount),
    OutputDir = OutputDir,
    Beta0True = as.numeric(Beta0True),
    BetaTreatmentTrue = as.numeric(BetaTreatmentTrue),
    XiTrue = as.integer(XiTrue),
    AlphaMarginTrue = as.numeric(AlphaMarginTrue),
    DeltaCmsdlTrue = as.numeric(DeltaCmsdlTrue),
    EtaCmsdlTrue = as.numeric(EtaCmsdlTrue),
    DeltaOutlierTrue = as.numeric(DeltaOutlierTrue),
    MinOffset = as.integer(MinOffset),
    MaxOffset = as.integer(MaxOffset),
    XiPriorMean = as.numeric(XiPriorMean),
    XiPriorSize = as.numeric(XiPriorSize),
    EtaPriorShape = as.numeric(EtaPriorShape),
    EtaPriorRate = as.numeric(EtaPriorRate),
    ZeroConst = as.numeric(ZeroConst),
    NumChains = as.integer(NumChains),
    StartBurnin = as.integer(StartBurnin),
    StartSample = as.integer(StartSample),
    Adapt = as.integer(Adapt),
    Thin = as.integer(Thin),
    ThinSample = ThinSample,
    MaxTime = MaxTime,
    CrashRetry = as.integer(CrashRetry),
    JagsMethod = JagsMethod,
    SilentJags = SilentJags,
    PsrfThreshold = as.numeric(PsrfThreshold),
    MonitorLogLik = MonitorLogLik
  )
}

SimulateMsdl <- function(Mu, Alpha, Xi) {
  ObservationCount <- length(Mu)

  if (length(Alpha) == 1) {
    Alpha <- rep(Alpha, ObservationCount)
  }
  if (length(Xi) == 1) {
    Xi <- rep(Xi, ObservationCount)
  }
  if (any(Alpha <= abs(Mu - Xi))) {
    stop("Alpha must be larger than abs(Mu - Xi) for every observation.")
  }

  P <- (Alpha + Mu - Xi) / (2 + Alpha + Mu - Xi)
  Q <- (Alpha - Mu + Xi) / (2 + Alpha - Mu + Xi)

  if (any(P <= 0 | P >= 1 | Q <= 0 | Q >= 1)) {
    stop("Derived geometric probabilities are outside the valid range.")
  }

  RightGeom <- rgeom(ObservationCount, prob = 1 - P)
  LeftGeom <- rgeom(ObservationCount, prob = 1 - Q)

  as.integer(Xi + RightGeom - LeftGeom)
}

SimulateCmsdlWithFlag <- function(Mu, Alpha, Delta, Eta, Xi) {
  ObservationCount <- length(Mu)

  ContaminationFlag <- rbinom(
    n = ObservationCount,
    size = 1,
    prob = Delta
  )

  CleanDraw <- SimulateMsdl(
    Mu = Mu,
    Alpha = Alpha,
    Xi = Xi
  )

  ContaminatedDraw <- SimulateMsdl(
    Mu = Mu,
    Alpha = Eta * Alpha,
    Xi = Xi
  )

  list(
    Y = as.integer(ifelse(ContaminationFlag == 1, ContaminatedDraw, CleanDraw)),
    ContaminationFlag = as.integer(ContaminationFlag)
  )
}

SimulateMuCenteredUniformOutlier <- function(Mu, MinOffset, MaxOffset) {
  ObservationCount <- length(Mu)

  FloorMu <- floor(Mu)
  FractionMu <- Mu - FloorMu

  RoundedCenter <- FloorMu + rbinom(
    n = ObservationCount,
    size = 1,
    prob = FractionMu
  )

  OffsetMagnitude <- sample(
    x = seq.int(as.integer(MinOffset), as.integer(MaxOffset)),
    size = ObservationCount,
    replace = TRUE
  )

  OffsetSign <- sample(
    x = c(-1L, 1L),
    size = ObservationCount,
    replace = TRUE
  )

  as.integer(RoundedCenter + OffsetSign * OffsetMagnitude)
}

SimulateMisspecifiedMuCenteredContaminationWithFlag <- function(
    Mu,
    Alpha,
    Delta,
    Xi,
    MinOffset,
    MaxOffset
) {
  ObservationCount <- length(Mu)

  CleanDraw <- SimulateMsdl(
    Mu = Mu,
    Alpha = Alpha,
    Xi = Xi
  )

  OutlierDraw <- SimulateMuCenteredUniformOutlier(
    Mu = Mu,
    MinOffset = MinOffset,
    MaxOffset = MaxOffset
  )

  ContaminationFlag <- rbinom(
    n = ObservationCount,
    size = 1,
    prob = Delta
  )

  list(
    Y = as.integer(ifelse(ContaminationFlag == 1, OutlierDraw, CleanDraw)),
    ContaminationFlag = as.integer(ContaminationFlag)
  )
}

BuildSimulationData <- function(Config, ReplicateIndex) {
  ObservationCount <- Config$ObservationCount
  
  Treatment <- rep(c(0, 1), each = ObservationCount / 2)
  
  DesignMatrix <- cbind(
    Intercept = rep(1, ObservationCount),
    Treatment = Treatment
  )
  
  Mu <- Config$Beta0True +
    Config$BetaTreatmentTrue * Treatment
  
  AlphaTrue <- max(abs(Mu - Config$XiTrue)) + Config$AlphaMarginTrue
  
  if (Config$ScenarioType == "CleanMsdl") {
    Y <- SimulateMsdl(
      Mu = Mu,
      Alpha = AlphaTrue,
      Xi = Config$XiTrue
    )
    ContaminationFlag <- rep(0L, ObservationCount)
  } else if (Config$ScenarioType == "Cmsdl") {
    SimObject <- SimulateCmsdlWithFlag(
      Mu = Mu,
      Alpha = AlphaTrue,
      Delta = Config$DeltaCmsdlTrue,
      Eta = Config$EtaCmsdlTrue,
      Xi = Config$XiTrue
    )
    Y <- SimObject$Y
    ContaminationFlag <- SimObject$ContaminationFlag
  } else if (Config$ScenarioType == "MisspecifiedMuCenteredUniform") {
    SimObject <- SimulateMisspecifiedMuCenteredContaminationWithFlag(
      Mu = Mu,
      Alpha = AlphaTrue,
      Delta = Config$DeltaOutlierTrue,
      Xi = Config$XiTrue,
      MinOffset = Config$MinOffset,
      MaxOffset = Config$MaxOffset
    )
    Y <- SimObject$Y
    ContaminationFlag <- SimObject$ContaminationFlag
  } else {
    stop("Unknown ScenarioType.")
  }
  
  list(
    ReplicateIndex = as.integer(ReplicateIndex),
    Y = as.integer(Y),
    X = as.matrix(DesignMatrix),
    Treatment = Treatment,
    Mu = Mu,
    AlphaTrue = AlphaTrue,
    ContaminationFlag = ContaminationFlag,
    ContaminationCount = sum(ContaminationFlag),
    ObservedMean = mean(Y),
    ObservedSd = stats::sd(Y),
    ObservedMin = min(Y),
    ObservedMax = max(Y),
    SampleMode = GetSampleMode(Y)
  )
}

BuildUncontaminatedModelString <- function() {
  "
  model {
    for (k in 1:K) {
      Beta[k] ~ dnorm(0, 1.0E-2)
    }

    LogAlphaMargin ~ dnorm(LogAlphaMarginMeanData, 0.1)
    AlphaMargin <- exp(LogAlphaMargin)

    PiXi <- XiPriorSizeData / (XiPriorSizeData + XiPriorMeanData)
    XiPlus ~ dnegbin(PiXi, XiPriorSizeData)
    XiMinus ~ dnegbin(PiXi, XiPriorSizeData)
    Xi <- XiCenterData + XiPlus - XiMinus

    for (i in 1:N) {
      Mu[i] <- inprod(X[i, 1:K], Beta[1:K])
      AbsDiff[i] <- abs(Mu[i] - Xi)
    }

    MaxAbsDiff[1] <- AbsDiff[1]
    for (i in 2:N) {
      MaxAbsDiff[i] <- max(MaxAbsDiff[i - 1], AbsDiff[i])
    }

    Alpha <- MaxAbsDiff[N] + AlphaMargin

    for (i in 1:N) {
      A[i] <- 0.5 * (Alpha + Mu[i] - Xi)
      B[i] <- 0.5 * (Alpha - Mu[i] + Xi)

      IsLeft[i] <- step(Xi - Y[i] - 0.5)
      LeftPow[i] <- Xi - Y[i]
      RightPow[i] <- Y[i] - Xi

      LogLik[i] <- -log(1 + Alpha) +
        IsLeft[i] * LeftPow[i] * log(B[i] / (1 + B[i])) +
        (1 - IsLeft[i]) * RightPow[i] * log(A[i] / (1 + A[i]))

      PoisMean[i] <- ZeroConstData - LogLik[i]
      Zeros[i] ~ dpois(PoisMean[i])
    }
  }
  "
}

BuildContaminatedModelString <- function() {
  "
  model {
    for (k in 1:K) {
      Beta[k] ~ dnorm(0, 1.0E-2)
    }

    LogAlphaMargin ~ dnorm(LogAlphaMarginMeanData, 0.1)
    AlphaMargin <- exp(LogAlphaMargin)

    PiXi <- XiPriorSizeData / (XiPriorSizeData + XiPriorMeanData)
    XiPlus ~ dnegbin(PiXi, XiPriorSizeData)
    XiMinus ~ dnegbin(PiXi, XiPriorSizeData)
    Xi <- XiCenterData + XiPlus - XiMinus

    Delta ~ dbeta(0.5, 0.5)
    EtaCont ~ dgamma(EtaPriorShapeData, EtaPriorRateData) T(1,)

    for (i in 1:N) {
      Mu[i] <- inprod(X[i, 1:K], Beta[1:K])
      AbsDiff[i] <- abs(Mu[i] - Xi)
    }

    MaxAbsDiff[1] <- AbsDiff[1]
    for (i in 2:N) {
      MaxAbsDiff[i] <- max(MaxAbsDiff[i - 1], AbsDiff[i])
    }

    Alpha <- MaxAbsDiff[N] + AlphaMargin
    AlphaCont <- Alpha * EtaCont

    for (i in 1:N) {
      AClean[i] <- 0.5 * (Alpha + Mu[i] - Xi)
      BClean[i] <- 0.5 * (Alpha - Mu[i] + Xi)
      ACont[i] <- 0.5 * (AlphaCont + Mu[i] - Xi)
      BCont[i] <- 0.5 * (AlphaCont - Mu[i] + Xi)

      IsLeft[i] <- step(Xi - Y[i] - 0.5)
      LeftPow[i] <- Xi - Y[i]
      RightPow[i] <- Y[i] - Xi

      LogLikClean[i] <- -log(1 + Alpha) +
        IsLeft[i] * LeftPow[i] * log(BClean[i] / (1 + BClean[i])) +
        (1 - IsLeft[i]) * RightPow[i] * log(AClean[i] / (1 + AClean[i]))

      LogLikCont[i] <- -log(1 + AlphaCont) +
        IsLeft[i] * LeftPow[i] * log(BCont[i] / (1 + BCont[i])) +
        (1 - IsLeft[i]) * RightPow[i] * log(ACont[i] / (1 + ACont[i]))

      MaxLogLik[i] <- max(LogLikClean[i], LogLikCont[i])
      MixMassScaled[i] <- (1 - Delta) * exp(LogLikClean[i] - MaxLogLik[i]) +
        Delta * exp(LogLikCont[i] - MaxLogLik[i])
      LogLik[i] <- MaxLogLik[i] + log(MixMassScaled[i])

      PoisMean[i] <- ZeroConstData - LogLik[i]
      Zeros[i] ~ dpois(PoisMean[i])
    }
  }
  "
}

BuildJagsDataList <- function(DataObject, Config) {
  Y <- as.integer(DataObject$Y)
  X <- as.matrix(DataObject$X)
  
  OlsFit <- stats::lm(Y ~ X - 1)
  BetaInit <- stats::coef(OlsFit)
  BetaInit[is.na(BetaInit)] <- 0
  
  AlphaMarginInit <- max(stats::sd(Y), 1)
  LogAlphaMarginMean <- log(AlphaMarginInit)
  
  list(
    DataList = list(
      Y = Y,
      X = X,
      Zeros = rep(0L, length(Y)),
      N = as.integer(length(Y)),
      K = as.integer(ncol(X)),
      XiPriorMeanData = as.numeric(Config$XiPriorMean),
      XiPriorSizeData = as.numeric(Config$XiPriorSize),
      XiCenterData = as.integer(DataObject$SampleMode),
      EtaPriorShapeData = as.numeric(Config$EtaPriorShape),
      EtaPriorRateData = as.numeric(Config$EtaPriorRate),
      ZeroConstData = as.numeric(Config$ZeroConst),
      LogAlphaMarginMeanData = as.numeric(LogAlphaMarginMean)
    ),
    BetaInit = as.numeric(BetaInit),
    LogAlphaMarginMean = as.numeric(LogAlphaMarginMean)
  )
}

BuildInitsFunction <- function(BetaInit, LogAlphaMarginMean, IncludeContaminated) {
  CovariateCount <- length(BetaInit)
  
  function(Chain) {
    RngNames <- c(
      "base::Wichmann-Hill",
      "base::Marsaglia-Multicarry",
      "base::Super-Duper",
      "base::Mersenne-Twister"
    )
    
    InitList <- list(
      Beta = as.numeric(BetaInit + stats::rnorm(CovariateCount, 0, 0.25)),
      LogAlphaMargin = stats::rnorm(1, LogAlphaMarginMean, 0.1),
      XiPlus = 0L,
      XiMinus = 0L,
      .RNG.name = RngNames[((Chain - 1) %% length(RngNames)) + 1],
      .RNG.seed = sample.int(1e7, 1)
    )
    
    if (IncludeContaminated) {
      EtaStartValues <- c(1.5, 3, 8, 15)
      
      InitList$Delta <- stats::runif(1, 0.05, 0.20)
      InitList$EtaCont <- EtaStartValues[((Chain - 1) %% length(EtaStartValues)) + 1]
    }
    
    InitList
  }
}

GetMonitorNames <- function(ModelType, MonitorLogLik = FALSE) {
  if (ModelType == "Msdl") {
    MonitorNames <- c("Beta", "Alpha", "AlphaMargin", "LogAlphaMargin", "Xi")
  } else if (ModelType == "Cmsdl") {
    MonitorNames <- c(
      "Beta",
      "Alpha",
      "AlphaMargin",
      "LogAlphaMargin",
      "Xi",
      "Delta",
      "EtaCont",
      "AlphaCont"
    )
  } else {
    stop("Unknown ModelType.")
  }

  if (MonitorLogLik) {
    MonitorNames <- c(MonitorNames, "LogLik")
  }

  MonitorNames
}

GetKeyParameterNames <- function(ModelType) {
  if (ModelType == "Msdl") {
    return(c("Beta[1]", "Beta[2]", "Alpha", "AlphaMargin", "Xi"))
  }
  if (ModelType == "Cmsdl") {
    return(c(
      "Beta[1]",
      "Beta[2]",
      "Alpha",
      "AlphaMargin",
      "Xi",
      "Delta",
      "EtaCont",
      "AlphaCont"
    ))
  }
  stop("Unknown ModelType.")
}

GetParameterLabel <- function(ParameterName) {
  LabelMap <- c(
    "Beta[1]" = "Intercept",
    "Beta[2]" = "Treatment",
    "Alpha" = "Baseline dispersion",
    "AlphaMargin" = "Dispersion margin",
    "LogAlphaMargin" = "Log dispersion margin",
    "Xi" = "Mode",
    "Delta" = "Contamination probability",
    "EtaCont" = "Dispersion inflation",
    "AlphaCont" = "Contaminated dispersion"
  )
  
  if (ParameterName %in% names(LabelMap)) {
    return(LabelMap[[ParameterName]])
  }
  
  ParameterName
}

GetTrueValue <- function(ParameterName, Config, DataObject, ModelType) {
  if (ParameterName == "Beta[1]") {
    return(Config$Beta0True)
  }
  if (ParameterName == "Beta[2]") {
    return(Config$BetaTreatmentTrue)
  }
  if (ParameterName == "Alpha") {
    return(DataObject$AlphaTrue)
  }
  if (ParameterName == "AlphaMargin") {
    return(Config$AlphaMarginTrue)
  }
  if (ParameterName == "LogAlphaMargin") {
    return(log(Config$AlphaMarginTrue))
  }
  if (ParameterName == "Xi") {
    return(Config$XiTrue)
  }
  if (ParameterName == "Delta") {
    if (Config$ScenarioType == "Cmsdl") {
      return(Config$DeltaCmsdlTrue)
    }
    return(NA_real_)
  }
  if (ParameterName == "EtaCont") {
    if (Config$ScenarioType == "Cmsdl") {
      return(Config$EtaCmsdlTrue)
    }
    return(NA_real_)
  }
  if (ParameterName == "AlphaCont") {
    if (Config$ScenarioType == "Cmsdl") {
      return(DataObject$AlphaTrue * Config$EtaCmsdlTrue)
    }
    return(NA_real_)
  }
  
  NA_real_
}

FitOneModel <- function(DataObject, Config, ModelType) {
  IncludeContaminated <- ModelType == "Cmsdl"
  JagsInfo <- BuildJagsDataList(DataObject, Config)

  ModelString <- if (ModelType == "Msdl") {
    BuildUncontaminatedModelString()
  } else {
    BuildContaminatedModelString()
  }

  MonitorNames <- GetMonitorNames(ModelType, MonitorLogLik = Config$MonitorLogLik)
  InitsFunction <- BuildInitsFunction(
    BetaInit = JagsInfo$BetaInit,
    LogAlphaMarginMean = JagsInfo$LogAlphaMarginMean,
    IncludeContaminated = IncludeContaminated
  )

  WarningMessages <- character(0)
  StartTime <- Sys.time()

  FitAttempt <- tryCatch(
    {
      FitObject <- withCallingHandlers(
        runjags::autorun.jags(
          model = ModelString,
          monitor = MonitorNames,
          data = JagsInfo$DataList,
          n.chains = Config$NumChains,
          inits = InitsFunction,
          startburnin = Config$StartBurnin,
          startsample = Config$StartSample,
          adapt = Config$Adapt,
          thin = Config$Thin,
          thin.sample = Config$ThinSample,
          crash.retry = Config$CrashRetry,
          max.time = Config$MaxTime,
          method = Config$JagsMethod,
          silent.jags = Config$SilentJags,
          summarise = TRUE,
          interactive = FALSE
        ),
        warning = function(WarningCondition) {
          WarningMessages <<- c(WarningMessages, conditionMessage(WarningCondition))
          invokeRestart("muffleWarning")
        }
      )

      list(
        FitStatus = "Completed",
        FitObject = FitObject,
        ErrorMessage = ""
      )
    },
    error = function(ErrorCondition) {
      list(
        FitStatus = "Failed",
        FitObject = NULL,
        ErrorMessage = conditionMessage(ErrorCondition)
      )
    }
  )

  EndTime <- Sys.time()

  FitAttempt$WarningMessages <- unique(WarningMessages)
  FitAttempt$WarningCount <- length(unique(WarningMessages))
  FitAttempt$FitSeconds <- as.numeric(difftime(EndTime, StartTime, units = "secs"))
  FitAttempt
}

ExtractMcmcList <- function(FitObject) {
  coda::as.mcmc.list(FitObject)
}

SubsetMcmcList <- function(McmcList, ParameterNames) {
  ChainList <- lapply(
    McmcList,
    function(OneChain) {
      ExistingNames <- intersect(ParameterNames, colnames(OneChain))
      OneChain[, ExistingNames, drop = FALSE]
    }
  )

  do.call(coda::mcmc.list, ChainList)
}

BuildFitDiagnostics <- function(FitObject, KeyParameterNames, PsrfThreshold) {
  McmcList <- ExtractMcmcList(FitObject)
  ExistingNames <- intersect(KeyParameterNames, colnames(as.matrix(McmcList)))

  MaxPsrf <- NA_real_
  MinEss <- NA_real_
  ConvergenceFlag <- NA

  if (length(ExistingNames) > 0 && length(McmcList) > 1) {
    SubList <- SubsetMcmcList(McmcList, ExistingNames)

    MaxPsrf <- tryCatch(
      {
        PsrfValues <- coda::gelman.diag(
          SubList,
          autoburnin = FALSE,
          multivariate = FALSE
        )$psrf[, "Point est."]
        max(PsrfValues, na.rm = TRUE)
      },
      error = function(ErrorCondition) NA_real_
    )
  }

  if (length(ExistingNames) > 0) {
    MinEss <- tryCatch(
      {
        EssValues <- coda::effectiveSize(SubsetMcmcList(McmcList, ExistingNames))
        min(EssValues, na.rm = TRUE)
      },
      error = function(ErrorCondition) NA_real_
    )
  }

  if (is.finite(MaxPsrf)) {
    ConvergenceFlag <- MaxPsrf <= PsrfThreshold
  }

  list(
    MaxPsrf = MaxPsrf,
    MinEss = MinEss,
    ConvergenceFlag = ConvergenceFlag,
    McmcDrawCount = nrow(as.matrix(McmcList))
  )
}

BuildBaseResultColumns <- function(
    Config,
    DataObject,
    BatchId,
    BatchTimestamp,
    ModelType,
    FitResult,
    FitDiagnostics
) {
  data.frame(
    BatchId = BatchId,
    BatchTimestamp = BatchTimestamp,
    ResultTimestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    ScenarioId = Config$ScenarioId,
    ScenarioLabel = Config$ScenarioLabel,
    ScenarioType = Config$ScenarioType,
    ReplicateIndex = DataObject$ReplicateIndex,
    ObservationCount = Config$ObservationCount,
    Model = ifelse(ModelType == "Msdl", "Bayesian MSDL", "Bayesian contaminated MSDL"),
    ModelType = ModelType,
    Beta0True = Config$Beta0True,
    BetaTreatmentTrue = Config$BetaTreatmentTrue,
    XiTrue = Config$XiTrue,
    AlphaMarginTrue = Config$AlphaMarginTrue,
    AlphaTrue = DataObject$AlphaTrue,
    DeltaCmsdlTrue = Config$DeltaCmsdlTrue,
    EtaCmsdlTrue = Config$EtaCmsdlTrue,
    DeltaOutlierTrue = Config$DeltaOutlierTrue,
    MinOffset = Config$MinOffset,
    MaxOffset = Config$MaxOffset,
    XiPriorMean = Config$XiPriorMean,
    XiPriorSize = Config$XiPriorSize,
    EtaPriorShape = Config$EtaPriorShape,
    EtaPriorRate = Config$EtaPriorRate,
    ZeroConst = Config$ZeroConst,
    NumChains = Config$NumChains,
    StartBurnin = Config$StartBurnin,
    StartSample = Config$StartSample,
    Adapt = Config$Adapt,
    Thin = Config$Thin,
    ThinSample = Config$ThinSample,
    MaxTime = as.character(Config$MaxTime),
    CrashRetry = Config$CrashRetry,
    JagsMethod = Config$JagsMethod,
    PsrfThreshold = Config$PsrfThreshold,
    MonitorLogLik = Config$MonitorLogLik,
    ContaminationCount = DataObject$ContaminationCount,
    ObservedMean = DataObject$ObservedMean,
    ObservedSd = DataObject$ObservedSd,
    ObservedMin = DataObject$ObservedMin,
    ObservedMax = DataObject$ObservedMax,
    SampleMode = DataObject$SampleMode,
    FitStatus = FitResult$FitStatus,
    FitCrashed = FitResult$FitStatus != "Completed",
    ErrorMessage = FitResult$ErrorMessage,
    WarningCount = FitResult$WarningCount,
    WarningMessages = paste(FitResult$WarningMessages, collapse = " | "),
    FitSeconds = FitResult$FitSeconds,
    MaxPsrf = FitDiagnostics$MaxPsrf,
    MinEss = FitDiagnostics$MinEss,
    ConvergenceFlag = FitDiagnostics$ConvergenceFlag,
    McmcDrawCount = FitDiagnostics$McmcDrawCount,
    stringsAsFactors = FALSE
  )
}

BuildFailureRows <- function(Config, DataObject, BatchId, BatchTimestamp, ModelType, FitResult) {
  FitDiagnostics <- list(
    MaxPsrf = NA_real_,
    MinEss = NA_real_,
    ConvergenceFlag = FALSE,
    McmcDrawCount = NA_integer_
  )

  BaseColumns <- BuildBaseResultColumns(
    Config = Config,
    DataObject = DataObject,
    BatchId = BatchId,
    BatchTimestamp = BatchTimestamp,
    ModelType = ModelType,
    FitResult = FitResult,
    FitDiagnostics = FitDiagnostics
  )

  cbind(
    BaseColumns,
    data.frame(
      Parameter = "__FIT_FAILURE__",
      ParameterLabel = "Fit failure",
      TrueValue = NA_real_,
      PosteriorMean = NA_real_,
      PosteriorMedian = NA_real_,
      PosteriorMode = NA_real_,
      PosteriorSd = NA_real_,
      Lower95 = NA_real_,
      Upper95 = NA_real_,
      CrILength = NA_real_,
      stringsAsFactors = FALSE
    )
  )
}

BuildPosteriorSummaryRows <- function(Config, DataObject, BatchId, BatchTimestamp, ModelType, FitResult) {
  KeyParameterNames <- GetKeyParameterNames(ModelType)
  FitDiagnostics <- BuildFitDiagnostics(
    FitObject = FitResult$FitObject,
    KeyParameterNames = KeyParameterNames,
    PsrfThreshold = Config$PsrfThreshold
  )

  BaseColumns <- BuildBaseResultColumns(
    Config = Config,
    DataObject = DataObject,
    BatchId = BatchId,
    BatchTimestamp = BatchTimestamp,
    ModelType = ModelType,
    FitResult = FitResult,
    FitDiagnostics = FitDiagnostics
  )

  PosteriorMatrix <- as.matrix(ExtractMcmcList(FitResult$FitObject))
  ExistingParameters <- intersect(KeyParameterNames, colnames(PosteriorMatrix))

  RowList <- lapply(
    ExistingParameters,
    function(ParameterName) {
      Draws <- as.numeric(PosteriorMatrix[, ParameterName])
      PosteriorMode <- if (ParameterName == "Xi") {
        GetPosteriorModeDiscrete(Draws)
      } else {
        NA_real_
      }

      cbind(
        BaseColumns,
        data.frame(
          Parameter = ParameterName,
          ParameterLabel = GetParameterLabel(ParameterName),
          TrueValue = GetTrueValue(ParameterName, Config, DataObject, ModelType),
          PosteriorMean = mean(Draws),
          PosteriorMedian = stats::median(Draws),
          PosteriorMode = PosteriorMode,
          PosteriorSd = stats::sd(Draws),
          Lower95 = as.numeric(stats::quantile(Draws, probs = 0.025)),
          Upper95 = as.numeric(stats::quantile(Draws, probs = 0.975)),
          CrILength = as.numeric(stats::quantile(Draws, probs = 0.975) - stats::quantile(Draws, probs = 0.025)),
          stringsAsFactors = FALSE
        )
      )
    }
  )

  dplyr::bind_rows(RowList)
}

BuildFitLogRow <- function(ResultRows) {
  ResultRows %>%
    dplyr::select(
      BatchId,
      BatchTimestamp,
      ResultTimestamp,
      ScenarioId,
      ScenarioLabel,
      ScenarioType,
      ReplicateIndex,
      ObservationCount,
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
    dplyr::distinct()
}

RunSimulationBatch <- function(Config) {
  BatchTimestamp <- FormatBatchTimestamp()
  BatchId <- paste(Config$ScenarioId, BatchTimestamp, sep = "_")

  ScenarioDir <- file.path(Config$OutputDir, Config$ScenarioId)
  dir.create(ScenarioDir, showWarnings = FALSE, recursive = TRUE)

  ResultsFile <- file.path(
    ScenarioDir,
    paste0("SimulationResults_", Config$ScenarioId, "_", BatchTimestamp, ".csv")
  )

  LogFile <- file.path(
    ScenarioDir,
    paste0("SimulationFitLog_", Config$ScenarioId, "_", BatchTimestamp, ".csv")
  )

  cat("\n")
  cat("Starting batch", BatchId, "\n")
  cat("Scenario:", Config$ScenarioLabel, "\n")
  cat("Replicates:", Config$BatchReplicateCount, "\n")
  cat("Results file:", ResultsFile, "\n")
  cat("Log file:", LogFile, "\n")

  for (ReplicateIndex in seq_len(Config$BatchReplicateCount)) {
    DataObject <- tryCatch(
      BuildSimulationData(Config, ReplicateIndex),
      error = function(ErrorCondition) {
        cat("Data generation failed:", conditionMessage(ErrorCondition), "\n")
        NULL
      }
    )

    if (is.null(DataObject)) {
      next
    }

    for (ModelType in c("Msdl", "Cmsdl")) {
      PrintSimulationTracker(
        ReplicateIndex = ReplicateIndex,
        BatchReplicateCount = Config$BatchReplicateCount,
        ScenarioId = Config$ScenarioId,
        ModelType = ModelType
      )

      FitResult <- FitOneModel(
        DataObject = DataObject,
        Config = Config,
        ModelType = ModelType
      )

      if (FitResult$FitStatus == "Completed") {
        ResultRows <- tryCatch(
          BuildPosteriorSummaryRows(
            Config = Config,
            DataObject = DataObject,
            BatchId = BatchId,
            BatchTimestamp = BatchTimestamp,
            ModelType = ModelType,
            FitResult = FitResult
          ),
          error = function(ErrorCondition) {
            FailedResult <- FitResult
            FailedResult$FitStatus <- "Failed"
            FailedResult$ErrorMessage <- paste(
              "Posterior extraction failed:",
              conditionMessage(ErrorCondition)
            )
            BuildFailureRows(
              Config = Config,
              DataObject = DataObject,
              BatchId = BatchId,
              BatchTimestamp = BatchTimestamp,
              ModelType = ModelType,
              FitResult = FailedResult
            )
          }
        )
      } else {
        ResultRows <- BuildFailureRows(
          Config = Config,
          DataObject = DataObject,
          BatchId = BatchId,
          BatchTimestamp = BatchTimestamp,
          ModelType = ModelType,
          FitResult = FitResult
        )
      }

      AppendCsv(ResultRows, ResultsFile)
      AppendCsv(BuildFitLogRow(ResultRows), LogFile)

      cat(
        "Finished", ModelType,
        "status:", unique(ResultRows$FitStatus),
        "max PSRF:", unique(ResultRows$MaxPsrf),
        "\n"
      )
    }
  }

  cat("\n")
  cat("Completed batch", BatchId, "\n")
  cat("Results written to", ResultsFile, "\n")
  cat("Fit log written to", LogFile, "\n")

  list(
    BatchId = BatchId,
    ResultsFile = ResultsFile,
    LogFile = LogFile
  )
}

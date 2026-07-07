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
  "HSAUR2",
  "dplyr",
  "ggplot2",
  "rjags",
  "runjags",
  "coda",
  "loo",
  "sdlrm",
  "DHARMa",
  "xtable",
  "scales"
))

OutputDir <- "EpilepsyMsdlAnalysis"
ScoreThreshold <- 0.8
BaseSeed <- 20260421
PosteriorPredictiveRepCount <- 5

dir.create(OutputDir, showWarnings = FALSE)

RunUncontaminatedJags <- FALSE
RunContaminatedJags <- FALSE

UncontaminatedFitFile <- file.path(OutputDir, "BayesianUncontaminatedMsdlFit.rds")
ContaminatedFitFile <- file.path(OutputDir, "BayesianContaminatedMsdlFit.rds")

ResponseName <- "Y"
TreatmentName <- "Treatment"
ModelCovariates <- c(TreatmentName, "LogBaseZ")

GetSampleMode <- function(X) {
  CountTable <- table(X)
  ModeValues <- as.integer(names(CountTable)[CountTable == max(CountTable)])
  min(ModeValues)
}

GetPosteriorModeDiscrete <- function(X) {
  CountTable <- table(X)
  ModeValues <- as.integer(names(CountTable)[CountTable == max(CountTable)])
  min(ModeValues)
}

BuildModelFormula <- function(ResponseName, CovariateNames) {
  if (length(CovariateNames) == 0) {
    stop("CovariateNames must contain at least one variable.")
  }
  
  stats::as.formula(
    paste(ResponseName, "~", paste(CovariateNames, collapse = " + "))
  )
}

AlignDesignMatrixColumns <- function(MatrixData, TargetNames) {
  MissingNames <- setdiff(TargetNames, colnames(MatrixData))
  
  if (length(MissingNames) > 0) {
    ZeroMatrix <- matrix(0, nrow = nrow(MatrixData), ncol = length(MissingNames))
    colnames(ZeroMatrix) <- MissingNames
    MatrixData <- cbind(MatrixData, ZeroMatrix)
  }
  
  ExtraNames <- setdiff(colnames(MatrixData), TargetNames)
  
  if (length(ExtraNames) > 0) {
    stop(
      paste(
        "Unexpected design-matrix columns:",
        paste(ExtraNames, collapse = ", ")
      )
    )
  }
  
  as.matrix(MatrixData[, TargetNames, drop = FALSE])
}

BuildRegressionPlan <- function(DataFrame, ResponseName, TreatmentName, ModelCovariateNames) {
  if (anyDuplicated(ModelCovariateNames) > 0) {
    stop("ModelCovariateNames must be unique.")
  }
  
  RequiredNames <- c(ResponseName, ModelCovariateNames)
  MissingNames <- setdiff(RequiredNames, names(DataFrame))
  
  if (length(MissingNames) > 0) {
    stop(
      paste(
        "The following required variables are missing from DataFrame:",
        paste(MissingNames, collapse = ", ")
      )
    )
  }
  
  if (!(TreatmentName %in% ModelCovariateNames)) {
    stop("TreatmentName must be included in ModelCovariateNames.")
  }
  
  ModelFormula <- BuildModelFormula(ResponseName, ModelCovariateNames)
  ModelFrame <- model.frame(ModelFormula, data = DataFrame, na.action = na.fail)
  TermsObject <- terms(ModelFrame)
  
  DesignMatrix <- model.matrix(
    object = delete.response(TermsObject),
    data = ModelFrame
  )
  
  AnalysisRows <- rownames(ModelFrame)
  AnalysisData <- DataFrame[AnalysisRows, , drop = FALSE]
  
  if (is.factor(AnalysisData[[TreatmentName]])) {
    TreatmentLevels <- levels(droplevels(AnalysisData[[TreatmentName]]))
  } else {
    TreatmentLevels <- sort(unique(AnalysisData[[TreatmentName]]))
  }
  
  list(
    ResponseName = ResponseName,
    TreatmentName = TreatmentName,
    ModelCovariateNames = ModelCovariateNames,
    MarginalCovariateNames = setdiff(ModelCovariateNames, TreatmentName),
    Formula = ModelFormula,
    TermsObject = TermsObject,
    Contrasts = attr(DesignMatrix, "contrasts"),
    Xlevels = .getXlevels(TermsObject, ModelFrame),
    AnalysisData = AnalysisData,
    ResponseVector = AnalysisData[[ResponseName]],
    DesignMatrix = as.matrix(DesignMatrix),
    CovariateNames = colnames(DesignMatrix),
    TreatmentLevels = TreatmentLevels
  )
}

ExtractIndexedMatrix <- function(SamplesObject, Stem) {
  PosteriorMatrix <- as.matrix(SamplesObject)
  Pattern <- paste0("^", Stem, "\\[")
  
  MatchingColumns <- grep(Pattern, colnames(PosteriorMatrix), value = TRUE)
  
  if (length(MatchingColumns) == 0) {
    stop(paste("No columns found for", Stem))
  }
  
  IndexValues <- as.integer(
    sub(paste0("^", Stem, "\\[([0-9]+)\\]$"), "\\1", MatchingColumns)
  )
  OrderedColumns <- MatchingColumns[order(IndexValues)]
  
  as.matrix(PosteriorMatrix[, OrderedColumns, drop = FALSE])
}

BuildPosteriorSummary <- function(SamplesObject, ParameterMap) {
  PosteriorMatrix <- as.matrix(SamplesObject)
  
  SummaryFrame <- data.frame(
    Label = names(ParameterMap),
    Parameter = unname(ParameterMap),
    Mean = NA_real_,
    Median = NA_real_,
    SD = NA_real_,
    Lower95 = NA_real_,
    Upper95 = NA_real_,
    stringsAsFactors = FALSE
  )
  
  for (Index in seq_along(ParameterMap)) {
    ThisParameter <- unname(ParameterMap[Index])
    ThisDraws <- as.numeric(PosteriorMatrix[, ThisParameter])
    
    SummaryFrame$Mean[Index] <- mean(ThisDraws)
    SummaryFrame$Median[Index] <- median(ThisDraws)
    SummaryFrame$SD[Index] <- sd(ThisDraws)
    SummaryFrame$Lower95[Index] <- quantile(ThisDraws, probs = 0.025)
    SummaryFrame$Upper95[Index] <- quantile(ThisDraws, probs = 0.975)
  }
  
  SummaryFrame
}

BuildPackageCoefficientSummary <- function(FitObject) {
  MeanCoef <- coef(FitObject, parm = "mean")
  MeanVcov <- vcov(FitObject, parm = "mean")
  MeanSe <- sqrt(diag(MeanVcov))
  
  data.frame(
    Label = names(MeanCoef),
    Estimate = as.numeric(MeanCoef),
    SE = as.numeric(MeanSe),
    Lower95 = as.numeric(MeanCoef - qnorm(0.975)*MeanSe),
    Upper95 = as.numeric(MeanCoef + qnorm(0.975)*MeanSe),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

ExtractBetaMatrix <- function(SamplesObject) {
  PosteriorMatrix <- as.matrix(SamplesObject)
  BetaColumns <- grep("^Beta\\[[0-9]+\\]$", colnames(PosteriorMatrix), value = TRUE)
  BetaIndex <- as.integer(sub("^Beta\\[([0-9]+)\\]$", "\\1", BetaColumns))
  BetaColumns <- BetaColumns[order(BetaIndex)]
  
  as.matrix(PosteriorMatrix[, BetaColumns, drop = FALSE])
}

LogMeanExpColumns <- function(MatrixData) {
  MaxValues <- apply(MatrixData, 2, max)
  CenteredMatrix <- sweep(MatrixData, 2, MaxValues, FUN = "-")
  MaxValues + log(colMeans(exp(CenteredMatrix)))
}

KldFromLogLikMatrix <- function(LogLikMatrix) {
  MeanLogLik <- colMeans(LogLikMatrix)
  LogMeanInverseLik <- LogMeanExpColumns(-LogLikMatrix)
  LogMeanInverseLik + MeanLogLik
}

InfluenceScoreFromKld <- function(KldValues) {
  0.5*(1 + sqrt(pmax(0, 1 - exp(-2*KldValues))))
}

KldThresholdFromScore <- function(ScoreThreshold) {
  if (ScoreThreshold <= 0.5 || ScoreThreshold >= 1) {
    stop("ScoreThreshold must lie in (0.5, 1).")
  }
  
  -0.5*log(1 - (2*ScoreThreshold - 1)^2)
}

BuildUniformQqData <- function(DharmaObject, ModelLabel) {
  ScaledResiduals <- sort(as.numeric(DharmaObject$scaledResiduals))
  N <- length(ScaledResiduals)
  Expected <- (seq_len(N) - 0.5)/N
  
  data.frame(
    Model = ModelLabel,
    Expected = Expected,
    Observed = ScaledResiduals,
    stringsAsFactors = FALSE
  )
}

SaveBasePlot <- function(FilePath, Width = 8, Height = 6, Expression) {
  grDevices::pdf(
    file = FilePath,
    width = Width,
    height = Height,
    onefile = FALSE,
    paper = "special"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  force(Expression)
}

SaveGgPlot <- function(PlotObject, FilePath, Width = 8, Height = 6) {
  ggplot2::ggsave(
    filename = FilePath,
    plot = PlotObject,
    width = Width,
    height = Height,
    device = grDevices::cairo_pdf
  )
}

TreatmentDisplayOrder <- c("Progabide", "Placebo")

PaperPalette <- c(
  "Placebo" = "#0072B2",
  "Progabide" = "#D55E00",
  "MSDL" = "#009E73",
  "cMSDL" = "#CC79A7",
  "sdlrm package" = "#4D4D4D",
  "No outlier" = "#0072B2",
  "Outlier" = "#D55E00"
)

ModelLabels <- c("MSDL", "cMSDL")

ObservedFittedModelLabels <- c(
  "sdlrm package",
  "Bayesian MSDL",
  "Bayesian contaminated MSDL"
)

PaperPlotTheme <- function(BaseSize = 16) {
  theme_classic(base_size = BaseSize) +
    theme(
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.7),
      axis.ticks = element_line(color = "black", linewidth = 0.7),
      axis.ticks.length = grid::unit(0.20, "cm"),
      axis.text = element_text(color = "black", size = BaseSize),
      axis.title = element_text(color = "black", size = BaseSize + 1),
      strip.background = element_blank(),
      strip.text = element_text(color = "black", size = BaseSize + 1),
      legend.position = "top",
      legend.title = element_text(size = BaseSize),
      legend.text = element_text(size = BaseSize),
      plot.title = element_blank(),
      plot.subtitle = element_blank()
    )
}

GetPrettyBreaks <- function(X, N = 8) {
  X <- X[is.finite(X)]
  
  if (length(X) == 0) {
    return(NULL)
  }
  
  Breaks <- pretty(range(X), n = N)
  Breaks[Breaks >= min(X) & Breaks <= max(X)]
}

GetPrettyIntegerBreaks <- function(X, N = 8) {
  Breaks <- GetPrettyBreaks(X, N = N)
  
  if (is.null(Breaks)) {
    return(NULL)
  }
  
  sort(unique(round(Breaks)))
}

GetSampleSkewness <- function(X) {
  X <- as.numeric(X)
  X <- X[is.finite(X)]
  
  if (length(X) < 2) {
    return(NA_real_)
  }
  
  CenteredX <- X - mean(X)
  Moment2 <- mean(CenteredX^2)
  Moment3 <- mean(CenteredX^3)
  
  if (Moment2 <= 0) {
    return(NA_real_)
  }
  
  Moment3/Moment2^(3/2)
}

GetSampleKurtosis <- function(X) {
  X <- as.numeric(X)
  X <- X[is.finite(X)]
  
  if (length(X) < 2) {
    return(NA_real_)
  }
  
  CenteredX <- X - mean(X)
  Moment2 <- mean(CenteredX^2)
  Moment4 <- mean(CenteredX^4)
  
  if (Moment2 <= 0) {
    return(NA_real_)
  }
  
  Moment4/Moment2^2
}

BuildMotivatingDataSummary <- function(SubjectData, TreatmentName, ResponseName) {
  BuildOneSummary <- function(DataFrame, GroupLabel) {
    ResponseVector <- DataFrame[[ResponseName]]
    Quantiles <- quantile(ResponseVector, probs = c(0.25, 0.50, 0.75), names = FALSE)
    
    data.frame(
      Group = GroupLabel,
      N = nrow(DataFrame),
      Mean = round(mean(ResponseVector), 1),
      SD = round(sd(ResponseVector), 2),
      Q1 = round(Quantiles[1], 1),
      Median = round(Quantiles[2], 1),
      Q3 = round(Quantiles[3], 1),
      Mode = round(GetSampleMode(ResponseVector), 0),
      Minimum = round(min(ResponseVector), 0),
      Maximum = round(max(ResponseVector), 0),
      Skewness = round(GetSampleSkewness(ResponseVector), 2),
      Kurtosis = round(GetSampleKurtosis(ResponseVector), 2),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }
  
  OverallSummary <- BuildOneSummary(
    DataFrame = SubjectData,
    GroupLabel = "Overall"
  )
  
  TreatmentLevels <- if (is.factor(SubjectData[[TreatmentName]])) {
    levels(droplevels(SubjectData[[TreatmentName]]))
  } else {
    sort(unique(SubjectData[[TreatmentName]]))
  }
  
  TreatmentSummaryList <- lapply(
    TreatmentLevels,
    function(TreatmentLevel) {
      BuildOneSummary(
        DataFrame = SubjectData[SubjectData[[TreatmentName]] == TreatmentLevel, , drop = FALSE],
        GroupLabel = as.character(TreatmentLevel)
      )
    }
  )
  
  bind_rows(OverallSummary, bind_rows(TreatmentSummaryList))
}

SaveMotivatingDataSummaryTex <- function(MotivatingDataSummary, FilePath) {
  MotivatingTable <- MotivatingDataSummary
  
  names(MotivatingTable) <- c(
    "Group",
    "$n$",
    "Mean",
    "SD",
    "$Q_1$",
    "Median",
    "$Q_3$",
    "Mode",
    "Min",
    "Max",
    "Skewness",
    "Kurtosis"
  )
  
  MotivatingXtable <- xtable::xtable(
    MotivatingTable,
    caption = paste(
      "Descriptive statistics for the change in the number of seizures,",
      "defined as the 8-week follow-up seizure total minus the 8-week baseline seizure count."
    ),
    label = "tab:motivating-data-summary",
    align = c(
      "l",
      "l",
      "r",
      "r",
      "r",
      "r",
      "r",
      "r",
      "r",
      "r",
      "r",
      "r",
      "r"
    ),
    digits = c(
      0,
      0,
      0,
      1,
      2,
      1,
      1,
      1,
      0,
      0,
      0,
      2,
      2
    )
  )
  
  print(
    MotivatingXtable,
    file = FilePath,
    include.rownames = FALSE,
    caption.placement = "top",
    sanitize.text.function = identity,
    sanitize.colnames.function = identity,
    floating = TRUE,
    table.placement = "htbp"
  )
}

PrepareEpilepsyChangeData <- function() {
  data("epilepsy", package = "HSAUR2")
  
  SubjectData <- epilepsy %>%
    mutate(
      Subject = factor(subject),
      Treatment = factor(
        dplyr::case_when(
          as.character(treatment) %in% c("placebo", "Placebo") ~ "Placebo",
          as.character(treatment) %in% c("progabide", "Progabide") ~ "Progabide",
          TRUE ~ as.character(treatment)
        ),
        levels = c("Placebo", "Progabide")
      ),
      Base = base,
      SeizureRate = seizure.rate
    ) %>%
    group_by(Subject, Treatment, Base) %>%
    summarise(
      FollowupTotal = sum(SeizureRate),
      .groups = "drop"
    ) %>%
    mutate(
      Y = as.integer(FollowupTotal - Base),
      LogBase = log(Base + 1),
      LogBaseZ = as.numeric(scale(LogBase))
    )
  
  list(
    SubjectData = SubjectData
  )
}

LoadOrRunJagsFit <- function(RunModel, FitFile, FitFunction, FitArguments, ModelLabel) {
  ShouldRun <- RunModel || !file.exists(FitFile)
  
  if (ShouldRun && !RunModel && !file.exists(FitFile)) {
    cat("\n")
    cat(ModelLabel, "cache file not found. Running model instead.\n")
  }
  
  if (ShouldRun) {
    cat("\n")
    cat("Running", ModelLabel, "\n")
    cat(paste(rep("-", nchar(ModelLabel) + 8), collapse = ""), "\n")
    
    FitObject <- do.call(FitFunction, FitArguments)
    
    CachedObject <- FitObject
    CachedObject$JagsModel <- NULL
    CachedObject$CacheInfo <- list(
      ModelLabel = ModelLabel,
      SavedAt = Sys.time(),
      FitArguments = FitArguments
    )
    
    saveRDS(
      CachedObject,
      file = FitFile
    )
    
    cat("\n")
    cat("Saved", ModelLabel, "fit to", FitFile, "\n")
    
    CachedObject
  } else {
    cat("\n")
    cat("Loading", ModelLabel, "fit from", FitFile, "\n")
    
    FitObject <- readRDS(FitFile)
    
    if (!("Samples" %in% names(FitObject))) {
      stop(paste("Cached fit for", ModelLabel, "does not contain Samples."))
    }
    
    FitObject
  }
}

FitUncontaminatedMsdlRegressionJags <- function(
    Y,
    X,
    XiCenter = 0L,
    MuXi = 25,
    SizeXi = 1.315789,
    ZeroConst = 1000,
    NumChains = 3,
    Adapt = 2000,
    Burn = 8000,
    Iter = 12000,
    Thin = 1,
    Seed = 20260421
) {
  Y <- as.integer(Y)
  X <- as.matrix(X)
  
  SampleSize <- length(Y)
  CovariateCount <- ncol(X)
  
  if (nrow(X) != SampleSize) {
    stop("Y and X have incompatible dimensions.")
  }
  if (SampleSize < 2) {
    stop("Y must contain at least two observations.")
  }
  
  if (is.null(XiCenter)) {
    XiCenter <- GetSampleMode(Y)
  }
  XiCenter <- as.integer(XiCenter)
  
  OlsFit <- lm(Y ~ X - 1)
  BetaInit <- coef(OlsFit)
  BetaInit[is.na(BetaInit)] <- 0
  
  AlphaMarginInit <- max(sd(Y), 1)
  LogAlphaMarginMean <- log(AlphaMarginInit)
  
  ModelString <- "
    model {
        for (k in 1:K) {
            Beta[k] ~ dnorm(0, 1.0E-2)
        }

        LogAlphaMargin ~ dnorm(LogAlphaMarginMeanData, 0.1)
        AlphaMargin <- exp(LogAlphaMargin)

        PiXi <- SizeXiData/(SizeXiData + MuXiData)

        XiPlus ~ dnegbin(PiXi, SizeXiData)
        XiMinus ~ dnegbin(PiXi, SizeXiData)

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
            A[i] <- 0.5*(Alpha + Mu[i] - Xi)
            B[i] <- 0.5*(Alpha - Mu[i] + Xi)

            IsLeft[i] <- step(Xi - Y[i] - 0.5)
            LeftPow[i] <- Xi - Y[i]
            RightPow[i] <- Y[i] - Xi

            LogLik[i] <- -log(1 + Alpha) +
                IsLeft[i]*LeftPow[i]*log(B[i]/(1 + B[i])) +
                (1 - IsLeft[i])*RightPow[i]*log(A[i]/(1 + A[i]))

            PoisMean[i] <- ZeroConstData - LogLik[i]
            Zeros[i] ~ dpois(PoisMean[i])
        }
    }
  "
  
  DataList <- list(
    Y = Y,
    X = X,
    Zeros = rep(0L, SampleSize),
    N = as.integer(SampleSize),
    K = as.integer(CovariateCount),
    MuXiData = as.numeric(MuXi),
    SizeXiData = as.numeric(SizeXi),
    XiCenterData = as.integer(XiCenter),
    ZeroConstData = as.numeric(ZeroConst),
    LogAlphaMarginMeanData = as.numeric(LogAlphaMarginMean)
  )
  
  Keep <- c(
    "Beta",
    "Alpha",
    "AlphaMargin",
    "LogAlphaMargin",
    "Xi",
    "Mu",
    "LogLik"
  )
  
  set.seed(Seed)
  
  InitsList <- lapply(
    seq_len(NumChains),
    function(Chain) {
      RngNames <- c(
        "base::Wichmann-Hill",
        "base::Marsaglia-Multicarry",
        "base::Super-Duper",
        "base::Mersenne-Twister"
      )
      
      list(
        Beta = as.numeric(BetaInit + rnorm(CovariateCount, 0, 0.25)),
        LogAlphaMargin = rnorm(1, LogAlphaMarginMean, 0.1),
        XiPlus = 0L,
        XiMinus = 0L,
        .RNG.name = RngNames[((Chain - 1) %% length(RngNames)) + 1],
        .RNG.seed = as.integer(Seed + Chain)
      )
    }
  )
  
  RunJagsFit <- runjags::run.jags(
    model = ModelString,
    monitor = Keep,
    data = DataList,
    inits = InitsList,
    n.chains = NumChains,
    adapt = Adapt,
    burnin = Burn,
    sample = Iter,
    thin = Thin,
    method = "parallel",
    summarise = FALSE,
    silent.jags = TRUE
  )
  
  Samples <- coda::as.mcmc.list(RunJagsFit)
  
  list(
    Samples = Samples,
    JagsModel = NULL,
    RunJagsFit = RunJagsFit,
    DataList = DataList,
    ModelString = ModelString,
    XiCenter = XiCenter
  )
}

FitContaminatedMsdlRegressionJags <- function(
    Y,
    X,
    XiCenter = 0L,
    MuXi = 25,
    SizeXi = 1.315789,
    EtaPriorShape = 0.001,
    EtaPriorRate = 0.001,
    ZeroConst = 1000,
    NumChains = 3,
    Adapt = 2000,
    Burn = 10000,
    Iter = 14000,
    Thin = 1,
    Seed = 20260422
) {
  Y <- as.integer(Y)
  X <- as.matrix(X)
  
  SampleSize <- length(Y)
  CovariateCount <- ncol(X)
  
  if (nrow(X) != SampleSize) {
    stop("Y and X have incompatible dimensions.")
  }
  if (SampleSize < 2) {
    stop("Y must contain at least two observations.")
  }
  
  if (is.null(XiCenter)) {
    XiCenter <- GetSampleMode(Y)
  }
  XiCenter <- as.integer(XiCenter)
  
  OlsFit <- lm(Y ~ X - 1)
  BetaInit <- coef(OlsFit)
  BetaInit[is.na(BetaInit)] <- 0
  
  AlphaMarginInit <- max(sd(Y), 1)
  LogAlphaMarginMean <- log(AlphaMarginInit)
  
  ModelString <- "
    model {
        for (k in 1:K) {
            Beta[k] ~ dnorm(0, 1.0E-2)
        }

        LogAlphaMargin ~ dnorm(LogAlphaMarginMeanData, 0.1)
        AlphaMargin <- exp(LogAlphaMargin)

        PiXi <- SizeXiData/(SizeXiData + MuXiData)

        XiPlus ~ dnegbin(PiXi, SizeXiData)
        XiMinus ~ dnegbin(PiXi, SizeXiData)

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
        AlphaCont <- Alpha*EtaCont

        for (i in 1:N) {
            AClean[i] <- 0.5*(Alpha + Mu[i] - Xi)
            BClean[i] <- 0.5*(Alpha - Mu[i] + Xi)

            ACont[i] <- 0.5*(AlphaCont + Mu[i] - Xi)
            BCont[i] <- 0.5*(AlphaCont - Mu[i] + Xi)

            IsLeft[i] <- step(Xi - Y[i] - 0.5)
            LeftPow[i] <- Xi - Y[i]
            RightPow[i] <- Y[i] - Xi

            LogLikClean[i] <- -log(1 + Alpha) +
                IsLeft[i]*LeftPow[i]*log(BClean[i]/(1 + BClean[i])) +
                (1 - IsLeft[i])*RightPow[i]*log(AClean[i]/(1 + AClean[i]))

            LogLikCont[i] <- -log(1 + AlphaCont) +
                IsLeft[i]*LeftPow[i]*log(BCont[i]/(1 + BCont[i])) +
                (1 - IsLeft[i])*RightPow[i]*log(ACont[i]/(1 + ACont[i]))

            MaxLogLik[i] <- max(LogLikClean[i], LogLikCont[i])

            MixMassScaled[i] <- (1 - Delta)*exp(LogLikClean[i] - MaxLogLik[i]) +
                Delta*exp(LogLikCont[i] - MaxLogLik[i])

            LogLik[i] <- MaxLogLik[i] + log(MixMassScaled[i])

            PoisMean[i] <- ZeroConstData - LogLik[i]
            Zeros[i] ~ dpois(PoisMean[i])
        }
    }
  "
  
  DataList <- list(
    Y = Y,
    X = X,
    Zeros = rep(0L, SampleSize),
    N = as.integer(SampleSize),
    K = as.integer(CovariateCount),
    MuXiData = as.numeric(MuXi),
    SizeXiData = as.numeric(SizeXi),
    XiCenterData = as.integer(XiCenter),
    EtaPriorShapeData = as.numeric(EtaPriorShape),
    EtaPriorRateData = as.numeric(EtaPriorRate),
    ZeroConstData = as.numeric(ZeroConst),
    LogAlphaMarginMeanData = as.numeric(LogAlphaMarginMean)
  )
  
  Keep <- c(
    "Beta",
    "Alpha",
    "AlphaMargin",
    "LogAlphaMargin",
    "Xi",
    "Delta",
    "EtaCont",
    "AlphaCont",
    "Mu",
    "LogLik"
  )
  
  set.seed(Seed)
  
  InitsList <- lapply(
    seq_len(NumChains),
    function(Chain) {
      RngNames <- c(
        "base::Wichmann-Hill",
        "base::Marsaglia-Multicarry",
        "base::Super-Duper",
        "base::Mersenne-Twister"
      )
      
      EtaStartValues <- c(1.5, 3, 8, 15)
      
      list(
        Beta = as.numeric(BetaInit + rnorm(CovariateCount, 0, 0.25)),
        LogAlphaMargin = rnorm(1, LogAlphaMarginMean, 0.1),
        XiPlus = 0L,
        XiMinus = 0L,
        Delta = runif(1, 0.05, 0.20),
        EtaCont = EtaStartValues[((Chain - 1) %% length(EtaStartValues)) + 1],
        .RNG.name = RngNames[((Chain - 1) %% length(RngNames)) + 1],
        .RNG.seed = as.integer(Seed + Chain)
      )
    }
  )
  
  RunJagsFit <- runjags::run.jags(
    model = ModelString,
    monitor = Keep,
    data = DataList,
    inits = InitsList,
    n.chains = NumChains,
    adapt = Adapt,
    burnin = Burn,
    sample = Iter,
    thin = Thin,
    method = "parallel",
    summarise = FALSE,
    silent.jags = TRUE
  )
  
  Samples <- coda::as.mcmc.list(RunJagsFit)
  
  list(
    Samples = Samples,
    JagsModel = NULL,
    RunJagsFit = RunJagsFit,
    DataList = DataList,
    ModelString = ModelString,
    XiCenter = XiCenter
  )
}

ComputeLooFromSamples <- function(SamplesObject) {
  LogLikMatrix <- ExtractIndexedMatrix(SamplesObject, Stem = "LogLik")
  ChainId <- rep(seq_along(SamplesObject), times = sapply(SamplesObject, nrow))
  RelativeEfficiency <- loo::relative_eff(exp(LogLikMatrix), chain_id = ChainId)
  
  loo::loo(LogLikMatrix, r_eff = RelativeEfficiency)
}

BuildMuHat <- function(SamplesObject) {
  MuMatrix <- ExtractIndexedMatrix(SamplesObject, Stem = "Mu")
  colMeans(MuMatrix)
}

BuildTreatmentMeanSummary <- function(
    SubjectData,
    TreatmentName,
    ResponseName,
    PackageMu,
    BayesMuUncontaminated,
    BayesMuContaminated
) {
  SubjectData %>%
    mutate(
      PackageMu = PackageMu,
      BayesMuUncontaminated = BayesMuUncontaminated,
      BayesMuContaminated = BayesMuContaminated
    ) %>%
    group_by(across(all_of(TreatmentName))) %>%
    summarise(
      MeanObservedY = mean(.data[[ResponseName]]),
      MeanPackageMu = mean(PackageMu),
      MeanBayesMuUncontaminated = mean(BayesMuUncontaminated),
      MeanBayesMuContaminated = mean(BayesMuContaminated),
      .groups = "drop"
    )
}

BuildCounterfactualData <- function(SubjectData, RegressionPlan, TreatmentLevel) {
  if (!(TreatmentLevel %in% RegressionPlan$TreatmentLevels)) {
    stop(
      paste(
        "TreatmentLevel must be one of:",
        paste(RegressionPlan$TreatmentLevels, collapse = ", ")
      )
    )
  }
  
  CounterfactualData <- SubjectData
  
  if (is.factor(CounterfactualData[[RegressionPlan$TreatmentName]])) {
    CounterfactualData[[RegressionPlan$TreatmentName]] <- factor(
      rep(TreatmentLevel, nrow(CounterfactualData)),
      levels = RegressionPlan$TreatmentLevels
    )
  } else {
    CounterfactualData[[RegressionPlan$TreatmentName]] <- rep(
      TreatmentLevel,
      nrow(CounterfactualData)
    )
  }
  
  CounterfactualData
}

BuildCounterfactualDesignMatrix <- function(SubjectData, RegressionPlan, TreatmentLevel) {
  CounterfactualData <- BuildCounterfactualData(
    SubjectData = SubjectData,
    RegressionPlan = RegressionPlan,
    TreatmentLevel = TreatmentLevel
  )
  
  CounterfactualMatrix <- model.matrix(
    object = delete.response(RegressionPlan$TermsObject),
    data = CounterfactualData,
    contrasts.arg = RegressionPlan$Contrasts,
    xlev = RegressionPlan$Xlevels
  )
  
  AlignDesignMatrixColumns(
    MatrixData = CounterfactualMatrix,
    TargetNames = RegressionPlan$CovariateNames
  )
}

ComputeMarginalMeanDraws <- function(SamplesObject, DesignMatrix) {
  BetaMatrix <- ExtractBetaMatrix(SamplesObject)
  FittedMuMatrix <- BetaMatrix%*%t(DesignMatrix)
  rowMeans(FittedMuMatrix)
}

SummarizeDraws <- function(Draws, ModelLabel, TreatmentLabel) {
  data.frame(
    Model = ModelLabel,
    Treatment = TreatmentLabel,
    PostMean = mean(Draws),
    PostMedian = median(Draws),
    PostSD = sd(Draws),
    Lower95 = quantile(Draws, probs = 0.025),
    Upper95 = quantile(Draws, probs = 0.975),
    row.names = NULL
  )
}

BuildMarginalMeanResults <- function(SamplesObjectList, ModelLabels, SubjectData, RegressionPlan) {
  SummaryList <- vector("list", length(SamplesObjectList)*length(RegressionPlan$TreatmentLevels))
  DrawList <- vector("list", length(SamplesObjectList)*length(RegressionPlan$TreatmentLevels))
  DesignMatrixList <- vector("list", length(RegressionPlan$TreatmentLevels))
  names(DesignMatrixList) <- RegressionPlan$TreatmentLevels
  
  for (TreatmentLevel in RegressionPlan$TreatmentLevels) {
    DesignMatrixList[[TreatmentLevel]] <- BuildCounterfactualDesignMatrix(
      SubjectData = SubjectData,
      RegressionPlan = RegressionPlan,
      TreatmentLevel = TreatmentLevel
    )
  }
  
  Counter <- 1
  
  for (ModelIndex in seq_along(SamplesObjectList)) {
    for (TreatmentLevel in RegressionPlan$TreatmentLevels) {
      MarginalDraws <- ComputeMarginalMeanDraws(
        SamplesObject = SamplesObjectList[[ModelIndex]],
        DesignMatrix = DesignMatrixList[[TreatmentLevel]]
      )
      
      SummaryList[[Counter]] <- SummarizeDraws(
        Draws = MarginalDraws,
        ModelLabel = ModelLabels[ModelIndex],
        TreatmentLabel = TreatmentLevel
      )
      
      DrawList[[Counter]] <- data.frame(
        Model = ModelLabels[ModelIndex],
        Treatment = TreatmentLevel,
        Draw = seq_along(MarginalDraws),
        MarginalMean = MarginalDraws,
        stringsAsFactors = FALSE,
        row.names = NULL
      )
      
      Counter <- Counter + 1
    }
  }
  
  MarginalSummary <- bind_rows(SummaryList)
  MarginalDrawsFrame <- bind_rows(DrawList)
  
  MarginalSummary$Treatment <- factor(
    MarginalSummary$Treatment,
    levels = RegressionPlan$TreatmentLevels
  )
  MarginalDrawsFrame$Treatment <- factor(
    MarginalDrawsFrame$Treatment,
    levels = RegressionPlan$TreatmentLevels
  )
  
  MarginalSummary$Model <- factor(MarginalSummary$Model, levels = ModelLabels)
  MarginalDrawsFrame$Model <- factor(MarginalDrawsFrame$Model, levels = ModelLabels)
  
  list(
    Summary = MarginalSummary,
    Draws = MarginalDrawsFrame,
    DesignMatrices = DesignMatrixList
  )
}

BuildMarginalContrastResults <- function(
    MarginalDrawsFrame,
    ModelLabels,
    ContrastNumerator,
    ContrastDenominator
) {
  RequiredColumns <- c(
    "Model",
    "Treatment",
    "Draw",
    "MarginalMean"
  )
  
  MissingColumns <- setdiff(RequiredColumns, names(MarginalDrawsFrame))
  
  if (length(MissingColumns) > 0) {
    stop(
      paste(
        "MarginalDrawsFrame is missing:",
        paste(MissingColumns, collapse = ", ")
      )
    )
  }
  
  ContrastLabel <- paste0(ContrastNumerator, " - ", ContrastDenominator)
  
  DrawList <- lapply(
    ModelLabels,
    function(CurrentModel) {
      ModelFrame <- MarginalDrawsFrame %>%
        filter(as.character(Model) == CurrentModel)
      
      NumeratorFrame <- ModelFrame %>%
        filter(as.character(Treatment) == ContrastNumerator) %>%
        arrange(Draw)
      
      DenominatorFrame <- ModelFrame %>%
        filter(as.character(Treatment) == ContrastDenominator) %>%
        arrange(Draw)
      
      if (nrow(NumeratorFrame) == 0) {
        stop(paste("No marginal draws found for", ContrastNumerator, "in model", CurrentModel))
      }
      
      if (nrow(DenominatorFrame) == 0) {
        stop(paste("No marginal draws found for", ContrastDenominator, "in model", CurrentModel))
      }
      
      if (nrow(NumeratorFrame) != nrow(DenominatorFrame)) {
        stop(paste("Unequal numbers of marginal draws for contrast in model", CurrentModel))
      }
      
      if (!identical(NumeratorFrame$Draw, DenominatorFrame$Draw)) {
        stop(paste("Draw indices do not align for contrast in model", CurrentModel))
      }
      
      data.frame(
        Model = CurrentModel,
        Contrast = ContrastLabel,
        Draw = NumeratorFrame$Draw,
        MarginalContrast = NumeratorFrame$MarginalMean - DenominatorFrame$MarginalMean,
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    }
  )
  
  ContrastDrawsFrame <- dplyr::bind_rows(DrawList)
  
  SummaryList <- lapply(
    ModelLabels,
    function(CurrentModel) {
      ContrastDraws <- ContrastDrawsFrame$MarginalContrast[
        ContrastDrawsFrame$Model == CurrentModel
      ]
      
      data.frame(
        Model = CurrentModel,
        Contrast = ContrastLabel,
        PostMean = mean(ContrastDraws),
        PostMedian = median(ContrastDraws),
        PostSD = sd(ContrastDraws),
        Lower95 = quantile(ContrastDraws, probs = 0.025),
        Upper95 = quantile(ContrastDraws, probs = 0.975),
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    }
  )
  
  ContrastSummary <- dplyr::bind_rows(SummaryList)
  
  ContrastSummary$Model <- factor(
    ContrastSummary$Model,
    levels = ModelLabels
  )
  
  ContrastDrawsFrame$Model <- factor(
    ContrastDrawsFrame$Model,
    levels = ModelLabels
  )
  
  list(
    Summary = ContrastSummary,
    Draws = ContrastDrawsFrame
  )
}

GetIndexedParameterColumns <- function(ColumnNames, Prefix) {
  Pattern <- paste0("^", Prefix, "\\[([0-9]+)\\]$")
  Matches <- grepl(Pattern, ColumnNames)
  
  MatchedNames <- ColumnNames[Matches]
  MatchedIndex <- as.integer(sub(Pattern, "\\1", MatchedNames))
  
  MatchedNames[order(MatchedIndex)]
}

ExtractMuMatrixDharma <- function(SamplesObject, SubjectCount = NULL) {
  PosteriorMatrix <- as.matrix(SamplesObject)
  MuColumns <- GetIndexedParameterColumns(colnames(PosteriorMatrix), "Mu")
  
  if (length(MuColumns) == 0) {
    stop("No Mu[i] columns were found in the posterior samples.")
  }
  
  MuMatrix <- as.matrix(PosteriorMatrix[, MuColumns, drop = FALSE])
  
  if (!is.null(SubjectCount) && ncol(MuMatrix) != SubjectCount) {
    stop("The number of Mu[i] columns does not match SubjectCount.")
  }
  
  MuMatrix
}

GetPqMatrix <- function(MuMatrix, AlphaDraws, XiDraws) {
  DrawCount <- nrow(MuMatrix)
  SubjectCount <- ncol(MuMatrix)
  
  AlphaMatrix <- matrix(AlphaDraws, nrow = DrawCount, ncol = SubjectCount)
  XiMatrix <- matrix(XiDraws, nrow = DrawCount, ncol = SubjectCount)
  
  PMatrix <- (AlphaMatrix + MuMatrix - XiMatrix)/(2 + AlphaMatrix + MuMatrix - XiMatrix)
  QMatrix <- (AlphaMatrix - MuMatrix + XiMatrix)/(2 + AlphaMatrix - MuMatrix + XiMatrix)
  
  if (any(!is.finite(PMatrix)) || any(!is.finite(QMatrix))) {
    stop("Non-finite values detected in P or Q.")
  }
  if (any(PMatrix <= 0 | PMatrix >= 1) || any(QMatrix <= 0 | QMatrix >= 1)) {
    stop("Some derived P or Q values lie outside (0, 1).")
  }
  
  list(
    PMatrix = PMatrix,
    QMatrix = QMatrix,
    XiMatrix = XiMatrix
  )
}

SimulateMsdlFromPq <- function(PMatrix, QMatrix, XiMatrix) {
  DrawCount <- nrow(PMatrix)
  SubjectCount <- ncol(PMatrix)
  
  RightGeom <- matrix(
    rgeom(DrawCount*SubjectCount, prob = c(1 - PMatrix)),
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  LeftGeom <- matrix(
    rgeom(DrawCount*SubjectCount, prob = c(1 - QMatrix)),
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  storage.mode(XiMatrix) <- "integer"
  
  XiMatrix + RightGeom - LeftGeom
}

ExpandRowsByRepCount <- function(MatrixData, RepCount) {
  if (RepCount < 1 || RepCount != as.integer(RepCount)) {
    stop("RepCount must be a positive integer.")
  }
  
  if (RepCount == 1) {
    return(MatrixData)
  }
  
  MatrixData[rep(seq_len(nrow(MatrixData)), each = RepCount), , drop = FALSE]
}

BuildAlphaDrawsFromMargin <- function(MuMatrix, XiDraws, AlphaMarginDraws, Epsilon = 1.0E-8) {
  DrawCount <- nrow(MuMatrix)
  SubjectCount <- ncol(MuMatrix)
  
  XiDraws <- as.integer(round(as.numeric(XiDraws)))
  AlphaMarginDraws <- as.numeric(AlphaMarginDraws)
  
  XiMatrix <- matrix(
    XiDraws,
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  BoundaryDraws <- apply(abs(MuMatrix - XiMatrix), 1, max)
  
  AlphaDraws <- BoundaryDraws + pmax(AlphaMarginDraws, Epsilon)
  
  list(
    AlphaDraws = AlphaDraws,
    XiDraws = XiDraws
  )
}

SimulatePosteriorPredictiveUncontaminated <- function(
    SamplesObject,
    SubjectCount,
    Seed = 20260422,
    RepCount = 1
) {
  PosteriorMatrix <- as.matrix(SamplesObject)
  MuMatrix <- ExtractMuMatrixDharma(SamplesObject, SubjectCount = SubjectCount)
  
  if (!("AlphaMargin" %in% colnames(PosteriorMatrix))) {
    stop("Posterior samples must include AlphaMargin. Delete old cached fits and rerun the model.")
  }
  
  AlphaMarginDraws <- as.numeric(PosteriorMatrix[, "AlphaMargin"])
  XiDraws <- as.numeric(PosteriorMatrix[, "Xi"])
  
  MuMatrix <- ExpandRowsByRepCount(MuMatrix, RepCount)
  AlphaMarginDraws <- rep(AlphaMarginDraws, each = RepCount)
  XiDraws <- rep(XiDraws, each = RepCount)
  
  AlphaObject <- BuildAlphaDrawsFromMargin(
    MuMatrix = MuMatrix,
    XiDraws = XiDraws,
    AlphaMarginDraws = AlphaMarginDraws
  )
  
  set.seed(Seed)
  
  PqObject <- GetPqMatrix(
    MuMatrix = MuMatrix,
    AlphaDraws = AlphaObject$AlphaDraws,
    XiDraws = AlphaObject$XiDraws
  )
  
  SimulateMsdlFromPq(
    PMatrix = PqObject$PMatrix,
    QMatrix = PqObject$QMatrix,
    XiMatrix = PqObject$XiMatrix
  )
}

SimulatePosteriorPredictiveContaminated <- function(
    SamplesObject,
    SubjectCount,
    Seed = 20260423,
    RepCount = 1
) {
  PosteriorMatrix <- as.matrix(SamplesObject)
  MuMatrix <- ExtractMuMatrixDharma(SamplesObject, SubjectCount = SubjectCount)
  
  if (!("AlphaMargin" %in% colnames(PosteriorMatrix))) {
    stop("Posterior samples must include AlphaMargin. Delete old cached fits and rerun the model.")
  }
  
  AlphaMarginDraws <- as.numeric(PosteriorMatrix[, "AlphaMargin"])
  XiDraws <- as.numeric(PosteriorMatrix[, "Xi"])
  DeltaDraws <- as.numeric(PosteriorMatrix[, "Delta"])
  EtaContDraws <- as.numeric(PosteriorMatrix[, "EtaCont"])
  
  MuMatrix <- ExpandRowsByRepCount(MuMatrix, RepCount)
  AlphaMarginDraws <- rep(AlphaMarginDraws, each = RepCount)
  XiDraws <- rep(XiDraws, each = RepCount)
  DeltaDraws <- rep(DeltaDraws, each = RepCount)
  EtaContDraws <- rep(EtaContDraws, each = RepCount)
  
  AlphaObject <- BuildAlphaDrawsFromMargin(
    MuMatrix = MuMatrix,
    XiDraws = XiDraws,
    AlphaMarginDraws = AlphaMarginDraws
  )
  
  AlphaDraws <- AlphaObject$AlphaDraws
  XiDraws <- AlphaObject$XiDraws
  
  DrawCount <- nrow(MuMatrix)
  SubjectCount <- ncol(MuMatrix)
  
  set.seed(Seed)
  
  CleanPqObject <- GetPqMatrix(
    MuMatrix = MuMatrix,
    AlphaDraws = AlphaDraws,
    XiDraws = XiDraws
  )
  
  ContaminatedPqObject <- GetPqMatrix(
    MuMatrix = MuMatrix,
    AlphaDraws = AlphaDraws*EtaContDraws,
    XiDraws = XiDraws
  )
  
  SimulatedClean <- SimulateMsdlFromPq(
    PMatrix = CleanPqObject$PMatrix,
    QMatrix = CleanPqObject$QMatrix,
    XiMatrix = CleanPqObject$XiMatrix
  )
  
  SimulatedContaminated <- SimulateMsdlFromPq(
    PMatrix = ContaminatedPqObject$PMatrix,
    QMatrix = ContaminatedPqObject$QMatrix,
    XiMatrix = ContaminatedPqObject$XiMatrix
  )
  
  DeltaMatrix <- matrix(
    DeltaDraws,
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  ContaminationMask <- matrix(
    rbinom(DrawCount*SubjectCount, size = 1, prob = c(DeltaMatrix)),
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  (1 - ContaminationMask)*SimulatedClean + ContaminationMask*SimulatedContaminated
}

BuildKldFrame <- function(
    SamplesObject,
    SubjectData,
    TreatmentName,
    ResponseName,
    ModelLabel,
    ScoreThreshold = 0.8
) {
  LogLikMatrix <- ExtractIndexedMatrix(SamplesObject, Stem = "LogLik")
  KldValues <- KldFromLogLikMatrix(LogLikMatrix)
  InfluenceScore <- InfluenceScoreFromKld(KldValues)
  KldThreshold <- KldThresholdFromScore(ScoreThreshold)
  
  SubjectColumn <- if ("Subject" %in% names(SubjectData)) {
    SubjectData$Subject
  } else {
    seq_along(KldValues)
  }
  
  data.frame(
    Observation = seq_along(KldValues),
    Subject = SubjectColumn,
    Treatment = SubjectData[[TreatmentName]],
    ObservedY = SubjectData[[ResponseName]],
    Model = ModelLabel,
    Kld = KldValues,
    InfluenceScore = InfluenceScore,
    Influential = factor(
      ifelse(KldValues >= KldThreshold, "Outlier", "No outlier"),
      levels = c("No outlier", "Outlier")
    ),
    stringsAsFactors = FALSE
  )
}

BuildRawDataPlots <- function(SubjectData, TreatmentName, ResponseName) {
  PlotData <- data.frame(
    PlotTreatment = SubjectData[[TreatmentName]],
    PlotResponse = SubjectData[[ResponseName]],
    stringsAsFactors = FALSE
  )
  
  RawCounts <- PlotData %>%
    group_by(PlotTreatment, PlotResponse) %>%
    summarise(N = n(), .groups = "drop")
  
  ResponseBreaks <- GetPrettyIntegerBreaks(PlotData$PlotResponse, N = 9)
  FrequencyBreaks <- GetPrettyIntegerBreaks(RawCounts$N, N = 6)
  
  PlotBox <- ggplot(
    PlotData,
    aes(
      x = PlotTreatment,
      y = PlotResponse,
      color = PlotTreatment
    )
  ) +
    geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.8) +
    geom_jitter(width = 0.12, height = 0, alpha = 0.80, size = 2.0) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.8, color = "black") +
    scale_color_manual(values = PaperPalette) +
    scale_y_continuous(breaks = ResponseBreaks) +
    labs(
      x = NULL,
      y = "Change in number of seizures",
      color = NULL
    ) +
    PaperPlotTheme() +
    theme(legend.position = "none")
  
  PlotDiscrete <- ggplot(
    RawCounts,
    aes(
      x = PlotResponse,
      y = N,
      fill = PlotTreatment
    )
  ) +
    geom_col(width = 0.8, alpha = 0.90) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.8, color = "black") +
    facet_wrap(~ PlotTreatment, ncol = 1) +
    scale_fill_manual(values = PaperPalette) +
    scale_x_continuous(breaks = ResponseBreaks) +
    scale_y_continuous(breaks = FrequencyBreaks, expand = expansion(mult = c(0, 0.08))) +
    labs(
      x = "Change in number of seizures",
      y = "Frequency",
      fill = NULL
    ) +
    PaperPlotTheme() +
    theme(legend.position = "none")
  
  PlotNeedle <- ggplot(
    RawCounts,
    aes(
      x = PlotResponse,
      y = N,
      color = PlotTreatment
    )
  ) +
    geom_segment(
      aes(
        xend = PlotResponse,
        y = 0,
        yend = N
      ),
      linewidth = 1.0
    ) +
    geom_point(size = 2.7) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.8, color = "black") +
    facet_wrap(~ PlotTreatment, ncol = 1) +
    scale_color_manual(values = PaperPalette) +
    scale_x_continuous(breaks = ResponseBreaks) +
    scale_y_continuous(breaks = FrequencyBreaks, expand = expansion(mult = c(0, 0.08))) +
    labs(
      x = "Change in number of seizures",
      y = "Frequency",
      color = NULL
    ) +
    PaperPlotTheme() +
    theme(legend.position = "none")
  
  PlotViolin <- ggplot(
    PlotData,
    aes(
      x = PlotTreatment,
      y = PlotResponse,
      fill = PlotTreatment,
      color = PlotTreatment
    )
  ) +
    geom_violin(alpha = 0.35, trim = FALSE, linewidth = 0.8) +
    geom_boxplot(width = 0.14, outlier.shape = NA, alpha = 0.85, linewidth = 0.8) +
    geom_jitter(width = 0.10, height = 0, alpha = 0.75, size = 2.2) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.8, color = "black") +
    scale_fill_manual(values = PaperPalette) +
    scale_color_manual(values = PaperPalette) +
    scale_y_continuous(breaks = ResponseBreaks) +
    labs(
      x = NULL,
      y = "Change in number of seizures",
      fill = NULL,
      color = NULL
    ) +
    PaperPlotTheme() +
    theme(legend.position = "none")
  
  list(
    PlotBox = PlotBox,
    PlotDiscrete = PlotDiscrete,
    PlotNeedle = PlotNeedle,
    PlotViolin = PlotViolin
  )
}

BuildFittedLinePredictionData <- function(
    SubjectData,
    RegressionPlan,
    TreatmentDisplayOrder,
    GridLength = 100
) {
  LogBaseGrid <- seq(
    min(SubjectData$LogBase, na.rm = TRUE),
    max(SubjectData$LogBase, na.rm = TRUE),
    length.out = GridLength
  )
  
  LogBaseMean <- mean(SubjectData$LogBase, na.rm = TRUE)
  LogBaseSD <- sd(SubjectData$LogBase, na.rm = TRUE)
  
  PredictionList <- lapply(
    TreatmentDisplayOrder,
    function(TreatmentLevel) {
      data.frame(
        Treatment = factor(
          TreatmentLevel,
          levels = RegressionPlan$TreatmentLevels
        ),
        TreatmentDisplay = factor(
          TreatmentLevel,
          levels = TreatmentDisplayOrder
        ),
        LogBase = LogBaseGrid,
        LogBaseZ = as.numeric((LogBaseGrid - LogBaseMean)/LogBaseSD),
        stringsAsFactors = FALSE
      )
    }
  )
  
  PredictionData <- dplyr::bind_rows(PredictionList)
  
  PredictionMatrix <- model.matrix(
    object = delete.response(RegressionPlan$TermsObject),
    data = PredictionData,
    contrasts.arg = RegressionPlan$Contrasts,
    xlev = RegressionPlan$Xlevels
  )
  
  PredictionMatrix <- AlignDesignMatrixColumns(
    MatrixData = PredictionMatrix,
    TargetNames = RegressionPlan$CovariateNames
  )
  
  list(
    PredictionData = PredictionData,
    PredictionMatrix = PredictionMatrix
  )
}

BuildBayesianFittedLineSummary <- function(
    SamplesObject,
    PredictionObject,
    ModelLabel
) {
  BetaMatrix <- ExtractBetaMatrix(SamplesObject)
  FittedMatrix <- BetaMatrix%*%t(PredictionObject$PredictionMatrix)
  
  PredictionData <- PredictionObject$PredictionData
  
  data.frame(
    Model = ModelLabel,
    Treatment = PredictionData$TreatmentDisplay,
    LogBase = PredictionData$LogBase,
    LogBaseZ = PredictionData$LogBaseZ,
    FittedMean = colMeans(FittedMatrix),
    FittedMedian = apply(FittedMatrix, 2, median),
    Lower95 = apply(FittedMatrix, 2, quantile, probs = 0.025),
    Upper95 = apply(FittedMatrix, 2, quantile, probs = 0.975),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

DrawKeyModelBandLine <- function(Data, Params, Size) {
  FillColour <- if ("fill" %in% names(Data) && !is.na(Data$fill)) {
    Data$fill
  } else {
    Data$colour
  }
  
  LineColour <- if ("colour" %in% names(Data) && !is.na(Data$colour)) {
    Data$colour
  } else {
    "black"
  }
  
  LineType <- if ("linetype" %in% names(Data) && !is.na(Data$linetype)) {
    Data$linetype
  } else {
    1
  }
  
  LineWidth <- if ("linewidth" %in% names(Data) && is.finite(Data$linewidth)) {
    Data$linewidth
  } else {
    0.8
  }
  
  BandAlpha <- if ("alpha" %in% names(Data) && is.finite(Data$alpha)) {
    Data$alpha
  } else {
    0.18
  }
  
  grid::grobTree(
    grid::rectGrob(
      x = 0.5,
      y = 0.5,
      width = grid::unit(0.95, "npc"),
      height = grid::unit(0.72, "npc"),
      gp = grid::gpar(
        col = LineColour,
        fill = scales::alpha(FillColour, BandAlpha),
        lwd = 0.65,
        lty = LineType
      )
    ),
    grid::segmentsGrob(
      x0 = grid::unit(0.05, "npc"),
      x1 = grid::unit(0.95, "npc"),
      y0 = grid::unit(0.5, "npc"),
      y1 = grid::unit(0.5, "npc"),
      gp = grid::gpar(
        col = LineColour,
        lwd = LineWidth*2.845276,
        lty = LineType,
        lineend = "butt"
      )
    )
  )
}

BuildFittedMeanComparisonPlot <- function(
    SubjectDataDisplay,
    FittedLineData,
    TreatmentName,
    ResponseName,
    ModelLabels
) {
  PlotData <- SubjectDataDisplay %>%
    mutate(
      Treatment = factor(
        as.character(.data[[TreatmentName]]),
        levels = TreatmentDisplayOrder
      )
    )
  
  FittedLineData <- FittedLineData %>%
    mutate(
      Treatment = factor(
        as.character(Treatment),
        levels = TreatmentDisplayOrder
      ),
      Model = dplyr::case_when(
        as.character(Model) == "Bayesian MSDL" ~ "MSDL",
        as.character(Model) == "Bayesian contaminated MSDL" ~ "cMSDL",
        TRUE ~ as.character(Model)
      ),
      Model = factor(
        Model,
        levels = ModelLabels
      )
    )
  
  LineTypes <- c(
    "MSDL" = "solid",
    "cMSDL" = "dashed"
  )
  
  YBreaks <- GetPrettyIntegerBreaks(
    c(
      PlotData[[ResponseName]],
      FittedLineData$Lower95,
      FittedLineData$Upper95
    ),
    N = 8
  )
  
  ggplot() +
    geom_point(
      data = PlotData,
      aes(
        x = LogBase,
        y = .data[[ResponseName]],
        color = Treatment
      ),
      alpha = 0.72,
      size = 2.2,
      position = position_jitter(width = 0.025, height = 0),
      show.legend = FALSE
    ) +
    geom_ribbon(
      data = FittedLineData,
      aes(
        x = LogBase,
        ymin = Lower95,
        ymax = Upper95,
        fill = Model,
        color = Model,
        linetype = Model
      ),
      alpha = 0.22,
      linewidth = 0,
      show.legend = TRUE,
      key_glyph = DrawKeyModelBandLine
    ) +
    geom_line(
      data = FittedLineData,
      aes(
        x = LogBase,
        y = FittedMedian,
        color = Model,
        linetype = Model
      ),
      linewidth = 0.70,
      show.legend = FALSE
    ) +
    facet_wrap(~ Treatment, nrow = 1) +
    scale_color_manual(
      values = PaperPalette,
      breaks = ModelLabels,
      labels = ModelLabels,
      drop = FALSE,
      guide = "none"
    ) +
    scale_fill_manual(
      values = PaperPalette,
      breaks = ModelLabels,
      labels = ModelLabels,
      drop = FALSE,
      guide = guide_legend(
        override.aes = list(
          colour = unname(PaperPalette[ModelLabels]),
          fill = unname(PaperPalette[ModelLabels]),
          linetype = unname(LineTypes[ModelLabels]),
          linewidth = rep(0.90, length(ModelLabels)),
          alpha = rep(0.22, length(ModelLabels))
        )
      )
    ) +
    scale_linetype_manual(
      values = LineTypes,
      breaks = ModelLabels,
      labels = ModelLabels,
      drop = FALSE,
      guide = "none"
    ) +
    scale_x_continuous(
      breaks = GetPrettyBreaks(PlotData$LogBase, N = 6)
    ) +
    scale_y_continuous(
      breaks = YBreaks
    ) +
    labs(
      x = "Log(baseline seizure count + 1)",
      y = "Change in number of seizures",
      color = NULL,
      fill = NULL,
      linetype = NULL
    ) +
    PaperPlotTheme() +
    theme(
      legend.box = "horizontal",
      legend.key.width = grid::unit(1.8, "cm"),
      legend.key.height = grid::unit(0.80, "cm"),
      panel.spacing.x = grid::unit(0.9, "cm"),
      legend.box.spacing = grid::unit(0.05, "cm"),
      legend.margin = margin(t = 0, r = 0, b = -6, l = 0)
    )
}

PreparedData <- PrepareEpilepsyChangeData()

RegressionPlan <- BuildRegressionPlan(
  DataFrame = PreparedData$SubjectData,
  ResponseName = ResponseName,
  TreatmentName = TreatmentName,
  ModelCovariateNames = ModelCovariates
)

SubjectData <- RegressionPlan$AnalysisData

SubjectDataDisplay <- SubjectData %>%
  mutate(
    Treatment = factor(
      as.character(.data[[TreatmentName]]),
      levels = TreatmentDisplayOrder
    )
  )

MotivatingDataSummary <- BuildMotivatingDataSummary(
  SubjectData = SubjectDataDisplay,
  TreatmentName = RegressionPlan$TreatmentName,
  ResponseName = RegressionPlan$ResponseName
)

cat("\n")
cat("Motivating data summary\n")
cat("-----------------------\n")
print(MotivatingDataSummary, row.names = FALSE)

write.csv(
  MotivatingDataSummary,
  file = file.path(OutputDir, "MotivatingDataSummary.csv"),
  row.names = FALSE
)

SaveMotivatingDataSummaryTex(
  MotivatingDataSummary = MotivatingDataSummary,
  FilePath = file.path(OutputDir, "MotivatingDataSummary.tex")
)

Y <- as.integer(RegressionPlan$ResponseVector)
X <- RegressionPlan$DesignMatrix
CovariateNames <- RegressionPlan$CovariateNames

XiCenter <- GetSampleMode(Y)
XiGrid <- seq(XiCenter - 15L, XiCenter + 15L, by = 1L)

MarginalizationPlan <- list(
  TreatmentName = RegressionPlan$TreatmentName,
  TreatmentLevels = RegressionPlan$TreatmentLevels,
  MarginalizedCovariates = RegressionPlan$MarginalCovariateNames,
  Strategy = "Standardization over the observed empirical joint distribution of the non-treatment covariates"
)

cat("\n")
cat("Epilepsy change-score analysis\n")
cat("------------------------------\n")
cat("Response is 8-week follow-up total minus 8-week baseline.\n")
cat("Sample size:", length(Y), "\n")
cat("Response mean:", mean(Y), "\n")
cat("Response variance:", var(Y), "\n")
cat("Response mode:", GetSampleMode(Y), "\n")
cat("Response min:", min(Y), "\n")
cat("Response max:", max(Y), "\n")
cat("\n")
cat("Model formula\n")
cat("-------------\n")
print(RegressionPlan$Formula)
cat("\n")
cat("Model covariates\n")
cat("----------------\n")
print(RegressionPlan$ModelCovariateNames)
cat("\n")
cat("Design matrix columns\n")
cat("---------------------\n")
print(CovariateNames)
cat("\n")
cat("Marginalization plan\n")
cat("--------------------\n")
cat("Treatment variable:", MarginalizationPlan$TreatmentName, "\n")
cat("Treatment levels:", paste(MarginalizationPlan$TreatmentLevels, collapse = ", "), "\n")
cat(
  "Covariates marginalized over:",
  paste(MarginalizationPlan$MarginalizedCovariates, collapse = ", "),
  "\n"
)
cat("Strategy:", MarginalizationPlan$Strategy, "\n")

UncontaminatedFit <- LoadOrRunJagsFit(
  RunModel = RunUncontaminatedJags,
  FitFile = UncontaminatedFitFile,
  FitFunction = FitUncontaminatedMsdlRegressionJags,
  FitArguments = list(
    Y = Y,
    X = X,
    XiCenter = XiCenter,
    MuXi = 25,
    SizeXi = 1.315789,
    ZeroConst = 1000,
    NumChains = 3,
    Adapt = 2000,
    Burn = 8000,
    Iter = 12000,
    Thin = 1,
    Seed = BaseSeed
  ),
  ModelLabel = "Bayesian uncontaminated MSDL regression"
)

ContaminatedFit <- LoadOrRunJagsFit(
  RunModel = RunContaminatedJags,
  FitFile = ContaminatedFitFile,
  FitFunction = FitContaminatedMsdlRegressionJags,
  FitArguments = list(
    Y = Y,
    X = X,
    XiCenter = XiCenter,
    MuXi = 25,
    SizeXi = 1.315789,
    EtaPriorShape = 0.001,
    EtaPriorRate = 0.001,
    ZeroConst = 1000,
    NumChains = 3,
    Adapt = 2000,
    Burn = 10000,
    Iter = 14000,
    Thin = 1,
    Seed = BaseSeed + 1
  ),
  ModelLabel = "Bayesian contaminated MSDL regression"
)

UncontaminatedSamples <- UncontaminatedFit$Samples
ContaminatedSamples <- ContaminatedFit$Samples

UncontaminatedMatrix <- as.matrix(UncontaminatedSamples)
ContaminatedMatrix <- as.matrix(ContaminatedSamples)

UncontaminatedKeyNames <- c(
  paste0("Beta[", seq_along(CovariateNames), "]"),
  "Alpha",
  "AlphaMargin",
  "LogAlphaMargin",
  "Xi"
)

ContaminatedKeyNames <- c(
  paste0("Beta[", seq_along(CovariateNames), "]"),
  "Alpha",
  "AlphaMargin",
  "LogAlphaMargin",
  "Xi",
  "Delta",
  "EtaCont",
  "AlphaCont"
)

cat("\n")
cat("Posterior summary from coda: Bayesian uncontaminated model\n")
cat("----------------------------------------------------------\n")
print(summary(UncontaminatedSamples[, UncontaminatedKeyNames]))

cat("\n")
cat("Posterior summary from coda: Bayesian contaminated model\n")
cat("--------------------------------------------------------\n")
print(summary(ContaminatedSamples[, ContaminatedKeyNames]))

cat("\n")
cat("Gelman-Rubin PSRF: Bayesian uncontaminated model\n")
cat("------------------------------------------------\n")
print(
  gelman.diag(
    UncontaminatedSamples[, UncontaminatedKeyNames],
    autoburnin = FALSE,
    multivariate = FALSE
  )
)

cat("\n")
cat("Gelman-Rubin PSRF: Bayesian contaminated model\n")
cat("----------------------------------------------\n")
print(
  gelman.diag(
    ContaminatedSamples[, ContaminatedKeyNames],
    autoburnin = FALSE,
    multivariate = FALSE
  )
)

UncontaminatedParameterMap <- c(
  setNames(
    paste0("Beta[", seq_along(CovariateNames), "]"),
    CovariateNames
  ),
  Alpha = "Alpha",
  AlphaMargin = "AlphaMargin",
  LogAlphaMargin = "LogAlphaMargin",
  Xi = "Xi"
)

ContaminatedParameterMap <- c(
  setNames(
    paste0("Beta[", seq_along(CovariateNames), "]"),
    CovariateNames
  ),
  Alpha = "Alpha",
  AlphaMargin = "AlphaMargin",
  LogAlphaMargin = "LogAlphaMargin",
  Xi = "Xi",
  Delta = "Delta",
  EtaCont = "EtaCont",
  AlphaCont = "AlphaCont"
)

UncontaminatedSummary <- BuildPosteriorSummary(
  SamplesObject = UncontaminatedSamples,
  ParameterMap = UncontaminatedParameterMap
)

ContaminatedSummary <- BuildPosteriorSummary(
  SamplesObject = ContaminatedSamples,
  ParameterMap = ContaminatedParameterMap
)

cat("\n")
cat("Compact posterior summary: Bayesian uncontaminated model\n")
cat("--------------------------------------------------------\n")
print(UncontaminatedSummary, row.names = FALSE)

cat("\n")
cat("Compact posterior summary: Bayesian contaminated model\n")
cat("------------------------------------------------------\n")
print(ContaminatedSummary, row.names = FALSE)

cat("\n")
cat("Posterior mode of Xi\n")
cat("--------------------\n")
cat(
  "Bayesian uncontaminated Xi mode:",
  GetPosteriorModeDiscrete(round(UncontaminatedMatrix[, "Xi"])),
  "\n"
)
cat(
  "Bayesian contaminated Xi mode:",
  GetPosteriorModeDiscrete(round(ContaminatedMatrix[, "Xi"])),
  "\n"
)

cat("\n")
cat("Computing PSIS-LOO for Bayesian models\n")
cat("--------------------------------------\n")

LooUncontaminated <- ComputeLooFromSamples(UncontaminatedSamples)
LooContaminated <- ComputeLooFromSamples(ContaminatedSamples)
LooComparison <- loo::loo_compare(
  list(
    MSDL = LooUncontaminated,
    cMSDL = LooContaminated
  )
)

cat("\n")
cat("PSIS-LOO: Bayesian uncontaminated model\n")
cat("---------------------------------------\n")
print(LooUncontaminated)

cat("\n")
cat("PSIS-LOO: Bayesian contaminated model\n")
cat("-------------------------------------\n")
print(LooContaminated)

cat("\n")
cat("LOO comparison\n")
cat("--------------\n")
print(LooComparison)

cat("\n")
cat("Fitting package MSDL regression with sdlrm\n")
cat("------------------------------------------\n")

PackageFitStart <- sdlrm(
  RegressionPlan$Formula,
  data = SubjectData,
  xi = XiCenter
)

PackageModeProfile <- choose_mode(
  PackageFitStart,
  grid = XiGrid,
  trace = FALSE,
  plot = FALSE
)

BestPackageIndex <- which.max(PackageModeProfile$logLik)
BestPackageXi <- PackageModeProfile$grid[BestPackageIndex]
PackageFitBest <- PackageModeProfile[[BestPackageIndex]]

cat("\n")
cat("Package fit at sample-mode start\n")
cat("--------------------------------\n")
print(PackageFitStart)

cat("\n")
cat("Best package xi from profile likelihood:", BestPackageXi, "\n")

cat("\n")
cat("Best package fit\n")
cat("----------------\n")
print(PackageFitBest)

cat("\n")
cat("Summary of best package fit\n")
cat("---------------------------\n")
print(summary(PackageFitBest))

PackageSummary <- BuildPackageCoefficientSummary(PackageFitBest)

cat("\n")
cat("Package coefficient summary\n")
cat("---------------------------\n")
print(PackageSummary, row.names = FALSE)

cat("\n")
cat("Package fit criteria\n")
cat("--------------------\n")
cat("LogLik:", as.numeric(logLik(PackageFitBest)), "\n")
cat("AIC:", AIC(PackageFitBest), "\n")
cat("BIC:", AIC(PackageFitBest, k = log(PackageFitBest$nobs)), "\n")

PackageMuHat <- as.numeric(PackageFitBest$fitted.values)
PackageAlpha <- if ("alpha" %in% names(PackageFitBest)) {
  as.numeric(PackageFitBest$alpha)
} else if ("phi" %in% names(PackageFitBest)) {
  as.numeric(PackageFitBest$phi)
} else {
  NA_real_
}
BayesMuHatUncontaminated <- BuildMuHat(UncontaminatedSamples)
BayesMuHatContaminated <- BuildMuHat(ContaminatedSamples)

cat("\n")
cat("Package fitted alpha summary\n")
cat("--------------------------\n")
print(summary(PackageAlpha))

cat("\n")
cat("Correlation of fitted means\n")
cat("---------------------------\n")
cat("Package vs Bayesian uncontaminated:", cor(PackageMuHat, BayesMuHatUncontaminated), "\n")
cat("Package vs Bayesian contaminated:", cor(PackageMuHat, BayesMuHatContaminated), "\n")
cat(
  "Bayesian uncontaminated vs Bayesian contaminated:",
  cor(BayesMuHatUncontaminated, BayesMuHatContaminated),
  "\n"
)

TreatmentMeanSummary <- BuildTreatmentMeanSummary(
  SubjectData = SubjectData,
  TreatmentName = RegressionPlan$TreatmentName,
  ResponseName = RegressionPlan$ResponseName,
  PackageMu = PackageMuHat,
  BayesMuUncontaminated = BayesMuHatUncontaminated,
  BayesMuContaminated = BayesMuHatContaminated
)

TreatmentMeanSummary <- TreatmentMeanSummary %>%
  mutate(
    Treatment = factor(
      as.character(.data[[RegressionPlan$TreatmentName]]),
      levels = TreatmentDisplayOrder
    )
  ) %>%
  arrange(Treatment)

cat("\n")
cat("Observed and fitted means by treatment\n")
cat("--------------------------------------\n")
print(TreatmentMeanSummary, row.names = FALSE)

CoefficientComparison <- data.frame(
  Label = PackageSummary$Label,
  PackageEstimate = PackageSummary$Estimate,
  PackageLower95 = PackageSummary$Lower95,
  PackageUpper95 = PackageSummary$Upper95,
  BayesUncontaminatedMedian = UncontaminatedSummary$Median[
    match(PackageSummary$Label, UncontaminatedSummary$Label)
  ],
  BayesUncontaminatedLower95 = UncontaminatedSummary$Lower95[
    match(PackageSummary$Label, UncontaminatedSummary$Label)
  ],
  BayesUncontaminatedUpper95 = UncontaminatedSummary$Upper95[
    match(PackageSummary$Label, UncontaminatedSummary$Label)
  ],
  BayesContaminatedMedian = ContaminatedSummary$Median[
    match(PackageSummary$Label, ContaminatedSummary$Label)
  ],
  BayesContaminatedLower95 = ContaminatedSummary$Lower95[
    match(PackageSummary$Label, ContaminatedSummary$Label)
  ],
  BayesContaminatedUpper95 = ContaminatedSummary$Upper95[
    match(PackageSummary$Label, ContaminatedSummary$Label)
  ],
  stringsAsFactors = FALSE,
  row.names = NULL
)

ObservedVsFitted <- rbind(
  data.frame(
    Model = "sdlrm package",
    Observed = SubjectData[[RegressionPlan$ResponseName]],
    Fitted = PackageMuHat
  ),
  data.frame(
    Model = "Bayesian MSDL",
    Observed = SubjectData[[RegressionPlan$ResponseName]],
    Fitted = BayesMuHatUncontaminated
  ),
  data.frame(
    Model = "Bayesian contaminated MSDL",
    Observed = SubjectData[[RegressionPlan$ResponseName]],
    Fitted = BayesMuHatContaminated
  )
)

ObservedVsFitted <- ObservedVsFitted %>%
  mutate(
    Model = factor(
      Model,
      levels = ObservedFittedModelLabels
    )
  )

ObservedVsFittedPlot <- ggplot(
  ObservedVsFitted,
  aes(
    x = Fitted,
    y = Observed,
    color = Model
  )
) +
  geom_point(alpha = 0.85, size = 2.4) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, linewidth = 0.9, color = "black") +
  facet_wrap(~ Model, nrow = 1) +
  scale_color_manual(values = PaperPalette) +
  scale_x_continuous(breaks = GetPrettyBreaks(ObservedVsFitted$Fitted, N = 7)) +
  scale_y_continuous(breaks = GetPrettyIntegerBreaks(ObservedVsFitted$Observed, N = 8)) +
  labs(
    x = "Fitted mean",
    y = "Observed change in number of seizures",
    color = NULL
  ) +
  PaperPlotTheme() +
  theme(legend.position = "none")

FittedLinePredictionObject <- BuildFittedLinePredictionData(
  SubjectData = SubjectData,
  RegressionPlan = RegressionPlan,
  TreatmentDisplayOrder = TreatmentDisplayOrder,
  GridLength = 100
)

FittedLineDataUncontaminated <- BuildBayesianFittedLineSummary(
  SamplesObject = UncontaminatedSamples,
  PredictionObject = FittedLinePredictionObject,
  ModelLabel = "MSDL"
)

FittedLineDataContaminated <- BuildBayesianFittedLineSummary(
  SamplesObject = ContaminatedSamples,
  PredictionObject = FittedLinePredictionObject,
  ModelLabel = "cMSDL"
)

FittedLineData <- bind_rows(
  FittedLineDataUncontaminated,
  FittedLineDataContaminated
) %>%
  mutate(
    Treatment = factor(
      as.character(Treatment),
      levels = TreatmentDisplayOrder
    ),
    Model = factor(
      as.character(Model),
      levels = ModelLabels
    )
  )

FittedMeanComparisonPlot <- BuildFittedMeanComparisonPlot(
  SubjectDataDisplay = SubjectDataDisplay,
  FittedLineData = FittedLineData,
  TreatmentName = RegressionPlan$TreatmentName,
  ResponseName = RegressionPlan$ResponseName,
  ModelLabels = ModelLabels
)

MarginalResults <- BuildMarginalMeanResults(
  SamplesObjectList = list(UncontaminatedSamples, ContaminatedSamples),
  ModelLabels = ModelLabels,
  SubjectData = SubjectData,
  RegressionPlan = RegressionPlan
)

MarginalSummary <- MarginalResults$Summary
MarginalDrawsFrame <- MarginalResults$Draws

MarginalSummary$Treatment <- factor(
  as.character(MarginalSummary$Treatment),
  levels = TreatmentDisplayOrder
)

MarginalDrawsFrame$Treatment <- factor(
  as.character(MarginalDrawsFrame$Treatment),
  levels = TreatmentDisplayOrder
)

MarginalContrastResults <- BuildMarginalContrastResults(
  MarginalDrawsFrame = MarginalDrawsFrame,
  ModelLabels = ModelLabels,
  ContrastNumerator = "Progabide",
  ContrastDenominator = "Placebo"
)

MarginalContrastSummary <- MarginalContrastResults$Summary
MarginalContrastDrawsFrame <- MarginalContrastResults$Draws

MarginalIntervalPlot <- ggplot(
  MarginalSummary,
  aes(
    x = Treatment,
    y = PostMedian,
    color = Model,
    shape = Model,
    group = Model
  )
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.9, color = "black") +
  geom_point(position = position_dodge(width = 0.35), size = 3.2) +
  geom_errorbar(
    aes(ymin = Lower95, ymax = Upper95),
    position = position_dodge(width = 0.35),
    width = 0.15,
    linewidth = 1.0
  ) +
  scale_color_manual(values = PaperPalette) +
  scale_y_continuous(breaks = GetPrettyBreaks(c(MarginalSummary$Lower95, MarginalSummary$Upper95), N = 7)) +
  guides(
    color = guide_legend(override.aes = list(linewidth = 1.4, size = 3.5)),
    shape = guide_legend()
  ) +
  labs(
    x = RegressionPlan$TreatmentName,
    y = "Marginal mean of change in number of seizures",
    color = NULL,
    shape = NULL
  ) +
  PaperPlotTheme()

MarginalDistributionPlot <- ggplot(
  MarginalDrawsFrame,
  aes(
    x = Model,
    y = MarginalMean,
    fill = Model,
    color = Model
  )
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.9, color = "black") +
  geom_violin(trim = FALSE, alpha = 0.35, linewidth = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.80, linewidth = 0.8) +
  facet_wrap(~ Treatment, nrow = 1) +
  scale_fill_manual(values = PaperPalette) +
  scale_color_manual(values = PaperPalette) +
  scale_y_continuous(breaks = GetPrettyBreaks(MarginalDrawsFrame$MarginalMean, N = 7)) +
  labs(
    x = NULL,
    y = "Marginal mean of change in number of seizures",
    fill = NULL,
    color = NULL
  ) +
  PaperPlotTheme() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 15, hjust = 1)
  )

RawPlotList <- BuildRawDataPlots(
  SubjectData = SubjectDataDisplay,
  TreatmentName = RegressionPlan$TreatmentName,
  ResponseName = RegressionPlan$ResponseName
)

ObservedY <- SubjectData[[RegressionPlan$ResponseName]]
SubjectCount <- length(ObservedY)

SimulatedMatrixUncontaminated <- SimulatePosteriorPredictiveUncontaminated(
  SamplesObject = UncontaminatedSamples,
  SubjectCount = SubjectCount,
  Seed = BaseSeed + 1,
  RepCount = PosteriorPredictiveRepCount
)

SimulatedMatrixContaminated <- SimulatePosteriorPredictiveContaminated(
  SamplesObject = ContaminatedSamples,
  SubjectCount = SubjectCount,
  Seed = BaseSeed + 2,
  RepCount = PosteriorPredictiveRepCount
)

DharmaUncontaminated <- createDHARMa(
  simulatedResponse = t(SimulatedMatrixUncontaminated),
  observedResponse = ObservedY,
  fittedPredictedResponse = colMeans(SimulatedMatrixUncontaminated),
  integerResponse = TRUE
)

DharmaContaminated <- createDHARMa(
  simulatedResponse = t(SimulatedMatrixContaminated),
  observedResponse = ObservedY,
  fittedPredictedResponse = colMeans(SimulatedMatrixContaminated),
  integerResponse = TRUE
)

UniformQqData <- rbind(
  BuildUniformQqData(DharmaUncontaminated, "MSDL"),
  BuildUniformQqData(DharmaContaminated, "cMSDL")
) %>%
  mutate(
    Model = factor(
      Model,
      levels = ModelLabels
    )
  )

UniformQqOverlayPlot <- ggplot(
  UniformQqData,
  aes(
    x = Expected,
    y = Observed,
    color = Model,
    shape = Model
  )
) +
  geom_point(size = 2.7, alpha = 0.85) +
  geom_abline(intercept = 0, slope = 1, linewidth = 0.9, linetype = 2, color = "black") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_color_manual(values = PaperPalette) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.2)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2)) +
  guides(
    color = guide_legend(override.aes = list(size = 3.5)),
    shape = guide_legend()
  ) +
  labs(
    x = "Expected",
    y = "Observed",
    color = NULL,
    shape = NULL
  ) +
  PaperPlotTheme()

KldFrameUncontaminated <- BuildKldFrame(
  SamplesObject = UncontaminatedSamples,
  SubjectData = SubjectData,
  TreatmentName = RegressionPlan$TreatmentName,
  ResponseName = RegressionPlan$ResponseName,
  ModelLabel = "MSDL",
  ScoreThreshold = ScoreThreshold
)

KldFrameContaminated <- BuildKldFrame(
  SamplesObject = ContaminatedSamples,
  SubjectData = SubjectData,
  TreatmentName = RegressionPlan$TreatmentName,
  ResponseName = RegressionPlan$ResponseName,
  ModelLabel = "cMSDL",
  ScoreThreshold = ScoreThreshold
)

KldFrame <- bind_rows(
  KldFrameUncontaminated,
  KldFrameContaminated
) %>%
  mutate(
    Model = factor(
      Model,
      levels = ModelLabels
    )
  )
KldThreshold <- KldThresholdFromScore(ScoreThreshold)

FlaggedSummary <- KldFrame %>%
  group_by(Model) %>%
  summarise(
    FlaggedCount = sum(Influential == "Outlier"),
    MaxKld = max(Kld),
    MaxInfluenceScore = max(InfluenceScore),
    .groups = "drop"
  ) %>%
  arrange(Model)

FlaggedObservations <- KldFrame %>%
  filter(Influential == "Outlier") %>%
  arrange(Model, desc(Kld))

cat("\n")
cat("Threshold on transformed influence scale:", ScoreThreshold, "\n")
cat("Equivalent raw KLD threshold:", KldThreshold, "\n")
print(FlaggedSummary, row.names = FALSE)
print(FlaggedObservations, row.names = FALSE)

KldPlot <- ggplot(
  KldFrame,
  aes(
    x = Observation,
    y = Kld,
    color = Influential
  )
) +
  geom_segment(
    aes(
      xend = Observation,
      y = 0,
      yend = Kld
    ),
    linewidth = 1.0
  ) +
  geom_point(size = 2.2) +
  facet_wrap(~ Model, ncol = 2, scales = "free_y") +
  scale_color_manual(values = PaperPalette) +
  scale_x_continuous(breaks = GetPrettyIntegerBreaks(KldFrame$Observation, N = 8)) +
  scale_y_continuous(breaks = GetPrettyBreaks(KldFrame$Kld, N = 7), expand = expansion(mult = c(0, 0.08))) +
  guides(
    color = guide_legend(override.aes = list(linewidth = 2.0, size = 3.0))
  ) +
  labs(
    x = "Observation",
    y = "K-L divergence",
    color = NULL
  ) +
  PaperPlotTheme()

SaveGgPlot(
  FittedMeanComparisonPlot,
  file.path(OutputDir, "FittedMeanLines_ByTreatment.pdf"),
  Width = 11,
  Height = 5.5
)

SaveGgPlot(RawPlotList$PlotBox, file.path(OutputDir, "RawChangeScores_Boxplot.pdf"))

SaveGgPlot(
  RawPlotList$PlotDiscrete,
  file.path(OutputDir, "RawChangeScores_Discrete.pdf"),
  Width = 8,
  Height = 8
)

SaveGgPlot(
  RawPlotList$PlotNeedle,
  file.path(OutputDir, "RawChangeScores_Needle.pdf"),
  Width = 8,
  Height = 8
)

SaveGgPlot(
  RawPlotList$PlotViolin,
  file.path(OutputDir, "RawChangeScores_Violin.pdf")
)

SaveGgPlot(
  ObservedVsFittedPlot,
  file.path(OutputDir, "ObservedVsFitted.pdf"),
  Width = 10,
  Height = 4
)

SaveGgPlot(MarginalIntervalPlot, file.path(OutputDir, "MarginalMeans_Intervals.pdf"))

SaveGgPlot(
  MarginalDistributionPlot,
  file.path(OutputDir, "MarginalMeans_Distributions.pdf"),
  Width = 10,
  Height = 4
)

SaveGgPlot(
  UniformQqOverlayPlot,
  file.path(OutputDir, "DharmaUniformQqOverlay.pdf"),
  Width = 7,
  Height = 7
)

SaveGgPlot(
  KldPlot,
  file.path(OutputDir, "KldByObservation.pdf"),
  Width = 12,
  Height = 5
)

Results <- list(
  RegressionPlan = RegressionPlan,
  MarginalizationPlan = MarginalizationPlan,
  PosteriorPredictiveRepCount = PosteriorPredictiveRepCount,
  MotivatingDataSummary = MotivatingDataSummary,
  SubjectData = SubjectData,
  CovariateNames = CovariateNames,
  BayesianUncontaminatedFit = UncontaminatedFit,
  BayesianContaminatedFit = ContaminatedFit,
  BayesianUncontaminatedSummary = UncontaminatedSummary,
  BayesianContaminatedSummary = ContaminatedSummary,
  PackageFitStart = PackageFitStart,
  PackageModeProfile = PackageModeProfile,
  PackageFitBest = PackageFitBest,
  PackageSummary = PackageSummary,
  LooUncontaminated = LooUncontaminated,
  LooContaminated = LooContaminated,
  LooComparison = LooComparison,
  TreatmentMeanSummary = TreatmentMeanSummary,
  CoefficientComparison = CoefficientComparison,
  MarginalSummary = MarginalSummary,
  MarginalDrawsFrame = MarginalDrawsFrame,
  CounterfactualDesignMatrices = MarginalResults$DesignMatrices,
  UniformQqData = UniformQqData,
  KldFrame = KldFrame,
  FlaggedSummary = FlaggedSummary,
  FlaggedObservations = FlaggedObservations,
  ObservedVsFitted = ObservedVsFitted,
  FittedLinePredictionObject = FittedLinePredictionObject,
  FittedLineDataUncontaminated = FittedLineDataUncontaminated,
  FittedLineDataContaminated = FittedLineDataContaminated,
  FittedLineData = FittedLineData,
  FittedMeanComparisonPlot = FittedMeanComparisonPlot,
  MarginalContrastSummary = MarginalContrastSummary,
  MarginalContrastDrawsFrame = MarginalContrastDrawsFrame
)

FormatNumber <- function(Value, Digits = 2, MissingText = "--") {
  if (length(Value) == 0 || is.na(Value)) {
    return(MissingText)
  }
  
  formatC(
    Value,
    format = "f",
    digits = Digits
  )
}

FormatCredibleInterval <- function(Lower, Upper, Digits = 2) {
  if (length(Lower) == 0 || length(Upper) == 0 || is.na(Lower) || is.na(Upper)) {
    return("--")
  }
  
  paste0(
    "(",
    FormatNumber(Lower, Digits = Digits),
    ", ",
    FormatNumber(Upper, Digits = Digits),
    ")"
  )
}

BuildMsdlLogMassMatrix <- function(
    Y,
    MuMatrix,
    AlphaDraws,
    XiDraws,
    Epsilon = 1.0E-10,
    Tolerance = 1.0E-8
) {
  DrawCount <- nrow(MuMatrix)
  SubjectCount <- ncol(MuMatrix)
  
  if (length(Y) != SubjectCount) {
    stop("Y must have length equal to the number of columns in MuMatrix.")
  }
  if (length(AlphaDraws) != DrawCount) {
    stop("AlphaDraws must have length equal to the number of posterior draws.")
  }
  if (length(XiDraws) != DrawCount) {
    stop("XiDraws must have length equal to the number of posterior draws.")
  }
  
  YMatrix <- matrix(
    Y,
    nrow = DrawCount,
    ncol = SubjectCount,
    byrow = TRUE
  )
  
  AlphaMatrix <- matrix(
    AlphaDraws,
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  XiMatrix <- matrix(
    as.integer(round(as.numeric(XiDraws))),
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  AMatrix <- 0.5*(AlphaMatrix + MuMatrix - XiMatrix)
  BMatrix <- 0.5*(AlphaMatrix - MuMatrix + XiMatrix)
  
  if (any(!is.finite(AMatrix)) || any(!is.finite(BMatrix))) {
    stop("Non-finite A or B values detected.")
  }
  
  BadIndex <- which(AMatrix < -Tolerance | BMatrix < -Tolerance, arr.ind = TRUE)
  
  if (nrow(BadIndex) > 0) {
    FirstBad <- BadIndex[1, ]
    
    stop(
      paste(
        "Some A or B values are meaningfully negative.",
        "First bad draw:", FirstBad[1],
        "observation:", FirstBad[2],
        "A:", AMatrix[FirstBad[1], FirstBad[2]],
        "B:", BMatrix[FirstBad[1], FirstBad[2]]
      )
    )
  }
  
  AMatrix <- pmax(AMatrix, Epsilon)
  BMatrix <- pmax(BMatrix, Epsilon)
  
  IsLeft <- ifelse(YMatrix < XiMatrix, 1, 0)
  LeftPow <- XiMatrix - YMatrix
  RightPow <- YMatrix - XiMatrix
  
  -log(1 + AlphaMatrix) +
    IsLeft*LeftPow*log(BMatrix/(1 + BMatrix)) +
    (1 - IsLeft)*RightPow*log(AMatrix/(1 + AMatrix))
}

BuildPosteriorContaminationProbabilities <- function(
    SamplesObject,
    SubjectData,
    TreatmentName,
    ResponseName
) {
  PosteriorMatrix <- as.matrix(SamplesObject)
  
  RequiredColumns <- c(
    "AlphaMargin",
    "Xi",
    "Delta",
    "EtaCont"
  )
  
  MissingColumns <- setdiff(RequiredColumns, colnames(PosteriorMatrix))
  
  if (length(MissingColumns) > 0) {
    stop(
      paste(
        "Posterior samples are missing:",
        paste(MissingColumns, collapse = ", ")
      )
    )
  }
  
  MuMatrix <- ExtractIndexedMatrix(
    SamplesObject = SamplesObject,
    Stem = "Mu"
  )
  
  Y <- as.integer(SubjectData[[ResponseName]])
  
  AlphaMarginDraws <- as.numeric(PosteriorMatrix[, "AlphaMargin"])
  XiDraws <- as.numeric(PosteriorMatrix[, "Xi"])
  DeltaDraws <- as.numeric(PosteriorMatrix[, "Delta"])
  EtaDraws <- as.numeric(PosteriorMatrix[, "EtaCont"])
  
  AlphaObject <- BuildAlphaDrawsFromMargin(
    MuMatrix = MuMatrix,
    XiDraws = XiDraws,
    AlphaMarginDraws = AlphaMarginDraws,
    Epsilon = 1.0E-8
  )
  
  AlphaDraws <- AlphaObject$AlphaDraws
  XiDraws <- AlphaObject$XiDraws
  
  CleanLogMass <- BuildMsdlLogMassMatrix(
    Y = Y,
    MuMatrix = MuMatrix,
    AlphaDraws = AlphaDraws,
    XiDraws = XiDraws
  )
  
  ContaminatedLogMass <- BuildMsdlLogMassMatrix(
    Y = Y,
    MuMatrix = MuMatrix,
    AlphaDraws = AlphaDraws*EtaDraws,
    XiDraws = XiDraws
  )
  
  DrawCount <- nrow(MuMatrix)
  SubjectCount <- ncol(MuMatrix)
  
  DeltaMatrix <- matrix(
    DeltaDraws,
    nrow = DrawCount,
    ncol = SubjectCount
  )
  
  MaxLogMass <- pmax(CleanLogMass, ContaminatedLogMass)
  
  CleanWeightedMass <- (1 - DeltaMatrix)*exp(CleanLogMass - MaxLogMass)
  ContaminatedWeightedMass <- DeltaMatrix*exp(ContaminatedLogMass - MaxLogMass)
  
  ContaminationProbabilityMatrix <- ContaminatedWeightedMass/
    (CleanWeightedMass + ContaminatedWeightedMass)
  
  if (any(!is.finite(ContaminationProbabilityMatrix))) {
    stop("Non-finite contamination probabilities detected.")
  }
  
  SubjectColumn <- if ("Subject" %in% names(SubjectData)) {
    as.character(SubjectData$Subject)
  } else {
    as.character(seq_len(SubjectCount))
  }
  
  BaseColumn <- if ("Base" %in% names(SubjectData)) {
    SubjectData$Base
  } else {
    NA_real_
  }
  
  FollowupColumn <- if ("FollowupTotal" %in% names(SubjectData)) {
    SubjectData$FollowupTotal
  } else {
    NA_real_
  }
  
  SummaryFrame <- data.frame(
    Observation = seq_len(SubjectCount),
    Subject = SubjectColumn,
    Treatment = as.character(SubjectData[[TreatmentName]]),
    BaselineCount = BaseColumn,
    FollowupTotal = FollowupColumn,
    ObservedY = Y,
    FittedMean = colMeans(MuMatrix),
    ContProbMean = colMeans(ContaminationProbabilityMatrix),
    ContProbMedian = apply(ContaminationProbabilityMatrix, 2, median),
    ContProbLower95 = apply(ContaminationProbabilityMatrix, 2, quantile, probs = 0.025),
    ContProbUpper95 = apply(ContaminationProbabilityMatrix, 2, quantile, probs = 0.975),
    stringsAsFactors = FALSE
  )
  
  SummaryFrame <- SummaryFrame %>%
    arrange(desc(ContProbMean))
  
  list(
    Summary = SummaryFrame,
    Matrix = ContaminationProbabilityMatrix,
    CleanLogMass = CleanLogMass,
    ContaminatedLogMass = ContaminatedLogMass
  )
}

BuildContaminationProbabilityPlot <- function(ContaminationFrame) {
  PlotData <- ContaminationFrame %>%
    mutate(
      Treatment = factor(
        Treatment,
        levels = TreatmentDisplayOrder
      )
    )
  
  ggplot(
    PlotData,
    aes(
      x = ObservedY,
      y = ContProbMean,
      color = Treatment
    )
  ) +
    geom_point(alpha = 0.85, size = 2.8) +
    scale_color_manual(values = PaperPalette) +
    scale_x_continuous(
      breaks = GetPrettyIntegerBreaks(PlotData$ObservedY, N = 8)
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2)
    ) +
    labs(
      x = "Observed change in number of seizures",
      y = "Posterior mean contaminant probability",
      color = NULL
    ) +
    PaperPlotTheme()
}

BuildTopContaminationProbabilityTable <- function(
    ContaminationFrame,
    OutputDir,
    TopN = 5
) {
  TopFrame <- ContaminationFrame %>%
    arrange(desc(ContProbMean)) %>%
    head(TopN)
  
  RawTable <- TopFrame
  
  DisplayTable <- data.frame(
    Rank = seq_len(nrow(TopFrame)),
    Subject = TopFrame$Subject,
    Treatment = TopFrame$Treatment,
    `Baseline count` = TopFrame$BaselineCount,
    `Follow-up total` = TopFrame$FollowupTotal,
    `Observed change` = TopFrame$ObservedY,
    `Posterior mean` = vapply(TopFrame$ContProbMean, FormatNumber, character(1), Digits = 2),
    `95\\% CrI` = mapply(
      FormatCredibleInterval,
      Lower = TopFrame$ContProbLower95,
      Upper = TopFrame$ContProbUpper95,
      MoreArgs = list(Digits = 2)
    ),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  CsvFile <- file.path(
    OutputDir,
    "TopContaminationProbabilityTable.csv"
  )
  
  TexFile <- file.path(
    OutputDir,
    "TopContaminationProbabilityTable.tex"
  )
  
  write.csv(
    RawTable,
    file = CsvFile,
    row.names = FALSE
  )
  
  XtableObject <- xtable::xtable(
    DisplayTable,
    caption = paste(
      "Observations with the largest posterior contaminant probabilities",
      "under the Bayesian cMSDL model."
    ),
    label = "tab:top-contamination-probabilities",
    align = c(
      "l",
      "r",
      "l",
      "l",
      "r",
      "r",
      "r",
      "r",
      "c"
    )
  )
  
  print(
    XtableObject,
    file = TexFile,
    include.rownames = FALSE,
    caption.placement = "top",
    sanitize.text.function = identity,
    sanitize.colnames.function = identity,
    floating = TRUE,
    table.placement = "htbp",
    hline.after = c(-1, 0, nrow(DisplayTable))
  )
  
  list(
    RawTable = RawTable,
    DisplayTable = DisplayTable,
    CsvFile = CsvFile,
    TexFile = TexFile
  )
}

ExtractSummaryValue <- function(SummaryFrame, LabelName, ColumnName) {
  MatchIndex <- match(LabelName, SummaryFrame$Label)
  
  if (is.na(MatchIndex)) {
    return(NA_real_)
  }
  
  SummaryFrame[[ColumnName]][MatchIndex]
}

BuildPosteriorSummaryEntry <- function(SummaryFrame, LabelName, Digits = 2) {
  MedianValue <- ExtractSummaryValue(
    SummaryFrame = SummaryFrame,
    LabelName = LabelName,
    ColumnName = "Median"
  )
  
  LowerValue <- ExtractSummaryValue(
    SummaryFrame = SummaryFrame,
    LabelName = LabelName,
    ColumnName = "Lower95"
  )
  
  UpperValue <- ExtractSummaryValue(
    SummaryFrame = SummaryFrame,
    LabelName = LabelName,
    ColumnName = "Upper95"
  )
  
  list(
    Median = FormatNumber(MedianValue, Digits = Digits),
    CredibleInterval = FormatCredibleInterval(LowerValue, UpperValue, Digits = Digits)
  )
}

BuildApplicationPosteriorSummaryTable <- function(
    UncontaminatedSummary,
    ContaminatedSummary,
    CovariateNames,
    OutputDir
) {
  InterceptName <- "(Intercept)"
  TreatmentName <- grep("^Treatment", CovariateNames, value = TRUE)
  BaselineName <- "LogBaseZ"
  
  if (length(TreatmentName) != 1) {
    stop("Expected exactly one treatment coefficient in CovariateNames.")
  }
  
  ParameterMap <- data.frame(
    Parameter = c(
      "Intercept",
      "Treatment: Progabide",
      "Standardized log-baseline",
      "$\\alpha$",
      "$\\xi$",
      "$\\delta$",
      "$\\eta$",
      "$\\eta\\alpha$"
    ),
    Label = c(
      InterceptName,
      TreatmentName,
      BaselineName,
      "Alpha",
      "Xi",
      "Delta",
      "EtaCont",
      "AlphaCont"
    ),
    Digits = c(
      2,
      2,
      2,
      2,
      0,
      2,
      2,
      2
    ),
    stringsAsFactors = FALSE
  )
  
  RowList <- lapply(
    seq_len(nrow(ParameterMap)),
    function(RowIndex) {
      CurrentLabel <- ParameterMap$Label[RowIndex]
      CurrentDigits <- ParameterMap$Digits[RowIndex]
      
      UncontaminatedEntry <- BuildPosteriorSummaryEntry(
        SummaryFrame = UncontaminatedSummary,
        LabelName = CurrentLabel,
        Digits = CurrentDigits
      )
      
      ContaminatedEntry <- BuildPosteriorSummaryEntry(
        SummaryFrame = ContaminatedSummary,
        LabelName = CurrentLabel,
        Digits = CurrentDigits
      )
      
      data.frame(
        Parameter = ParameterMap$Parameter[RowIndex],
        MsdlMedian = UncontaminatedEntry$Median,
        MsdlCrI = UncontaminatedEntry$CredibleInterval,
        CmsdlMedian = ContaminatedEntry$Median,
        CmsdlCrI = ContaminatedEntry$CredibleInterval,
        stringsAsFactors = FALSE
      )
    }
  )
  
  PosteriorSummaryTable <- dplyr::bind_rows(RowList)
  
  CsvFile <- file.path(
    OutputDir,
    "ApplicationPosteriorSummaryTable.csv"
  )
  
  TexFile <- file.path(
    OutputDir,
    "ApplicationPosteriorSummaryTable.tex"
  )
  
  write.csv(
    PosteriorSummaryTable,
    file = CsvFile,
    row.names = FALSE
  )
  
  TexTable <- PosteriorSummaryTable
  names(TexTable) <- c(
    "Parameter",
    "Median",
    "95\\% CrI",
    "Median",
    "95\\% CrI"
  )
  
  XtableObject <- xtable::xtable(
    TexTable,
    caption = "Posterior summaries for the Bayesian MSDL and cMSDL regression models fitted to the epilepsy data. Entries are posterior medians and 95\\% credible intervals.",
    label = "tab:application-posterior-summary",
    align = c(
      "l",
      "l",
      "r",
      "c",
      "r",
      "c"
    )
  )
  
  print(
    XtableObject,
    file = TexFile,
    include.rownames = FALSE,
    caption.placement = "top",
    sanitize.text.function = identity,
    sanitize.colnames.function = identity,
    floating = TRUE,
    table.placement = "htbp",
    hline.after = c(-1, 0, nrow(TexTable)),
    add.to.row = list(
      pos = list(0),
      command = paste0(
        "\\multicolumn{1}{l}{} & ",
        "\\multicolumn{2}{c}{MSDL} & ",
        "\\multicolumn{2}{c}{cMSDL} \\\\ ",
        "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}\n"
      )
    )
  )
  
  list(
    Table = PosteriorSummaryTable,
    CsvFile = CsvFile,
    TexFile = TexFile
  )
}

ApplicationPosteriorSummaryTable <- BuildApplicationPosteriorSummaryTable(
  UncontaminatedSummary = UncontaminatedSummary,
  ContaminatedSummary = ContaminatedSummary,
  CovariateNames = CovariateNames,
  OutputDir = OutputDir
)

cat("\n")
cat("Application posterior summary table written to:\n")
cat(ApplicationPosteriorSummaryTable$CsvFile, "\n")
cat(ApplicationPosteriorSummaryTable$TexFile, "\n")
cat("\n")
print(ApplicationPosteriorSummaryTable$Table, row.names = FALSE)

ExtractLooEstimate <- function(LooObject, RowName, ColumnName = "Estimate") {
  if (!(RowName %in% rownames(LooObject$estimates))) {
    return(NA_real_)
  }
  
  as.numeric(LooObject$estimates[RowName, ColumnName])
}

ExtractParetoKSummary <- function(LooObject) {
  ParetoK <- loo::pareto_k_values(LooObject)
  
  data.frame(
    MaxParetoK = max(ParetoK),
    ParetoKLeq05 = sum(ParetoK <= 0.5),
    ParetoKGt05Leq07 = sum(ParetoK > 0.5 & ParetoK <= 0.7),
    ParetoKGt07Leq1 = sum(ParetoK > 0.7 & ParetoK <= 1),
    ParetoKGt1 = sum(ParetoK > 1),
    HighParetoK = sum(ParetoK > 0.7),
    stringsAsFactors = FALSE
  )
}

BuildLooDifferenceSummary <- function(
    LooReference,
    LooComparator,
    ReferenceLabel = "MSDL",
    ComparatorLabel = "cMSDL"
) {
  ReferencePointwise <- as.numeric(LooReference$pointwise[, "elpd_loo"])
  ComparatorPointwise <- as.numeric(LooComparator$pointwise[, "elpd_loo"])
  
  if (length(ReferencePointwise) != length(ComparatorPointwise)) {
    stop("The two LOO objects do not have the same number of pointwise contributions.")
  }
  
  PointwiseDifference <- ComparatorPointwise - ReferencePointwise
  
  ElpdDifference <- sum(PointwiseDifference)
  ElpdDifferenceSe <- sqrt(length(PointwiseDifference)*stats::var(PointwiseDifference))
  
  data.frame(
    Comparison = paste0(ComparatorLabel, " - ", ReferenceLabel),
    ElpdDifference = ElpdDifference,
    ElpdDifferenceSe = ElpdDifferenceSe,
    LooicDifference = -2*ElpdDifference,
    LooicDifferenceSe = 2*ElpdDifferenceSe,
    stringsAsFactors = FALSE
  )
}

BuildApplicationLooDifferenceTable <- function(
    LooUncontaminated,
    LooContaminated,
    OutputDir
) {
  RawTable <- BuildLooDifferenceSummary(
    LooReference = LooUncontaminated,
    LooComparator = LooContaminated,
    ReferenceLabel = "MSDL",
    ComparatorLabel = "cMSDL"
  )
  
  DisplayTable <- data.frame(
    Comparison = RawTable$Comparison,
    `elpd-LOO difference` = vapply(RawTable$ElpdDifference, FormatNumber, character(1), Digits = 2),
    SE = vapply(RawTable$ElpdDifferenceSe, FormatNumber, character(1), Digits = 2),
    `LOOIC difference` = vapply(RawTable$LooicDifference, FormatNumber, character(1), Digits = 2),
    `LOOIC difference SE` = vapply(RawTable$LooicDifferenceSe, FormatNumber, character(1), Digits = 2),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  CsvFile <- file.path(
    OutputDir,
    "ApplicationLooDifferenceTable.csv"
  )
  
  TexFile <- file.path(
    OutputDir,
    "ApplicationLooDifferenceTable.tex"
  )
  
  write.csv(
    RawTable,
    file = CsvFile,
    row.names = FALSE
  )
  
  XtableObject <- xtable::xtable(
    DisplayTable,
    caption = "Paired expected log predictive density and LOOIC differences for the Bayesian cMSDL model relative to the Bayesian MSDL model.",
    label = "tab:application-loo-difference",
    align = c(
      "l",
      "l",
      "r",
      "r",
      "r",
      "r"
    )
  )
  
  print(
    XtableObject,
    file = TexFile,
    include.rownames = FALSE,
    caption.placement = "top",
    sanitize.text.function = identity,
    sanitize.colnames.function = identity,
    floating = TRUE,
    table.placement = "htbp",
    hline.after = c(-1, 0, nrow(DisplayTable))
  )
  
  list(
    RawTable = RawTable,
    DisplayTable = DisplayTable,
    CsvFile = CsvFile,
    TexFile = TexFile
  )
}

BuildApplicationLooTable <- function(
    LooUncontaminated,
    LooContaminated,
    OutputDir
) {
  ParetoUncontaminated <- ExtractParetoKSummary(LooUncontaminated)
  ParetoContaminated <- ExtractParetoKSummary(LooContaminated)
  
  RawTable <- data.frame(
    Model = c("MSDL", "cMSDL"),
    ElpdLoo = c(
      ExtractLooEstimate(LooUncontaminated, "elpd_loo", "Estimate"),
      ExtractLooEstimate(LooContaminated, "elpd_loo", "Estimate")
    ),
    ElpdLooSe = c(
      ExtractLooEstimate(LooUncontaminated, "elpd_loo", "SE"),
      ExtractLooEstimate(LooContaminated, "elpd_loo", "SE")
    ),
    PLoo = c(
      ExtractLooEstimate(LooUncontaminated, "p_loo", "Estimate"),
      ExtractLooEstimate(LooContaminated, "p_loo", "Estimate")
    ),
    Looic = c(
      ExtractLooEstimate(LooUncontaminated, "looic", "Estimate"),
      ExtractLooEstimate(LooContaminated, "looic", "Estimate")
    ),
    LooicSe = c(
      ExtractLooEstimate(LooUncontaminated, "looic", "SE"),
      ExtractLooEstimate(LooContaminated, "looic", "SE")
    ),
    MaxParetoK = c(
      ParetoUncontaminated$MaxParetoK,
      ParetoContaminated$MaxParetoK
    ),
    HighParetoK = c(
      ParetoUncontaminated$HighParetoK,
      ParetoContaminated$HighParetoK
    ),
    ParetoKLeq05 = c(
      ParetoUncontaminated$ParetoKLeq05,
      ParetoContaminated$ParetoKLeq05
    ),
    ParetoKGt05Leq07 = c(
      ParetoUncontaminated$ParetoKGt05Leq07,
      ParetoContaminated$ParetoKGt05Leq07
    ),
    ParetoKGt07Leq1 = c(
      ParetoUncontaminated$ParetoKGt07Leq1,
      ParetoContaminated$ParetoKGt07Leq1
    ),
    ParetoKGt1 = c(
      ParetoUncontaminated$ParetoKGt1,
      ParetoContaminated$ParetoKGt1
    ),
    stringsAsFactors = FALSE
  )
  
  RawTable <- RawTable %>%
    mutate(
      Model = factor(
        Model,
        levels = ModelLabels
      )
    ) %>%
    arrange(Model) %>%
    mutate(
      Model = as.character(Model)
    )
  
  DisplayTable <- data.frame(
    Model = RawTable$Model,
    `elpd-LOO` = vapply(RawTable$ElpdLoo, FormatNumber, character(1), Digits = 2),
    SE = vapply(RawTable$ElpdLooSe, FormatNumber, character(1), Digits = 2),
    `p-LOO` = vapply(RawTable$PLoo, FormatNumber, character(1), Digits = 2),
    LOOIC = vapply(RawTable$Looic, FormatNumber, character(1), Digits = 2),
    `Max $\\hat{k}$` = vapply(RawTable$MaxParetoK, FormatNumber, character(1), Digits = 2),
    `$n\\left(\\hat{k} > 0.7\\right)$` = as.character(RawTable$HighParetoK),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  DisplayTable <- DisplayTable %>%
    mutate(
      Model = factor(
        Model,
        levels = ModelLabels
      )
    ) %>%
    arrange(Model) %>%
    mutate(
      Model = as.character(Model)
    )
  
  CsvFile <- file.path(
    OutputDir,
    "ApplicationLooTable.csv"
  )
  
  TexFile <- file.path(
    OutputDir,
    "ApplicationLooTable.tex"
  )
  
  write.csv(
    RawTable,
    file = CsvFile,
    row.names = FALSE
  )
  
  XtableObject <- xtable::xtable(
    DisplayTable,
    caption = "Approximate leave-one-out cross-validation results for the Bayesian MSDL and cMSDL models fitted to the epilepsy data.",
    label = "tab:application-loo",
    align = c(
      "l",
      "l",
      "r",
      "r",
      "r",
      "r",
      "r",
      "r"
    )
  )
  
  print(
    XtableObject,
    file = TexFile,
    include.rownames = FALSE,
    caption.placement = "top",
    sanitize.text.function = identity,
    sanitize.colnames.function = identity,
    floating = TRUE,
    table.placement = "htbp",
    hline.after = c(-1, 0, nrow(DisplayTable))
  )
  
  list(
    RawTable = RawTable,
    DisplayTable = DisplayTable,
    CsvFile = CsvFile,
    TexFile = TexFile
  )
}

ApplicationLooTable <- BuildApplicationLooTable(
  LooUncontaminated = LooUncontaminated,
  LooContaminated = LooContaminated,
  OutputDir = OutputDir
)

ApplicationLooDifferenceTable <- BuildApplicationLooDifferenceTable(
  LooUncontaminated = LooUncontaminated,
  LooContaminated = LooContaminated,
  OutputDir = OutputDir
)

cat("\n")
cat("Application LOO table written to:\n")
cat(ApplicationLooTable$CsvFile, "\n")
cat(ApplicationLooTable$TexFile, "\n")
cat("\n")
print(ApplicationLooTable$DisplayTable, row.names = FALSE)

cat("\n")
cat("Application LOO difference table written to:\n")
cat(ApplicationLooDifferenceTable$CsvFile, "\n")
cat(ApplicationLooDifferenceTable$TexFile, "\n")
cat("\n")
print(ApplicationLooDifferenceTable$DisplayTable, row.names = FALSE)

FormatEstimateInterval <- function(Estimate, Lower, Upper, Digits = 2) {
  if (is.na(Estimate) || is.na(Lower) || is.na(Upper)) {
    return("--")
  }
  
  paste0(
    FormatNumber(Estimate, Digits = Digits),
    " (",
    FormatNumber(Lower, Digits = Digits),
    ", ",
    FormatNumber(Upper, Digits = Digits),
    ")"
  )
}

BuildApplicationMarginalMeanTable <- function(
    MarginalSummary,
    MarginalContrastSummary,
    OutputDir,
    TreatmentDisplayOrder
) {
  RequiredColumns <- c(
    "Model",
    "Treatment",
    "PostMedian",
    "Lower95",
    "Upper95"
  )
  
  MissingColumns <- setdiff(RequiredColumns, names(MarginalSummary))
  
  if (length(MissingColumns) > 0) {
    stop(
      paste(
        "MarginalSummary is missing:",
        paste(MissingColumns, collapse = ", ")
      )
    )
  }
  
  RequiredContrastColumns <- c(
    "Model",
    "Contrast",
    "PostMedian",
    "Lower95",
    "Upper95"
  )
  
  MissingContrastColumns <- setdiff(RequiredContrastColumns, names(MarginalContrastSummary))
  
  if (length(MissingContrastColumns) > 0) {
    stop(
      paste(
        "MarginalContrastSummary is missing:",
        paste(MissingContrastColumns, collapse = ", ")
      )
    )
  }
  
  SummaryFrame <- MarginalSummary %>%
    mutate(
      Quantity = as.character(Treatment),
      Model = as.character(Model),
      Type = "Marginal mean"
    ) %>%
    select(
      Type,
      Quantity,
      Model,
      PostMedian,
      Lower95,
      Upper95
    )
  
  ContrastFrame <- MarginalContrastSummary %>%
    mutate(
      Quantity = as.character(Contrast),
      Model = as.character(Model),
      Type = "Marginal contrast"
    ) %>%
    select(
      Type,
      Quantity,
      Model,
      PostMedian,
      Lower95,
      Upper95
    )
  
  CombinedFrame <- dplyr::bind_rows(
    SummaryFrame,
    ContrastFrame
  )
  
  CombinedFrame$DisplayValue <- mapply(
    FormatEstimateInterval,
    Estimate = CombinedFrame$PostMedian,
    Lower = CombinedFrame$Lower95,
    Upper = CombinedFrame$Upper95,
    MoreArgs = list(Digits = 2)
  )
  
  RawTable <- CombinedFrame %>%
    select(
      Type,
      Quantity,
      Model,
      PostMedian,
      Lower95,
      Upper95
    )
  
  TreatmentLevels <- TreatmentDisplayOrder[
    TreatmentDisplayOrder %in% unique(SummaryFrame$Quantity)
  ]
  
  if (length(TreatmentLevels) == 0) {
    TreatmentLevels <- unique(SummaryFrame$Quantity)
  }
  
  ContrastLevels <- unique(ContrastFrame$Quantity)
  QuantityLevels <- c(TreatmentLevels, ContrastLevels)
  
  DisplayRowList <- lapply(
    QuantityLevels,
    function(CurrentQuantity) {
      QuantityFrame <- CombinedFrame %>%
        filter(Quantity == CurrentQuantity)
      
      MsdlValue <- QuantityFrame$DisplayValue[
        QuantityFrame$Model == "MSDL"
      ]
      
      CmsdlValue <- QuantityFrame$DisplayValue[
        QuantityFrame$Model == "cMSDL"
      ]
      
      data.frame(
        Quantity = CurrentQuantity,
        MSDL = ifelse(length(MsdlValue) == 0, "--", MsdlValue[1]),
        cMSDL = ifelse(length(CmsdlValue) == 0, "--", CmsdlValue[1]),
        stringsAsFactors = FALSE
      )
    }
  )
  
  DisplayTable <- dplyr::bind_rows(DisplayRowList)
  
  CsvFile <- file.path(
    OutputDir,
    "ApplicationMarginalMeanTable.csv"
  )
  
  TexFile <- file.path(
    OutputDir,
    "ApplicationMarginalMeanTable.tex"
  )
  
  write.csv(
    RawTable,
    file = CsvFile,
    row.names = FALSE
  )
  
  XtableObject <- xtable::xtable(
    DisplayTable,
    caption = paste(
      "Marginal mean seizure-count change by treatment group and marginal",
      "treatment contrast under the Bayesian MSDL and cMSDL models. Marginal",
      "means are standardized over the observed distribution of standardized",
      "log-baseline seizure count. The contrast is Progabide minus Placebo.",
      "Entries are posterior medians and 95\\% credible intervals."
    ),
    label = "tab:application-marginal-means",
    align = c(
      "l",
      "l",
      "c",
      "c"
    )
  )
  
  print(
    XtableObject,
    file = TexFile,
    include.rownames = FALSE,
    caption.placement = "top",
    sanitize.text.function = identity,
    sanitize.colnames.function = identity,
    floating = TRUE,
    table.placement = "htbp",
    hline.after = c(-1, 0, nrow(DisplayTable))
  )
  
  list(
    RawTable = RawTable,
    DisplayTable = DisplayTable,
    CsvFile = CsvFile,
    TexFile = TexFile
  )
}

ApplicationMarginalMeanTable <- BuildApplicationMarginalMeanTable(
  MarginalSummary = MarginalSummary,
  MarginalContrastSummary = MarginalContrastSummary,
  OutputDir = OutputDir,
  TreatmentDisplayOrder = TreatmentDisplayOrder
)

cat("\n")
cat("Application marginal mean table written to:\n")
cat(ApplicationMarginalMeanTable$CsvFile, "\n")
cat(ApplicationMarginalMeanTable$TexFile, "\n")
cat("\n")
print(ApplicationMarginalMeanTable$DisplayTable, row.names = FALSE)

PosteriorContaminationObject <- BuildPosteriorContaminationProbabilities(
  SamplesObject = ContaminatedSamples,
  SubjectData = SubjectData,
  TreatmentName = RegressionPlan$TreatmentName,
  ResponseName = RegressionPlan$ResponseName
)

ContaminationProbabilityFrame <- PosteriorContaminationObject$Summary

write.csv(
  ContaminationProbabilityFrame,
  file = file.path(OutputDir, "PosteriorContaminationProbabilities.csv"),
  row.names = FALSE
)

TopContaminationProbabilityTable <- BuildTopContaminationProbabilityTable(
  ContaminationFrame = ContaminationProbabilityFrame,
  OutputDir = OutputDir,
  TopN = 5
)

ContaminationProbabilityPlot <- BuildContaminationProbabilityPlot(
  ContaminationFrame = ContaminationProbabilityFrame
)

SaveGgPlot(
  ContaminationProbabilityPlot,
  file.path(OutputDir, "ContaminationProbabilityByObservedChange.pdf"),
  Width = 8,
  Height = 5.5
)

cat("\n")
cat("Top posterior contaminant probabilities\n")
cat("---------------------------------------\n")
print(TopContaminationProbabilityTable$DisplayTable, row.names = FALSE)

Results$ApplicationPosteriorSummaryTable <- ApplicationPosteriorSummaryTable
Results$ApplicationLooTable <- ApplicationLooTable
Results$ApplicationLooDifferenceTable <- ApplicationLooDifferenceTable
Results$ApplicationMarginalMeanTable <- ApplicationMarginalMeanTable
Results$PosteriorContaminationObject <- PosteriorContaminationObject
Results$ContaminationProbabilityFrame <- ContaminationProbabilityFrame
Results$TopContaminationProbabilityTable <- TopContaminationProbabilityTable
Results$ContaminationProbabilityPlot <- ContaminationProbabilityPlot

Results$MarginalContrastSummary <- MarginalContrastSummary
Results$MarginalContrastDrawsFrame <- MarginalContrastDrawsFrame

saveRDS(
  Results,
  file = file.path(OutputDir, "EpilepsyMsdlConsolidatedResults.rds")
)

cat("\n")
cat(
  "Updated consolidated results with application tables and contamination-probability outputs:",
  file.path(OutputDir, "EpilepsyMsdlConsolidatedResults.rds"),
  "\n"
)

cat("\n")
cat("Posterior contaminant probability outputs written to:\n")
cat(file.path(OutputDir, "PosteriorContaminationProbabilities.csv"), "\n")
cat(TopContaminationProbabilityTable$CsvFile, "\n")
cat(TopContaminationProbabilityTable$TexFile, "\n")
cat(file.path(OutputDir, "ContaminationProbabilityByObservedChange.pdf"), "\n")
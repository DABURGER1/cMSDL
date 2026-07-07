if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}

if (!requireNamespace("patchwork", quietly = TRUE)) {
  install.packages("patchwork")
}

library(ggplot2)
library(patchwork)

ValidateMsdlParameters <- function(Alpha, DeltaMu) {
  if (any(!is.finite(Alpha)) || any(!is.finite(DeltaMu))) {
    stop("Alpha and Mu - Xi must be finite.")
  }
  if (any(Alpha <= abs(DeltaMu))) {
    stop("Alpha must satisfy Alpha > abs(Mu - Xi).")
  }
}

ValidateContaminationParameters <- function(Delta, Eta, AllowBoundary = FALSE) {
  if (any(!is.finite(Delta)) || any(!is.finite(Eta))) {
    stop("Delta and Eta must be finite.")
  }
  
  if (AllowBoundary) {
    if (any(Delta < 0 | Delta > 1)) {
      stop("Delta must lie in [0, 1] when AllowBoundary = TRUE.")
    }
    if (any(Eta < 1)) {
      stop("Eta must satisfy Eta >= 1 when AllowBoundary = TRUE.")
    }
  } else {
    if (any(Delta <= 0 | Delta >= 1)) {
      stop("Delta must lie in (0, 1).")
    }
    if (any(Eta <= 1)) {
      stop("Eta must satisfy Eta > 1.")
    }
  }
}

GetMsdlVarianceFromD <- function(Alpha, DeltaMu) {
  ValidateMsdlParameters(Alpha = Alpha, DeltaMu = DeltaMu)
  (Alpha^2 + 2*Alpha + DeltaMu^2)/2
}

GetMsdlFourthCentralMomentFromD <- function(Alpha, DeltaMu) {
  ValidateMsdlParameters(Alpha = Alpha, DeltaMu = DeltaMu)
  
  (
    3*DeltaMu^4 +
      12*DeltaMu^2*Alpha^2 +
      24*DeltaMu^2*Alpha +
      7*DeltaMu^2 +
      3*Alpha^4 +
      12*Alpha^3 +
      13*Alpha^2 +
      2*Alpha
  )/2
}

GetMsdlKurtosisFromD <- function(Alpha, DeltaMu) {
  VarianceValue <- GetMsdlVarianceFromD(Alpha = Alpha, DeltaMu = DeltaMu)
  FourthCentralMomentValue <- GetMsdlFourthCentralMomentFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu
  )
  
  FourthCentralMomentValue/VarianceValue^2
}

GetMsdlVariance <- function(Mu, Alpha, Xi) {
  DeltaMu <- Mu - Xi
  GetMsdlVarianceFromD(Alpha = Alpha, DeltaMu = DeltaMu)
}

GetMsdlFourthCentralMoment <- function(Mu, Alpha, Xi) {
  DeltaMu <- Mu - Xi
  GetMsdlFourthCentralMomentFromD(Alpha = Alpha, DeltaMu = DeltaMu)
}

GetMsdlKurtosis <- function(Mu, Alpha, Xi) {
  DeltaMu <- Mu - Xi
  GetMsdlKurtosisFromD(Alpha = Alpha, DeltaMu = DeltaMu)
}

GetContaminatedMsdlVarianceFromD <- function(
    Alpha,
    DeltaMu,
    Delta,
    Eta,
    AllowBoundary = FALSE
) {
  ValidateMsdlParameters(Alpha = Alpha, DeltaMu = DeltaMu)
  ValidateContaminationParameters(
    Delta = Delta,
    Eta = Eta,
    AllowBoundary = AllowBoundary
  )
  
  VarianceReference <- GetMsdlVarianceFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu
  )
  VarianceContaminant <- GetMsdlVarianceFromD(
    Alpha = Alpha*Eta,
    DeltaMu = DeltaMu
  )
  
  (1 - Delta)*VarianceReference + Delta*VarianceContaminant
}

GetContaminatedMsdlFourthCentralMomentFromD <- function(
    Alpha,
    DeltaMu,
    Delta,
    Eta,
    AllowBoundary = FALSE
) {
  ValidateMsdlParameters(Alpha = Alpha, DeltaMu = DeltaMu)
  ValidateContaminationParameters(
    Delta = Delta,
    Eta = Eta,
    AllowBoundary = AllowBoundary
  )
  
  FourthMomentReference <- GetMsdlFourthCentralMomentFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu
  )
  FourthMomentContaminant <- GetMsdlFourthCentralMomentFromD(
    Alpha = Alpha*Eta,
    DeltaMu = DeltaMu
  )
  
  (1 - Delta)*FourthMomentReference + Delta*FourthMomentContaminant
}

GetContaminatedMsdlKurtosisFromD <- function(
    Alpha,
    DeltaMu,
    Delta,
    Eta,
    AllowBoundary = FALSE
) {
  VarianceValue <- GetContaminatedMsdlVarianceFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu,
    Delta = Delta,
    Eta = Eta,
    AllowBoundary = AllowBoundary
  )
  
  FourthCentralMomentValue <- GetContaminatedMsdlFourthCentralMomentFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu,
    Delta = Delta,
    Eta = Eta,
    AllowBoundary = AllowBoundary
  )
  
  FourthCentralMomentValue/VarianceValue^2
}

GetContaminatedMsdlVariance <- function(
    Mu,
    Alpha,
    Xi,
    Delta,
    Eta,
    AllowBoundary = FALSE
) {
  DeltaMu <- Mu - Xi
  GetContaminatedMsdlVarianceFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu,
    Delta = Delta,
    Eta = Eta,
    AllowBoundary = AllowBoundary
  )
}

GetContaminatedMsdlFourthCentralMoment <- function(
    Mu,
    Alpha,
    Xi,
    Delta,
    Eta,
    AllowBoundary = FALSE
) {
  DeltaMu <- Mu - Xi
  GetContaminatedMsdlFourthCentralMomentFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu,
    Delta = Delta,
    Eta = Eta,
    AllowBoundary = AllowBoundary
  )
}

GetContaminatedMsdlKurtosis <- function(
    Mu,
    Alpha,
    Xi,
    Delta,
    Eta,
    AllowBoundary = FALSE
) {
  DeltaMu <- Mu - Xi
  GetContaminatedMsdlKurtosisFromD(
    Alpha = Alpha,
    DeltaMu = DeltaMu,
    Delta = Delta,
    Eta = Eta,
    AllowBoundary = AllowBoundary
  )
}

GetValidAlphaRange <- function(AlphaRange, DFixed, BoundaryEpsilon = 1e-8) {
  ValidAlphaRange <- AlphaRange[AlphaRange > abs(DFixed) + BoundaryEpsilon]
  
  if (length(ValidAlphaRange) < 2) {
    stop("AlphaRange contains fewer than two admissible values. Use Alpha > abs(d).")
  }
  
  if (length(ValidAlphaRange) < length(AlphaRange)) {
    message("Removed inadmissible alpha values that violate Alpha > abs(d).")
  }
  
  ValidAlphaRange
}

GetValidDRange <- function(DRange, AlphaFixed, BoundaryEpsilon = 1e-8) {
  ValidDRange <- DRange[abs(DRange) < AlphaFixed - BoundaryEpsilon]
  
  if (length(ValidDRange) < 2) {
    stop("DRange contains fewer than two admissible values. Use abs(d) < Alpha.")
  }
  
  if (length(ValidDRange) < length(DRange)) {
    message("Removed inadmissible d values that violate Alpha > abs(d).")
  }
  
  ValidDRange
}

PlotStat <- function(
    XAxis = c("eta", "d", "alpha"),
    Stat = c("kurtosis", "variance", "both"),
    CurveOver = c("delta", "eta"),
    AlphaRange = seq(0.1, 10, length.out = 200),
    EtaRange = seq(1, 20, length.out = 200),
    DRange = seq(-10, 10, length.out = 200),
    AlphaFixed = 1,
    DFixed = 0,
    EtaFixed = 5,
    DeltaFixed = 0.1,
    DeltaValues = c(0.05, 0.10, 0.15, 0.20, 0.30),
    EtaValues = c(2, 5, 10, 15),
    LegendPosition = "right",
    BoundaryEpsilon = 1e-8
) {
  XAxis <- match.arg(XAxis)
  Stat <- match.arg(Stat)
  CurveOver <- match.arg(CurveOver)
  
  if (CurveOver == "eta" && XAxis == "eta") {
    stop(
      "CurveOver = 'eta' requires XAxis to be 'd' or 'alpha'. ",
      "Eta cannot be both the x-axis and the curve variable."
    )
  }
  
  if (XAxis != "alpha" && AlphaFixed <= abs(DFixed)) {
    stop("AlphaFixed must satisfy AlphaFixed > abs(DFixed).")
  }
  
  if (CurveOver == "delta") {
    ValidateContaminationParameters(
      Delta = DeltaValues,
      Eta = EtaFixed,
      AllowBoundary = TRUE
    )
    CurveValues <- DeltaValues
  } else {
    ValidateContaminationParameters(
      Delta = DeltaFixed,
      Eta = EtaValues,
      AllowBoundary = TRUE
    )
    CurveValues <- EtaValues
  }
  
  LineTypes <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")
  LineTypes <- rep(LineTypes, length.out = length(CurveValues))
  
  if (XAxis == "eta") {
    XValues <- EtaRange
    XLabel <- expression(eta)
    GetKurtosisValues <- function(CurveValue) {
      GetContaminatedMsdlKurtosisFromD(
        Alpha = AlphaFixed,
        DeltaMu = DFixed,
        Delta = CurveValue,
        Eta = XValues,
        AllowBoundary = TRUE
      )
    }
    GetVarianceValues <- function(CurveValue) {
      GetContaminatedMsdlVarianceFromD(
        Alpha = AlphaFixed,
        DeltaMu = DFixed,
        Delta = CurveValue,
        Eta = XValues,
        AllowBoundary = TRUE
      )
    }
    Subtitle <- bquote(alpha == .(AlphaFixed)*"," ~ d == .(DFixed))
  } else if (XAxis == "d") {
    XValues <- GetValidDRange(
      DRange = DRange,
      AlphaFixed = AlphaFixed,
      BoundaryEpsilon = BoundaryEpsilon
    )
    XLabel <- expression(d)
    
    if (CurveOver == "delta") {
      GetKurtosisValues <- function(CurveValue) {
        GetContaminatedMsdlKurtosisFromD(
          Alpha = AlphaFixed,
          DeltaMu = XValues,
          Delta = CurveValue,
          Eta = EtaFixed,
          AllowBoundary = TRUE
        )
      }
      GetVarianceValues <- function(CurveValue) {
        GetContaminatedMsdlVarianceFromD(
          Alpha = AlphaFixed,
          DeltaMu = XValues,
          Delta = CurveValue,
          Eta = EtaFixed,
          AllowBoundary = TRUE
        )
      }
      Subtitle <- bquote(alpha == .(AlphaFixed)*"," ~ eta == .(EtaFixed))
    } else {
      GetKurtosisValues <- function(CurveValue) {
        GetContaminatedMsdlKurtosisFromD(
          Alpha = AlphaFixed,
          DeltaMu = XValues,
          Delta = DeltaFixed,
          Eta = CurveValue,
          AllowBoundary = TRUE
        )
      }
      GetVarianceValues <- function(CurveValue) {
        GetContaminatedMsdlVarianceFromD(
          Alpha = AlphaFixed,
          DeltaMu = XValues,
          Delta = DeltaFixed,
          Eta = CurveValue,
          AllowBoundary = TRUE
        )
      }
      Subtitle <- bquote(alpha == .(AlphaFixed)*"," ~ delta == .(DeltaFixed))
    }
  } else {
    XValues <- GetValidAlphaRange(
      AlphaRange = AlphaRange,
      DFixed = DFixed,
      BoundaryEpsilon = BoundaryEpsilon
    )
    XLabel <- expression(alpha)
    
    if (CurveOver == "delta") {
      GetKurtosisValues <- function(CurveValue) {
        GetContaminatedMsdlKurtosisFromD(
          Alpha = XValues,
          DeltaMu = DFixed,
          Delta = CurveValue,
          Eta = EtaFixed,
          AllowBoundary = TRUE
        )
      }
      GetVarianceValues <- function(CurveValue) {
        GetContaminatedMsdlVarianceFromD(
          Alpha = XValues,
          DeltaMu = DFixed,
          Delta = CurveValue,
          Eta = EtaFixed,
          AllowBoundary = TRUE
        )
      }
      Subtitle <- bquote(eta == .(EtaFixed)*"," ~ d == .(DFixed))
    } else {
      GetKurtosisValues <- function(CurveValue) {
        GetContaminatedMsdlKurtosisFromD(
          Alpha = XValues,
          DeltaMu = DFixed,
          Delta = DeltaFixed,
          Eta = CurveValue,
          AllowBoundary = TRUE
        )
      }
      GetVarianceValues <- function(CurveValue) {
        GetContaminatedMsdlVarianceFromD(
          Alpha = XValues,
          DeltaMu = DFixed,
          Delta = DeltaFixed,
          Eta = CurveValue,
          AllowBoundary = TRUE
        )
      }
      Subtitle <- bquote(delta == .(DeltaFixed)*"," ~ d == .(DFixed))
    }
  }
  
  DrawPanel <- function(GetYValues, YLabel, MainTitle) {
    YList <- lapply(CurveValues, GetYValues)
    YRange <- range(unlist(YList), finite = TRUE)
    
    if (!all(is.finite(YRange))) {
      stop("The selected plotting configuration produced no finite y-values.")
    }
    
    plot(
      XValues,
      YList[[1]],
      type = "l",
      col = "black",
      lty = LineTypes[1],
      lwd = 2,
      ylim = YRange,
      xlab = XLabel,
      ylab = YLabel,
      main = NA
    )
    
    mtext(Subtitle, side = 3, line = 0.05, cex = 0.95)
    
    if (length(CurveValues) > 1) {
      for (Index in 2:length(CurveValues)) {
        lines(
          XValues,
          YList[[Index]],
          col = "black",
          lty = LineTypes[Index],
          lwd = 2
        )
      }
    }
    
    LegendLabels <- as.expression(
      lapply(CurveValues, function(Value) {
        if (CurveOver == "delta") {
          bquote(delta == .(Value))
        } else {
          bquote(eta == .(Value))
        }
      })
    )
    
    legend(
      LegendPosition,
      legend = LegendLabels,
      col = "black",
      lty = LineTypes,
      lwd = 2,
      bty = "n"
    )
    
    invisible(YList)
  }
  
  if (Stat == "both") {
    OldPar <- par(
      mfrow = c(1, 2),
      mar = c(3.2, 4.1, 1.0, 0.4),
      oma = c(0, 0, 0, 0),
      mgp = c(2.1, 0.65, 0),
      bty = "l",
      cex.axis = 1.05,
      cex.lab = 1.15
    )
    on.exit(par(OldPar))
    KurtosisValues <- DrawPanel(GetKurtosisValues, "Pearson kurtosis", "cMSDL Pearson kurtosis")
    VarianceValues <- DrawPanel(GetVarianceValues, "Variance", "cMSDL variance")
    return(invisible(list(Kurtosis = KurtosisValues, Variance = VarianceValues)))
  } else if (Stat == "kurtosis") {
    return(invisible(DrawPanel(GetKurtosisValues, "Pearson kurtosis", "cMSDL Pearson kurtosis")))
  } else {
    return(invisible(DrawPanel(GetVarianceValues, "Variance", "cMSDL variance")))
  }
}

PlotKurtosis <- function(...) {
  PlotStat(Stat = "kurtosis", ...)
}

OutputDir <- "MsdlDistributionFeatures"
dir.create(OutputDir, showWarnings = FALSE)

AlphaValues <- c(1, 2, 5, 10)
RatioValues <- seq(0, 0.999, length.out = 400)

BaselineData <- expand.grid(
  Alpha = AlphaValues,
  Ratio = RatioValues
)

BaselineData$Mu <- BaselineData$Ratio*BaselineData$Alpha
BaselineData$Xi <- 0
BaselineData$Kurtosis <- mapply(
  GetMsdlKurtosis,
  Mu = BaselineData$Mu,
  Alpha = BaselineData$Alpha,
  Xi = BaselineData$Xi
)
BaselineData$AlphaLabel <- factor(
  BaselineData$Alpha,
  levels = AlphaValues,
  labels = paste0("α = ", AlphaValues)
)

MuFixed <- 1.5
AlphaFixed <- 5
XiFixed <- 1
DeltaValues <- c(0.05, 0.10, 0.20, 0.30)

EtaMin <- 5
EtaMax <- 20
EtaValues <- seq(EtaMin, EtaMax, length.out = 400)

BaselineKurtosis <- GetMsdlKurtosis(
  Mu = MuFixed,
  Alpha = AlphaFixed,
  Xi = XiFixed
)

ContaminatedData <- expand.grid(
  Delta = DeltaValues,
  Eta = EtaValues
)

ContaminatedData$Kurtosis <- mapply(
  GetContaminatedMsdlKurtosis,
  Mu = MuFixed,
  Alpha = AlphaFixed,
  Xi = XiFixed,
  Delta = ContaminatedData$Delta,
  Eta = ContaminatedData$Eta
)
ContaminatedData$DeltaLabel <- factor(
  ContaminatedData$Delta,
  levels = DeltaValues,
  labels = c("δ = 0.05", "δ = 0.10", "δ = 0.20", "δ = 0.30")
)

CheckDeltaOrdering <- function(PlotData, Tolerance = 1e-10) {
  EtaUnique <- sort(unique(PlotData$Eta))
  FailedEta <- numeric(0)
  
  for (ThisEta in EtaUnique) {
    ThisData <- PlotData[PlotData$Eta == ThisEta, ]
    ThisData <- ThisData[order(ThisData$Delta), ]
    
    if (any(diff(ThisData$Kurtosis) > Tolerance)) {
      FailedEta <- c(FailedEta, ThisEta)
    }
  }
  
  FailedEta
}

FailedEtaValues <- CheckDeltaOrdering(ContaminatedData)

if (length(FailedEtaValues) > 0) {
  stop(
    paste0(
      "The selected eta range produces crossing/reordered delta curves. ",
      "Increase EtaMin or change the displayed parameter configuration. ",
      "First failed eta value: ", round(min(FailedEtaValues), 4), "."
    )
  )
} else {
  message(
    paste0(
      "Delta-ordering check passed for eta in [", EtaMin, ", ", EtaMax, "]."
    )
  )
}

BaseTheme <- theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15, color = "black"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    legend.position = "bottom",
    legend.key.width = grid::unit(1.5, "cm"),
    legend.box = "horizontal",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    axis.ticks.length = grid::unit(0.15, "cm")
  )

BaselineColors <- c(
  "α = 1" = "#0072B2",
  "α = 2" = "#009E73",
  "α = 5" = "#D55E00",
  "α = 10" = "#CC79A7"
)

BaselineLineTypes <- c(
  "α = 1" = "solid",
  "α = 2" = "dashed",
  "α = 5" = "dotdash",
  "α = 10" = "dotted"
)

ContaminatedColors <- c(
  "δ = 0.05" = "#0072B2",
  "δ = 0.10" = "#009E73",
  "δ = 0.20" = "#D55E00",
  "δ = 0.30" = "#CC79A7"
)

ContaminatedLineTypes <- c(
  "δ = 0.05" = "solid",
  "δ = 0.10" = "dashed",
  "δ = 0.20" = "dotdash",
  "δ = 0.30" = "dotted"
)

BaselinePlot <- ggplot(
  BaselineData,
  aes(x = Ratio, y = Kurtosis, color = AlphaLabel, linetype = AlphaLabel)
) +
  geom_line(linewidth = 1.15) +
  geom_hline(
    yintercept = c(6, 9),
    linetype = "longdash",
    color = "gray45",
    linewidth = 0.8
  ) +
  scale_color_manual(values = BaselineColors, name = NULL) +
  scale_linetype_manual(values = BaselineLineTypes, name = NULL) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2)
  ) +
  labs(
    title = "Baseline MSDL kurtosis",
    subtitle = "x = |μ - ξ| / α over the admissible range",
    x = "|μ - ξ| / α",
    y = "Kurtosis"
  ) +
  BaseTheme

ContaminatedPlot <- ggplot(
  ContaminatedData,
  aes(x = Eta, y = Kurtosis, color = DeltaLabel, linetype = DeltaLabel)
) +
  geom_line(linewidth = 1.15) +
  geom_hline(
    yintercept = BaselineKurtosis,
    linetype = "longdash",
    color = "gray45",
    linewidth = 0.8
  ) +
  scale_color_manual(values = ContaminatedColors, name = NULL) +
  scale_linetype_manual(values = ContaminatedLineTypes, name = NULL) +
  scale_x_continuous(
    limits = c(EtaMin, EtaMax),
    breaks = seq(EtaMin, EtaMax, by = 3)
  ) +
  labs(
    title = "Contaminated MSDL kurtosis",
    subtitle = paste0(
      "μ = ", MuFixed,
      ", α = ", AlphaFixed,
      ", ξ = ", XiFixed
    ),
    x = "η",
    y = "Kurtosis"
  ) +
  BaseTheme

CombinedPlot <- BaselinePlot + ContaminatedPlot +
  plot_layout(ncol = 2)

OutputFile <- file.path(OutputDir, "MsdlCmsdlKurtosisFigure.pdf")

ggsave(
  filename = OutputFile,
  plot = CombinedPlot,
  device = cairo_pdf,
  width = 14,
  height = 6.8,
  units = "in",
  bg = "white"
)

print(CombinedPlot)

GenerateExploratoryPlots <- TRUE

if (GenerateExploratoryPlots) {
  VarianceFile <- file.path(OutputDir, "CmsdlVarianceGraph.pdf")
  pdf(VarianceFile, width = 9.6, height = 4.7)
  
  OldPar <- par(
    mfrow = c(1, 2),
    mar = c(3.4, 4.3, 1.45, 0.7),
    oma = c(0, 0, 0, 0),
    mgp = c(2.25, 0.70, 0),
    bty = "l",
    cex.axis = 1.00,
    cex.lab = 1.10
  )
  
  PlotStat(
    XAxis = "alpha",
    Stat = "variance",
    CurveOver = "eta",
    DeltaFixed = 0.05,
    DFixed = 0,
    EtaValues = c(2, 5, 10, 15),
    AlphaRange = seq(0.1, 5, length.out = 200),
    LegendPosition = "topleft"
  )
  
  PlotStat(
    XAxis = "alpha",
    Stat = "variance",
    CurveOver = "delta",
    EtaFixed = 2,
    DFixed = 0,
    DeltaValues = c(0, 0.05, 0.10, 0.20),
    AlphaRange = seq(0.1, 5, length.out = 200),
    LegendPosition = "topleft"
  )
  
  par(OldPar)
  dev.off()
  
  KurtosisFile <- file.path(OutputDir, "CmsdlKurtosisGraph.pdf")
  pdf(KurtosisFile, width = 9.6, height = 7.4)
  
  OldPar <- par(
    mfrow = c(2, 2),
    mar = c(3.4, 4.3, 1.45, 0.7),
    oma = c(0, 0, 0, 0),
    mgp = c(2.25, 0.70, 0),
    bty = "l",
    cex.axis = 1.00,
    cex.lab = 1.10
  )
  
  PlotStat(
    XAxis = "alpha",
    Stat = "kurtosis",
    CurveOver = "eta",
    DeltaFixed = 0.05,
    DFixed = 0,
    EtaValues = c(2, 5, 10, 15),
    AlphaRange = seq(0.1, 5, length.out = 200),
    LegendPosition = "right"
  )
  
  PlotStat(
    XAxis = "alpha",
    Stat = "kurtosis",
    CurveOver = "eta",
    DeltaFixed = 0.05,
    DFixed = 0.5,
    EtaValues = c(2, 5, 10, 15),
    AlphaRange = seq(0.500001, 5, length.out = 200),
    LegendPosition = "right"
  )
  
  PlotStat(
    XAxis = "alpha",
    Stat = "kurtosis",
    CurveOver = "delta",
    EtaFixed = 2,
    DFixed = 0,
    DeltaValues = c(0, 0.05, 0.10, 0.20),
    AlphaRange = seq(0.1, 5, length.out = 200),
    LegendPosition = "right"
  )
  
  PlotStat(
    XAxis = "alpha",
    Stat = "kurtosis",
    CurveOver = "delta",
    EtaFixed = 2,
    DFixed = 0.5,
    DeltaValues = c(0, 0.05, 0.10, 0.20),
    AlphaRange = seq(0.500001, 5, length.out = 200),
    LegendPosition = "right"
  )
  
  par(OldPar)
  dev.off()
}
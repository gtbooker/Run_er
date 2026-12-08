# =====================================================================
# Relative frequency / Explanatory Ratio (ER), simplified
# Usage:
#   run_er(expl, start, end, presence = 1, absence = 2, use_area = TRUE, unit = "km")
#   run_er_multi(list(a = r1, b = r2), start, end, presence = 1, absence = c(2, 3))
# Requires: terra, ggplot2
# =====================================================================
library(terra)
library(ggplot2)

# Per-class table: size = eligible area/pixels, gain = those that changed
class_table <- function(expl, start, end, presence, absence,
                        mask = NULL, use_area = FALSE, unit = "km") {
  avail <- start %in% presence
  if (!is.null(mask)) avail <- avail & (mask == 1)
  gain <- avail & (end %in% absence)

  total <- function(cells) {
    r <- ifel(cells, expl, NA)
    if (use_area) {
      a <- expanse(r, byValue = TRUE, unit = unit)
      data.frame(class = a$value, n = a$area)
    } else {
      f <- freq(r)
      data.frame(class = f$value, n = f$count)
    }
  }

  size <- total(avail)
  g    <- total(gain)
  tab  <- merge(setNames(size, c("class", "size")),
                setNames(g,    c("class", "gain")),
                by = "class", all.x = TRUE)
  tab$gain[is.na(tab$gain)] <- 0
  tab[order(-(tab$gain / tab$size)), ]          # steepest class first
}

# Relative frequency table, ER and calibration AUC
summarise_er <- function(tab) {
  S <- sum(tab$size); G <- sum(tab$gain)

  tab$relfreq          <- tab$gain / tab$size
  tab$ratio_to_uniform <- tab$relfreq / (G / S)
  tab$behavior         <- ifelse(tab$ratio_to_uniform > 1, "Target", "Avoid")

  ER <- sum(abs(tab$gain - tab$size * G / S)) / (2 * G * (1 - G / S))

  x <- c(0, cumsum(tab$size)); y <- c(0, cumsum(tab$gain))
  AUC <- sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2) / (S * G)

  list(table = tab, ER = ER, AUC = AUC)
}

# Calibration (gain) curve
plot_gain_curve <- function(tab, auc, labels = NULL, title = "", unit = "pixels",
                            k = 1000,
                            xlab = "Cumulative initial size",
                            ylab = "Cumulative change") {
  S <- sum(tab$size); G <- sum(tab$gain)
  pt <- as.character(tab$class)
  if (!is.null(labels)) pt <- unname(labels[pt])

  curve <- data.frame(x = c(0, cumsum(tab$size)) / k,
                      y = c(0, cumsum(tab$gain)) / k,
                      label = c("", pt))
  ref <- data.frame(
    x = c(0, G, S, 0, S) / k,
    y = c(0, G, G, 0, G) / k,
    line = rep(c("Perfect", "Uniform"), c(3, 2))
  )

  ggplot() +
    geom_line(data = ref, aes(x, y, colour = line)) +
    geom_line(data = curve, aes(x, y, colour = "Calibration")) +
    geom_point(data = curve, aes(x, y, colour = "Calibration")) +
    geom_text(data = curve, aes(x, y, label = label),
              hjust = -0.1, vjust = 1.5, size = 3) +
    scale_colour_manual(values = c(Perfect = "black", Uniform = "grey50",
                                   Calibration = "red"), name = NULL) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.8, size = 4,
             label = sprintf("Area Under\nCalibration Curve\n= %.3f", auc)) +
    labs(title = title,
         x = xlab,
         y = ylab) +
    theme_minimal()
}

# One explanatory variable
run_er <- function(expl, start, end, presence, absence, mask = NULL,
                   labels = NULL, title = "Explanatory map",
                   use_area = FALSE, unit = "km") {
  tab <- class_table(expl, start, end, presence, absence, mask, use_area, unit)
  res <- summarise_er(tab)
  unit_lab <- if (use_area) paste0(unit, "\u00b2") else "pixels"
  res$plot <- plot_gain_curve(res$table, res$AUC, labels, title, unit_lab)
  res
}

# Several explanatory variables (multi-layer SpatRaster or named list).
# `labels` can be NULL, one named vector, or a list of named vectors by variable.
run_er_multi <- function(explanatory, start, end, presence, absence, mask = NULL,
                         labels = NULL, use_area = FALSE, unit = "km") {
  if (inherits(explanatory, "SpatRaster")) {
    explanatory <- setNames(as.list(explanatory), names(explanatory))
  }
  if (is.null(names(explanatory))) {
    names(explanatory) <- paste0("var", seq_along(explanatory))
  }

  results <- Map(function(r, nm) {
    lab <- if (is.list(labels)) labels[[nm]] else labels
    run_er(r, start, end, presence, absence, mask, lab, nm, use_area, unit)
  }, explanatory, names(explanatory))

  summary <- data.frame(
    variable = names(results),
    ER  = sapply(results, `[[`, "ER"),
    AUC = sapply(results, `[[`, "AUC"),
    row.names = NULL
  )
  list(summary = summary[order(-summary$ER), ], results = results)
}

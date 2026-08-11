############################################################
# 11_graphical_abstract.R — graphical abstract
#
# Three panels, left to right: study design -> analysis -> findings.
#
# Reads : data/processed/sleep_data_clean_for_imputation.csv  (the keystone)
#         data/processed/mice_imputation_m100.rds             (the mids)
# Writes: outputs/figures/Graphical_Abstract.tif        (1200 dpi)
#         outputs/figures/Graphical_Abstract_300dpi.tif (Elsevier's stated minimum)
#         outputs/reports/11_graphical_abstract.txt
#
# EVERY number is derived and asserted against the published Table 2 before a
# single mark is drawn; nothing here is typed in by hand.
#
# The reference deck (Graphical Abstract/Graphical Abstract.pptx, March 2026)
# belongs to the withdrawn predictive version: it advertised "LR vs RF vs XGB",
# "LR best: AUC = 0.722" and a sex OR of 0.08. None of that survives in this
# manuscript, so this is a rebuild on the same three-panel skeleton, not a
# retouch. C6/C7 are deliberately ABSENT: no component-level association
# survived correction for multiple comparisons, so putting them in the shop
# window would advertise a result the paper does not claim.
#
# COLOUR ENCODES THE VARIABLE'S DOMAIN, never whether an estimate is
# significant -- the same rule, and the same three hues, as Figure 2. Validated
# for colour-vision deficiency (worst adjacent pair dE 11.0 deutan / 25.8
# normal). Every row is also named in text, so identity is never colour-alone.
############################################################

ROOT <- here::here()
suppressMessages(library(mice))

LOG <- file.path(ROOT, "outputs/reports/11_graphical_abstract.txt")
dir.create(dirname(LOG), recursive = TRUE, showWarnings = FALSE)
con <- file(LOG, open = "wt")
say <- function(...) { s <- sprintf(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = con) }
t0 <- Sys.time()
say("=== GRAPHICAL ABSTRACT ===  %s", format(t0, "%Y-%m-%d %H:%M:%S"))

## ---------- counts, from the keystone ----------
d <- read.csv(file.path(ROOT, "data/processed/sleep_data_clean_for_imputation.csv"),
              stringsAsFactors = FALSE, check.names = TRUE)
comps  <- paste0("Comp.", 1:7)
n_obs  <- rowSums(!is.na(d[, comps]))
n_total <- nrow(d); n_analytic <- sum(n_obs >= 1); n_excl <- sum(n_obs == 0)
n_female <- sum(d$sex == "female")
pct_female <- 100 * n_female / n_total
age_med <- median(d$age); age_q <- quantile(d$age, c(.25, .75), type = 2)

# prevalence of poor sleep among participants with a complete PSQI, which is
# the figure the manuscript reports in Results
cc      <- n_obs == 7
psqi_cc <- rowSums(d[cc, comps])
pct_poor <- 100 * mean(psqi_cc > 5)

say("\n  assessed %d | analytic %d | excluded %d", n_total, n_analytic, n_excl)
say("  female %d (%.1f%%) | median age %g (IQR %g-%g)",
    n_female, pct_female, age_med, age_q[1], age_q[2])
say("  poor sleepers among complete PSQI (n = %d): %.1f%%", sum(cc), pct_poor)
stopifnot(n_total == 289, n_analytic == 206, n_excl == 83,
          round(pct_poor, 1) == 79.5, age_med == 21)
say("  [assert OK] 289 / 206 / 83, median age 21, 79.5%% poor sleepers")

## ---------- the model, refitted exactly as 05_table2_global_model.R ----------
mids  <- readRDS(file.path(ROOT, "data/processed/mice_imputation_m100.rds"))
orig  <- mids$data
n_imp <- mids$m
id_206 <- which(rowSums(!is.na(orig[, comps])) >= 1)
stopifnot(length(id_206) == n_analytic)

long <- complete(mids, "long")
long$bmi  <- long$weight / ((long$height / 100)^2)
long$bmic <- factor(ifelse(long$bmi < 25, "Normal",
                    ifelse(long$bmi < 30, "Overweight", "Obesity")),
                    levels = c("Normal", "Overweight", "Obesity"))
long$sex  <- factor(long$sex, levels = c("female", "male"))
long$.id  <- as.integer(long$.id)
long$poor <- as.integer(rowSums(long[, comps]) > 5)

fits <- vector("list", n_imp)
for (i in seq_len(n_imp)) {
  di <- long[long$.imp == i, ]
  fits[[i]] <- glm(poor ~ sex + age + bmic + hb,
                   data = di[di$.id %in% id_206, ], family = binomial())
}
pl <- summary(pool(as.mira(fits)), conf.int = TRUE)
pl <- pl[pl$term != "(Intercept)", ]
pl$term <- as.character(pl$term)      # never index a label vector with a factor
pl$or <- exp(pl$estimate); pl$lo <- exp(pl$`2.5 %`); pl$hi <- exp(pl$`97.5 %`)

PUB <- c(sexmale = 0.060, bmicOverweight = 2.568, bmicObesity = 0.659, hb = 1.433)
say("\n--- assert plotted estimates against published Table 2 ---")
ok <- TRUE
for (k in names(PUB)) {
  v <- pl$or[pl$term == k]; dd <- abs(v - PUB[[k]]); pass <- dd < 0.006
  ok <- ok && pass
  say("  %-16s script %.4f  vs Table 2 %.3f   delta %.4f  %s",
      k, v, PUB[[k]], dd, if (pass) "ok" else "*** MISMATCH ***")
}
stopifnot(ok)

## ---------- rows of the forest ----------
SHOW <- c("sexmale", "bmicOverweight", "bmicObesity", "hb")
LAB  <- c(sexmale = "Male sex", bmicOverweight = "Overweight",
          bmicObesity = "Obesity", hb = "Hemoglobin")
DOM  <- c(sexmale = "#0072B2", bmicOverweight = "#D55E00",
          bmicObesity = "#D55E00", hb = "#009E73")
r <- pl[match(SHOW, pl$term), ]
r$lab <- LAB[SHOW]; r$col <- DOM[SHOW]

# Three decimals on a bound that would otherwise print as 1.00 without being 1:
# "1.00" reads as touching the null. Applies to bounds only, never to the OR.
hup   <- function(x, dgt) floor(x * 10^dgt + 0.5) / 10^dgt
f_or  <- function(x) sprintf("%.2f", hup(x, 2))
f_bnd <- function(x) if (identical(f_or(x), "1.00") && abs(x - 1) > 5e-4)
                       sprintf("%.3f", hup(x, 3)) else f_or(x)
r$txt <- sprintf("%s (%s–%s)", f_or(r$or), sapply(r$lo, f_bnd), sapply(r$hi, f_bnd))
stopifnot(r$txt[r$term == "hb"] == "1.43 (0.997–2.06)")   # the 3-dp rule must fire
say("\n  rows: %s", paste(sprintf("%s %s", r$lab, r$txt), collapse = " | "))

## ---------- drawing ----------
BLUE <- "#0072B2"; ORANGE <- "#D55E00"; GREEN <- "#009E73"
INK  <- "#1A1A1A"; MUTED <- "#5A5A5A"; RULE <- "#B9C6D2"
FILL_A <- "#EAF2F8"; FILL_B <- "#F2F2EF"; FILL_C <- "#FFFFFF"

draw <- function(path, res) {
  FIG_W <- 5.23; FIG_H <- 2.60          # 13.3 x 6.6 cm
  tiff(path, width = FIG_W, height = FIG_H, units = "in", res = res,
       compression = "lzw", pointsize = 8)
  op <- par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(0, 250), ylim = c(0, 100), axes = FALSE, xlab = "", ylab = "")
  rect(0, 0, 250, 100, col = "#FFFFFF", border = NA)

  CEX_H <- 0.92; CEX_B <- 0.66; CEX_S <- 0.58; CEX_V <- 0.52

  # EVERY string is measured against the box it lives in. The first version of
  # this figure guarded the WIDTH of the value labels but not their POSITION,
  # and they ran straight off the right-hand panel. Guard the edge, not the size.
  fits <- function(txt, cex, x0, x1, adj = 0) {
    w <- strwidth(txt, cex = cex)
    left <- if (adj == 0) x0 else x1 - w
    stopifnot(left >= x0 - 1e-6, left + w <= x1 + 1e-6)
    invisible(TRUE)
  }

  panel <- function(x0, x1, fill, title) {
    rect(x0, 6, x1, 94, col = fill, border = RULE, lwd = 0.8)
    rect(x0, 82, x1, 94, col = BLUE, border = NA)
    text((x0 + x1) / 2, 88, title, col = "white", font = 2, cex = CEX_H)
  }
  bullets <- function(x0, x1, y0, lines, lead = 8.2) {
    for (i in seq_along(lines)) {
      fits(lines[i], CEX_B, x0, x1)
      text(x0, y0 - lead * (i - 1), lines[i], adj = 0, cex = CEX_B, col = INK)
    }
  }

  # Findings gets the extra width: it carries the forest, and it is the panel a
  # reader stops on.
  AX0 <- 3; AX1 <- 61; BX0 <- 66; BX1 <- 124; CX0 <- 129; CX1 <- 247
  panel(AX0, AX1, FILL_A, "Study design")
  panel(BX0, BX1, FILL_B, "Analysis")
  panel(CX0, CX1, FILL_C, "Findings")

  # arrows between panels, left to right: the reading direction Elsevier asks for
  arrows(AX1 + 1.0, 50, BX0 - 1.0, 50, length = 0.03, lwd = 1.2, col = MUTED)
  arrows(BX1 + 1.0, 50, CX0 - 1.0, 50, length = 0.03, lwd = 1.2, col = MUTED)

  bullets(AX0 + 4, AX1 - 3, 74, c(
    "Cross-sectional study",
    "University community, Peru",
    sprintf("%d assessed", n_total),
    sprintf("→ %d analyzed", n_analytic),
    sprintf("Median age %g (IQR %g–%g)", age_med, age_q[1], age_q[2]),
    sprintf("%.0f%% women", pct_female),
    "PSQI, body composition,",
    "   hemoglobin"))

  bullets(BX0 + 4, BX1 - 3, 74, c(
    "Multiple imputation",
    "   (m = 100 datasets)",
    "Physiological variables",
    "   never inform the",
    "   sleep outcome",
    "Variables chosen without",
    "   using their link to",
    "   sleep quality",
    "One adjusted model"))

  # ---- hero number: place the caption after MEASURING the number ----
  hx <- CX0 + 5; hero <- sprintf("%.1f%%", pct_poor)
  text(hx, 72, hero, adj = 0, font = 2, cex = 1.6, col = BLUE)
  hx2 <- hx + strwidth(hero, cex = 1.6) + 3
  fits("poor sleep quality (PSQI > 5)", CEX_B, hx2, CX1 - 3)
  text(hx2, 73.5, "poor sleep quality", adj = 0, cex = CEX_B, col = INK)
  text(hx2, 68.0, "(PSQI > 5)", adj = 0, cex = CEX_S, col = MUTED)

  # ---- mini forest: three columns, label | plot | value ----
  LX0 <- CX0 + 4                     # labels
  PX0 <- CX0 + 34; PX1 <- CX0 + 82   # plotting region
  VX0 <- CX0 + 85; VX1 <- CX1 - 3    # values, right-aligned
  LO <- 0.012; HI <- 9
  # nothing may be silently clipped: a truncated bar would misstate a CI
  stopifnot(min(r$lo) > LO, max(r$hi) < HI)
  xm <- function(v) PX0 + (log10(v) - log10(LO)) / (log10(HI) - log10(LO)) * (PX1 - PX0)
  ys <- c(56, 47, 38, 29)

  segments(xm(1), 23, xm(1), 60, col = MUTED, lty = 2, lwd = 0.8)
  for (tk in c(0.05, 0.5, 5)) {
    segments(xm(tk), 23, xm(tk), 23.8, col = MUTED, lwd = 0.7)
    text(xm(tk), 20.2, format(tk), cex = CEX_V, col = MUTED)
  }
  segments(PX0, 23, PX1, 23, col = MUTED, lwd = 0.7)
  text((PX0 + PX1) / 2, 15.5, "odds ratio (95% CI), log scale", cex = CEX_V, col = MUTED)

  for (i in seq_len(nrow(r))) {
    fits(r$lab[i], CEX_S, LX0, PX0 - 2)
    fits(r$txt[i], CEX_V, VX0, VX1, adj = 1)
    text(LX0, ys[i], r$lab[i], adj = 0, cex = CEX_S, col = INK)
    segments(xm(r$lo[i]), ys[i], xm(r$hi[i]), ys[i], col = r$col[i], lwd = 1.5)
    points(xm(r$or[i]), ys[i], pch = 19, cex = 0.5, col = r$col[i])
    text(VX1, ys[i], r$txt[i], adj = 1, cex = CEX_V, col = MUTED)
  }

  # the honest one-line takeaway, INSIDE the panel
  take <- "Sex was the only variable associated with sleep quality"
  fits(take, CEX_V, CX0 + 3, CX1 - 3)
  text((CX0 + CX1) / 2, 9.5, take, cex = CEX_V, font = 2, col = INK)

  par(op); dev.off()
  invisible(path)
}

OUT <- file.path(ROOT, "outputs/figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
f1200 <- draw(file.path(OUT, "Graphical_Abstract.tif"), 1200)
f300  <- draw(file.path(OUT, "Graphical_Abstract_300dpi.tif"), 300)

say("\n  written: %s  (%.2f MB)", basename(f1200), file.size(f1200) / 1e6)
say("  written: %s  (%.2f MB)", basename(f300), file.size(f300) / 1e6)
say("  canvas 5.23 x 2.60 in = 13.3 x 6.6 cm; at 1200 dpi that is %d x %d px",
    round(5.23 * 1200), round(2.60 * 1200))
say("  Elsevier minimum is 1328 x 531 px at >= 300 dpi -- both files clear it.")
say("\nEND  %s  (%.2f min)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
close(con)

# CO2-fertilisation sensitivity figures, 16:9 slide (13.33 x 7.5 in, 300 dpi).
# Reads data/outputs/fert_sweep*.csv, shapley_values.csv (S = 1), c4mip_feedbacks.csv, data/inputs/fert_literature.csv
# and arora2020_cmip6_4xco2.csv, and the CSVs in fert_sweep/ written by fert_sweep_photo.py, fert_sweep_photo_grid.py
# and fert_sweep_spinup.py.
# Run from this folder: Rscript make_fert_sweep_figures.R   -> PNGs in figures/fert_sweep/
# All runs: DICE 2023 optimal controls (fixed, not re-optimized), DICE 2023 damages and discounting; S applied from 2020
# (S scales the CO2-fertilisation increment above 2020 CO2). Figures L and M are what-if spin-ups, not model runs.
suppressPackageStartupMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2)})
OUTD <- "../data/outputs"; FIG <- "fert_sweep"
dir.create(FIG, showWarnings = FALSE)
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e1"; GREY <- "#8a8984"; BAND <- "#ecebe6"
RED <- "#e34948"; BLUE <- "#2a78d6"
TXT <- 6.2
MINUS <- function(s) gsub("-", "−", s)
th <- theme_minimal(base_size = 18) +
  theme(text = element_text(colour = INK), axis.title = element_text(face = "bold", size = 17),
        axis.text = element_text(colour = INK2, size = 16), panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = 0.5),
        plot.title = element_text(face = "bold", size = 24, margin = margin(b = 18)),
        legend.position = "bottom", legend.text = element_text(size = 16), legend.title = element_blank(),
        legend.key.size = unit(1.6, "lines"), legend.key.spacing.x = unit(1.2, "lines"),
        plot.title.position = "plot", plot.margin = margin(18, 28, 14, 18),
        plot.background = element_rect(fill = "white", colour = NA))
save <- function(p, f) ggsave(file.path(FIG, f), p, width = 13.33, height = 7.5, dpi = 300, bg = "white")
rd <- function(f) read_csv(file.path(OUTD, f), show_col_types = FALSE)
dollars <- function(x) MINUS(ifelse(x < 0, sprintf("-$%g", -x), sprintf("$%g", x)))

# ---- B. DICE-CP Shapley contributions at S = 1, 0.63 and 0.30 ----
if (file.exists(file.path(OUTD, "fert_sweep_shapley.csv"))) {
  nm <- c(ocean = "Ocean buffer saturation", oceanT = "Ocean warming", fert = "CO2 fertilisation",
          photoT = "Photosynthesis warming response", vegT = "Plant respiration", soilT = "Soil respiration",
          perma = "Permafrost", net = "Net: all feedbacks")
  S1 <- rd("shapley_values.csv") %>% filter(metric == "SCC2020") %>% mutate(target_reduction_pct = 0)
  SS <- rd("fert_sweep_shapley.csv") %>% filter(metric == "SCC2020")
  Z <- bind_rows(S1, SS) %>% select(target_reduction_pct, process, shapley, all_on, all_off)
  Z <- bind_rows(Z %>% select(target_reduction_pct, process, shapley),
                 Z %>% distinct(target_reduction_pct, all_on, all_off) %>% transmute(target_reduction_pct, process = "net", shapley = all_on - all_off))
  ord <- Z %>% filter(target_reduction_pct == 0, process != "net") %>% arrange(shapley) %>% pull(process)
  lv <- c("S = 1 (standard)", "S = 0.63", "S = 0.30")
  Z <- Z %>% mutate(lab = factor(nm[process], levels = nm[c("net", ord)]),
                    grp = factor(lv[match(target_reduction_pct, c(0, 37, 70))], levels = rev(lv)))
  pB <- ggplot(Z, aes(shapley, lab, fill = grp)) +
    geom_col(position = position_dodge(width = 0.82), width = 0.78) +
    geom_vline(xintercept = 0, colour = INK, linewidth = 0.8) +
    geom_text(aes(x = shapley + sign(shapley) * 0.4, label = MINUS(sprintf("%+.1f", shapley)), hjust = ifelse(shapley >= 0, 0, 1)),
              position = position_dodge(width = 0.82), size = 4.3, colour = INK) +
    scale_fill_manual(values = setNames(c("#b8d3f2", "#6aa2e6", "#1c5fb0"), lv), breaks = lv) +
    scale_x_continuous(expand = expansion(mult = 0.12), labels = dollars) +
    labs(x = "Contribution to the SCC in 2020 ($ per tCO2)", y = NULL, title = "DICE-CP: SCC in 2020 by feedback, with weaker CO2 fertilisation") +
    th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 16, colour = INK))
  save(pB, "B_shapley_by_fertilisation_strength.png")
}

# ---- C. Photosynthesis along the DICE-CP trajectories: warming (x), CO2 (y), colour = S, size = photosynthesis ----
# Data: fert_sweep/photo_trajectories.csv from fert_sweep_photo.py. Three s values (standard, 37 %, 70 % targets),
# points every 10 years, 2020-2200; all runs start from the same 2020 state.
if (file.exists(file.path(FIG, "photo_trajectories.csv"))) {
  lvC <- c("S = 1 (standard)", "S = 0.63", "S = 0.30")
  PH <- read_csv(file.path(FIG, "photo_trajectories.csv"), show_col_types = FALSE) %>%
    filter(target_reduction_pct %in% c(0, 37, 70)) %>%
    mutate(grp = factor(lvC[match(target_reduction_pct, c(0, 37, 70))], levels = lvC))
  pts <- PH %>% filter(year %% 10 == 0)
  st <- PH %>% filter(year == 2020)
  pC <- ggplot(PH, aes(TATM, CO2ppm, colour = grp)) +
    geom_path(linewidth = 1.1) +
    geom_point(data = pts, aes(size = photo)) +
    annotate("text", x = st$TATM[1] + 0.04, y = st$CO2ppm[1] - 12, hjust = 0, vjust = 1, size = TXT - 0.4, fontface = "bold", colour = INK,
             label = sprintf("2020: %.0f GtC/yr for every S", mean(st$photo))) +
    scale_colour_manual(values = setNames(c("#9cc0ec", "#2a78d6", "#0d3d78"), lvC), name = NULL) +
    scale_size_continuous(range = c(2, 11), name = "Photosynthesis (GtC/yr)", breaks = c(110, 120, 130, 140)) +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.06))) +
    scale_y_continuous(limits = c(370, 750), breaks = seq(400, 700, 100)) +
    labs(x = "Warming (\u00b0C)", y = "Atmospheric CO2 (ppm)", title = "Photosynthesis by warming and CO2, DICE-CP") +
    guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(size = 6, linewidth = 2)),
           size = guide_legend(order = 2, title.position = "left", override.aes = list(colour = GREY))) +
    th + theme(legend.box = "vertical", legend.title = element_text(size = 16))
  save(pC, "C_photosynthesis_trajectories.png")
}

# ---- D. Photosynthesis as a function of warming and CO2, one panel per S ----
# Data: fert_sweep/photo_grid.csv from fert_sweep_photo_grid.py (land-use loss held at its 2020 value).
if (file.exists(file.path(FIG, "photo_grid.csv"))) {
  lvD <- c("S = 1 (standard)", "S = 0.63", "S = 0.30")
  G <- read_csv(file.path(FIG, "photo_grid.csv"), show_col_types = FALSE) %>%
    mutate(panel = factor(lvD[match(round(s, 2), c(1, 0.63, 0.3))], levels = lvD))
  crn <- G %>% filter(T %in% c(0, 5), CO2ppm %in% c(280, 800)) %>%
    mutate(hj = ifelse(T == 0, -0.1, 1.1), vj = ifelse(CO2ppm == 280, -0.5, 1.5))
  pD <- ggplot(G, aes(T, CO2ppm, colour = photo)) +
    geom_point(shape = 15, size = 3.4) +
    geom_label(data = crn, aes(label = sprintf("%.0f", photo), hjust = hj, vjust = vj), colour = INK, fill = "white", label.size = 0,
               label.padding = unit(0.2, "lines"), size = TXT - 0.6, fontface = "bold") +
    facet_wrap(~panel, nrow = 1) +
    scale_colour_gradient(low = "#eef5e6", high = "#1d5e2a", name = "Photosynthesis (GtC/yr)", limits = c(90, 176), breaks = seq(100, 170, 20)) +
    scale_x_continuous(breaks = 0:5) + scale_y_continuous(breaks = seq(300, 800, 100)) +
    labs(x = "Warming (°C)", y = "Atmospheric CO2 (ppm)", title = "Photosynthesis by warming and CO2") +
    guides(colour = guide_colourbar(title.position = "top", barwidth = unit(22, "lines"), barheight = unit(1.1, "lines"))) +
    th + theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 17),
               panel.spacing = unit(2, "lines"), legend.title = element_text(size = 16, hjust = 0.5))
  save(pD, "D_photosynthesis_grid.png")
}

# ---- E. Negative vs positive feedbacks at S = 1, 0.63 and 0.30 (as meeting m2b) ----
if (file.exists(file.path(OUTD, "fert_sweep_shapley.csv"))) {
  lvE <- c("S = 1 (standard)", "S = 0.63", "S = 0.30")
  E <- bind_rows(rd("shapley_values.csv") %>% mutate(target_reduction_pct = 0), rd("fert_sweep_shapley.csv")) %>%
    filter(metric == "SCC2020") %>% group_by(target_reduction_pct) %>%
    summarise(`Positive feedbacks` = sum(shapley[shapley > 0]), `Negative feedbacks` = sum(shapley[shapley < 0]),
              Net = first(all_on) - first(all_off), .groups = "drop") %>%
    pivot_longer(-target_reduction_pct, names_to = "lab", values_to = "v") %>%
    mutate(lab = factor(lab, levels = rev(c("Positive feedbacks", "Negative feedbacks", "Net"))),
           grp = factor(lvE[match(target_reduction_pct, c(0, 37, 70))], levels = rev(lvE)))
  pE <- ggplot(E, aes(v, lab, fill = grp)) +
    geom_col(position = position_dodge(width = 0.84), width = 0.8) +
    geom_vline(xintercept = 0, colour = INK, linewidth = 0.8) +
    geom_text(aes(x = v + sign(v) * 0.8, label = MINUS(sprintf("%s$%.1f", ifelse(v > 0, "+", "-"), abs(v))), hjust = ifelse(v > 0, 0, 1)),
              position = position_dodge(width = 0.84), size = TXT - 0.4, fontface = "bold", colour = INK) +
    scale_fill_manual(values = setNames(c("#b8d3f2", "#6aa2e6", "#1c5fb0"), lvE), breaks = lvE) +
    scale_x_continuous(limits = c(-36, 50), breaks = seq(-30, 50, 10), labels = dollars) +
    labs(x = "Contribution to the SCC in 2020 ($ per tCO2)", y = NULL,
         title = "DICE-CP: positive and negative feedbacks in the SCC") +
    th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 20, colour = INK, face = "bold"))
  save(pE, "E_balancing_vs_reinforcing.png")
}

# ---- F / G. Land beta and gamma vs CMIP6 range, SCM at S = 1, 0.63, 0.30 (as meeting m3c / m3d) ----
A6 <- read_csv("../data/inputs/arora2020_cmip6_4xco2.csv", show_col_types = FALSE)
C4 <- rd("c4mip_feedbacks.csv"); TG <- rd("fert_sweep_targets.csv")
ORANGE <- "#eb6834"
land_fig <- function(par, title, xlab, lims) {
  lo <- min(A6[[par]]); hi <- max(A6[[par]])
  d <- bind_rows(tibble(lab = "DFAIR", value = C4[[par]][C4$model == "DFAIR"], y = 3, col = BLUE),
                 TG %>% filter(target_reduction_pct %in% c(0, 37, 70)) %>% arrange(target_reduction_pct) %>%
                   transmute(lab = sprintf("SCM, S = %s", ifelse(s == 1, "1", sprintf("%.2f", s))), value = .data[[par]],
                             y = 2:0, col = c("#f5b896", "#eb6834", "#a83c12")))
  ggplot() +
    annotate("rect", xmin = lo, xmax = hi, ymin = -0.5, ymax = 3.5, fill = BAND) +
    annotate("text", x = (lo + hi) / 2, y = 3.85, label = "CMIP6 range (11 models)", size = TXT, colour = INK2) +
    geom_point(data = d, aes(value, y, colour = I(col)), size = 10, shape = 18) +
    geom_text(data = d, aes(value + 0.025 * diff(lims), y, label = lab), hjust = 0, size = TXT, fontface = "bold", colour = INK) +
    scale_x_continuous(limits = lims, labels = function(x) MINUS(format(x))) + scale_y_continuous(limits = c(-0.6, 4.1)) +
    labs(x = xlab, y = NULL, title = title) +
    th + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
}
save(land_fig("beta_land", "Land carbon-concentration feedback strength (GtC/ppm)",
              "Land carbon uptake per ppm CO2 increase (GtC per ppm)", c(0, 2.0)), "F_land_beta.png")
save(land_fig("gamma_land", "Land carbon-climate feedback strength (GtC/°C)",
              "Change in land carbon uptake per °C of warming (GtC per °C)", c(-170, 40)), "G_land_gamma.png")

# ---- I. DICE-CP Shapley contributions across all six S values (small multiples, one panel per process) ----
# S = 1 from shapley_values.csv; 10-70 % from fert_sweep_shapley_full.csv (run_fert_sweep_shapley_full.py).
if (file.exists(file.path(OUTD, "fert_sweep_shapley_full.csv"))) {
  nmI <- c(ocean = "Ocean buffer saturation", oceanT = "Ocean warming", fert = "CO2 fertilisation",
           photoT = "Photosynthesis warming", vegT = "Plant respiration", soilT = "Soil respiration",
           perma = "Permafrost", net = "Net: all feedbacks")
  Z <- bind_rows(rd("shapley_values.csv") %>% mutate(target_reduction_pct = 0), rd("fert_sweep_shapley_full.csv")) %>%
    filter(metric == "SCC2020")
  Z <- bind_rows(Z %>% select(target_reduction_pct, process, shapley),
                 Z %>% distinct(target_reduction_pct, all_on, all_off) %>% transmute(target_reduction_pct, process = "net", shapley = all_on - all_off))
  ordI <- c("ocean", "soilT", "vegT", "perma", "oceanT", "photoT", "fert", "net")
  Z <- Z %>% mutate(panel = factor(nmI[process], levels = nmI[ordI]),
                    type = ifelse(process == "net", "net", ifelse(shapley > 0, "up", "down")))
  endsI <- Z %>% filter(target_reduction_pct %in% c(0, 70))
  pI <- ggplot(Z, aes(target_reduction_pct, shapley, colour = type)) +
    geom_hline(yintercept = 0, colour = INK2, linewidth = 0.5) +
    geom_line(linewidth = 1.6) + geom_point(size = 3.2) +
    geom_text(data = endsI, aes(label = MINUS(sprintf("%+.1f", shapley)), hjust = ifelse(target_reduction_pct == 0, -0.15, 1.15),
                                vjust = ifelse(shapley >= 0 & !(process == "net" & target_reduction_pct == 0), -0.9, 1.9)), size = 5, fontface = "bold", colour = INK) +
    facet_wrap(~panel, nrow = 2) +
    scale_colour_manual(values = c(up = RED, down = BLUE, net = GREY), guide = "none") +
    scale_x_continuous(breaks = c(0, 37, 70), labels = function(x) sprintf("%.2f", 1 - x / 100), expand = expansion(add = 6)) +
    scale_y_continuous(limits = c(-20, 26), breaks = seq(-20, 20, 10), labels = dollars) +
    labs(x = "S   (CO2 fertilization strength = S \u00d7 native SCM response)", y = "Contribution to SCC in 2020 ($ per tCO2)", title = "DICE-CP: SCC in 2020 by feedback, across fertilisation strengths") +
    th + theme(strip.text = element_text(face = "bold", size = 15), panel.spacing = unit(1.4, "lines"),
               axis.text = element_text(size = 13), panel.grid.minor = element_blank())
  save(pI, "I_shapley_across_s.png")
}

# ---- J. DICE-C (no permafrost) Shapley: bars at S = 1, 0.63, 0.30 (as B) and small multiples across S (as I) ----
# from fert_sweep_shapley_dicec.csv (run_fert_sweep_shapley_dicec.py); 6 feedbacks, permafrost off.
if (file.exists(file.path(OUTD, "fert_sweep_shapley_dicec.csv"))) {
  nmJ <- c(ocean = "Ocean buffer saturation", oceanT = "Ocean warming", fert = "CO2 fertilisation",
           photoT = "Photosynthesis warming response", vegT = "Plant respiration", soilT = "Soil respiration",
           net = "Net: all feedbacks")
  ZJ <- rd("fert_sweep_shapley_dicec.csv") %>% filter(metric == "SCC2020")
  ZJ <- bind_rows(ZJ %>% select(target_reduction_pct, process, shapley),
                  ZJ %>% distinct(target_reduction_pct, all_on, all_off) %>% transmute(target_reduction_pct, process = "net", shapley = all_on - all_off))
  # bars (as B)
  ordJ <- ZJ %>% filter(target_reduction_pct == 0, process != "net") %>% arrange(shapley) %>% pull(process)
  lvJ <- c("S = 1 (standard)", "S = 0.63", "S = 0.30")
  ZJb <- ZJ %>% filter(target_reduction_pct %in% c(0, 37, 70)) %>%
    mutate(lab = factor(nmJ[process], levels = nmJ[c("net", ordJ)]),
           grp = factor(lvJ[match(target_reduction_pct, c(0, 37, 70))], levels = rev(lvJ)))
  pJ <- ggplot(ZJb, aes(shapley, lab, fill = grp)) +
    geom_col(position = position_dodge(width = 0.82), width = 0.78) +
    geom_vline(xintercept = 0, colour = INK, linewidth = 0.8) +
    geom_text(aes(x = shapley + sign(shapley) * 0.4, label = MINUS(sprintf("%+.1f", shapley)), hjust = ifelse(shapley >= 0, 0, 1)),
              position = position_dodge(width = 0.82), size = 4.3, colour = INK) +
    scale_fill_manual(values = setNames(c("#b8d3f2", "#6aa2e6", "#1c5fb0"), lvJ), breaks = lvJ) +
    scale_x_continuous(expand = expansion(mult = 0.12), labels = dollars) +
    labs(x = "Contribution to the SCC in 2020 ($ per tCO2)", y = NULL, title = "DICE-C: SCC in 2020 by feedback, with weaker CO2 fertilisation") +
    th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 16, colour = INK))
  save(pJ, "J_dicec_shapley_by_S.png")
  # small multiples (as I), x = S
  nmK <- nmJ; nmK["photoT"] <- "Photosynthesis warming"
  ordK <- c("ocean", "soilT", "vegT", "oceanT", "photoT", "fert", "net")
  ZK <- ZJ %>% mutate(panel = factor(nmK[process], levels = nmK[ordK]),
                      type = ifelse(process == "net", "net", ifelse(shapley > 0, "up", "down")))
  endsK <- ZK %>% filter(target_reduction_pct %in% c(0, 70))
  pK <- ggplot(ZK, aes(target_reduction_pct, shapley, colour = type)) +
    geom_hline(yintercept = 0, colour = INK2, linewidth = 0.5) +
    geom_line(linewidth = 1.6) + geom_point(size = 3.2) +
    geom_text(data = endsK, aes(label = MINUS(sprintf("%+.1f", shapley)), hjust = ifelse(target_reduction_pct == 0, -0.15, 1.15),
                                vjust = ifelse(shapley >= 0 & !(process == "net" & target_reduction_pct == 0), -0.9, 1.9)), size = 5, fontface = "bold", colour = INK) +
    facet_wrap(~panel, nrow = 2) +
    scale_colour_manual(values = c(up = RED, down = BLUE, net = GREY), guide = "none") +
    scale_x_continuous(breaks = c(0, 37, 70), labels = function(x) sprintf("%.2f", 1 - x / 100), expand = expansion(add = 6)) +
    scale_y_continuous(limits = c(-20, 26), breaks = seq(-20, 20, 10), labels = dollars) +
    labs(x = "S   (CO2 fertilization strength = S × native SCM response)", y = "Contribution to SCC in 2020 ($ per tCO2)",
         title = "DICE-C: SCC in 2020 by feedback, across fertilisation strengths") +
    th + theme(strip.text = element_text(face = "bold", size = 15), panel.spacing = unit(1.4, "lines"),
               axis.text = element_text(size = 13), panel.grid.minor = element_blank())
  save(pK, "K_dicec_shapley_across_S.png")
}

# ---- A (literature). SCC2020 vs S with literature estimates above (patchwork, shared x-axis) ----
# Data: fert_sweep.csv from the 2020-anchored implementation (s scales the fertilisation increment above 2020 CO2;
# 2020 photosynthesis identical for every s) and data/inputs/fert_literature.csv (checked against Fleischer & Terrer 2022 and the Tang et al. 2026 abstract).
# Both panels use coord_cartesian with the same x-range and no expansion, so the x-axes line up exactly.
suppressPackageStartupMessages(library(patchwork))
ORANGE <- "#eb6834"
XR <- c(-6, 86)
# x is plotted as the land-beta reduction (%) = 100 (1 - s) and labelled as s, so s = 1 (standard SCM) is on the left
xsc <- scale_x_continuous(breaks = seq(0, 70, 10), labels = function(x) sprintf("%.1f", 1 - x / 100))
targets <- c(0, 10, 25, 37, 50, 70)
LIT <- read_csv("../data/inputs/fert_literature.csv", comment = "#", show_col_types = FALSE) %>%
  mutate(src = factor(source_label, levels = unique(source_label)), y = 4 - as.integer(src),
         glob = grepl("global", scope), nut = sub(" vs carbon-only", "", comparison))
rowsL <- LIT %>% group_by(src, scope, y, glob) %>% summarise(lo = min(reduction_pct), hi = max(reduction_pct), .groups = "drop")
pTop <- ggplot() +
  geom_vline(xintercept = targets, colour = GREY, linewidth = 0.4, linetype = "13", alpha = 0.7) +
  geom_segment(data = rowsL %>% filter(hi > lo), aes(x = lo, xend = hi, y = y, yend = y), colour = GREY, linewidth = 1.2) +
  geom_point(data = LIT, aes(reduction_pct, y, colour = glob, shape = glob, size = glob)) +
  geom_text(data = LIT, aes(reduction_pct, y + ifelse(glob, 0.44, 0.36), label = sprintf("%s %.2f", nut, 1 - reduction_pct / 100)),
            size = TXT - 1.2, fontface = "bold", colour = INK) +
  geom_text(data = rowsL, aes(x = -9, y = y + 0.12, label = src), hjust = 1, size = TXT - 1.8, fontface = "bold", colour = INK) +
  geom_text(data = rowsL, aes(x = -9, y = y - 0.28, label = scope), hjust = 1, size = TXT - 2.2, colour = INK2) +
  scale_colour_manual(values = c(`TRUE` = ORANGE, `FALSE` = BLUE), guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
  scale_size_manual(values = c(`TRUE` = 8, `FALSE` = 5), guide = "none") +
  xsc + scale_y_continuous(breaks = NULL) +
  coord_cartesian(xlim = XR, ylim = c(0.55, 3.75), expand = FALSE, clip = "off") +
  labs(x = NULL, y = NULL, title = "SCC in 2020 with weaker CO2 fertilisation") +
  th + theme(axis.text.x = element_blank(), plot.title = element_text(face = "bold", size = 24, hjust = 0, margin = margin(b = 14, l = -250)),
             plot.title.position = "plot", panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
             plot.margin = margin(6, 28, 4, 250))
Rn <- rd("fert_sweep.csv"); TGn <- rd("fert_sweep_targets.csv")
refn <- Rn$SCC2020[Rn$configuration == "DICE 2023"]; refp <- Rn$SCC2020[Rn$configuration == "DICE 2023 + permafrost"]
An <- Rn %>% filter(configuration %in% c("DICE-C", "DICE-CP")) %>%
  left_join(TGn %>% select(target_reduction_pct, red = beta_land_reduction_pct), by = "target_reduction_pct") %>%
  mutate(configuration = factor(configuration, levels = c("DICE-C", "DICE-CP")))
endsn <- An %>% group_by(configuration) %>% filter(red == min(red) | red == max(red)) %>% ungroup()
ylo <- floor(min(An$SCC2020, refn, refp) / 5) * 5 - 1; yhi <- ceiling(max(An$SCC2020, refn, refp) / 5) * 5 + 1
pBot <- ggplot() +
  geom_vline(xintercept = targets, colour = GREY, linewidth = 0.4, linetype = "13", alpha = 0.7) +
  # DFAIR references, dashed: grey = DICE 2023, red = DICE 2023 + permafrost (same pairing as the SCM lines)
  geom_hline(yintercept = refn, colour = GREY, linewidth = 1.1, linetype = "22") +
  geom_hline(yintercept = refp, colour = RED, linewidth = 1.1, linetype = "22") +
  annotate("text", x = 85, y = refn, label = sprintf("DICE 2023  $%.1f", refn), hjust = 1, vjust = 1.6, size = TXT, colour = INK2, fontface = "bold") +
  annotate("text", x = 85, y = refp, label = sprintf("DICE 2023 + permafrost  $%.1f", refp), hjust = 1, vjust = -0.6, size = TXT, colour = INK2, fontface = "bold") +
  geom_line(data = An, aes(red, SCC2020, colour = configuration), linewidth = 1.8) +
  geom_point(data = An, aes(red, SCC2020, colour = configuration), size = 4.5) +
  geom_text(data = endsn, aes(red, SCC2020, label = sprintf("$%.1f", SCC2020), hjust = ifelse(red < 35, 0.3, -0.3),
                              vjust = ifelse(red < 35, -1.0, 0.5)), size = TXT, fontface = "bold", colour = INK) +
  scale_colour_manual(values = c("DICE-C" = GREY, "DICE-CP" = RED)) +
  xsc + scale_y_continuous(labels = dollars) +
  coord_cartesian(xlim = XR, ylim = c(ylo, yhi), expand = FALSE, clip = "off") +
  labs(x = "S   (CO2 fertilization strength = S × native SCM response)", y = "SCC in 2020 ($ per tCO2)") +
  guides(colour = guide_legend(override.aes = list(linewidth = 2.5, size = 6))) +
  th + theme(panel.grid.major.x = element_line(colour = GRID, linewidth = 0.5), panel.grid.minor = element_blank(),
             plot.margin = margin(4, 28, 10, 18))
pAl <- pTop / pBot + plot_layout(heights = c(0.3, 0.7)) +
  plot_annotation(theme = theme(plot.margin = margin(18, 0, 0, 18), plot.background = element_rect(fill = "white", colour = NA)))
ggsave(file.path(FIG, "A_scc_vs_land_beta_reduction_lit.png"), pAl, width = 13.33, height = 7.5, dpi = 300, bg = "white")

# ---- L. What-if: S applied over the whole 1800-2020 spin-up -> CO2 in 2020 (not what the sweep runs do) ----
# from fert_sweep/spinup_trajectories.csv (fert_sweep_spinup.py); observed = CMIP6 historical CO2 (RCMIP, SSP2-4.5 after 2014).
spin_fig <- function(csv, title, out, s1 = "S = 1 (as run)") {
  L <- read_csv(file.path(FIG, csv), show_col_types = FALSE) %>% filter(year >= 1900)
  sv <- sort(unique(L$s), decreasing = TRUE)
  lvL <- c(sprintf("S = %s", ifelse(sv == 1, "1", sprintf("%.2f", sv))), "Observed")
  colL <- setNames(c("#9cc3ee", "#6aa2e6", "#3f84d9", "#2a6cc0", "#1c5fb0", "#0d3f80", INK), lvL)
  LL <- bind_rows(L %>% mutate(grp = lvL[match(s, sv)], val = CO2ppm),
                  L %>% filter(s == 1, !is.na(obs)) %>% mutate(grp = "Observed", val = obs)) %>%
    mutate(grp = factor(grp, levels = lvL))
  endL <- LL %>% filter(year == 2020) %>% arrange(val) %>%
    mutate(lab = sprintf("%s   %.0f ppm", ifelse(grp == "S = 1", s1, as.character(grp)), val))
  gap <- 8; ly <- endL$val                       # spread label positions so they are >= gap ppm apart
  for (i in seq_along(ly)[-1]) ly[i] <- max(ly[i], ly[i - 1] + gap)
  endL$ly <- ly
  pL <- ggplot(LL, aes(year, val, colour = grp)) +
    geom_line(aes(linewidth = grp == "Observed")) +
    scale_linewidth_manual(values = c(`FALSE` = 1.5, `TRUE` = 1.1), guide = "none") +
    geom_point(data = endL, size = 3.2) +
    geom_segment(data = endL, aes(x = 2021, xend = 2027, y = val, yend = ly), linewidth = 0.6) +
    geom_point(data = endL, aes(x = 2028, y = ly), size = 3.2) +
    geom_text(data = endL, aes(x = 2030, y = ly, label = lab), hjust = 0, size = 5.4, fontface = "bold", colour = INK) +
    scale_colour_manual(values = colL, guide = "none") +
    scale_x_continuous(breaks = seq(1900, 2020, 20), limits = c(1900, 2062), expand = expansion(add = c(2, 0))) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = "Atmospheric CO2 (ppm)", title = title) +
    th + theme(panel.grid.major.x = element_blank())
  save(pL, out)
}
if (file.exists(file.path(FIG, "spinup_trajectories.csv")))
  spin_fig("spinup_trajectories.csv", "Atmospheric CO2 if S were applied from 1800 instead of 2020", "L_spinup_co2_by_S.png")
# M: spin-up (S = 1) with and without the pre-2020 permafrost release (23 GtC) added to the atmosphere
# (fert_sweep_spinup.py and fert_sweep_spinup.py --perma). The model as run uses the spin-up without it.
if (file.exists(file.path(FIG, "spinup_trajectories_perma.csv"))) {
  rs <- function(f) read_csv(file.path(FIG, f), show_col_types = FALSE) %>% filter(s == 1, year >= 1900)
  a0 <- rs("spinup_trajectories.csv"); a1 <- rs("spinup_trajectories_perma.csv")
  lvM <- c("With permafrost", "No permafrost (as run)", "Observed")
  MM <- bind_rows(a1 %>% transmute(year, val = CO2ppm, grp = lvM[1]), a0 %>% transmute(year, val = CO2ppm, grp = lvM[2]),
                  a0 %>% filter(!is.na(obs)) %>% transmute(year, val = obs, grp = lvM[3])) %>% mutate(grp = factor(grp, levels = lvM))
  endM <- MM %>% filter(year == 2020) %>% arrange(val) %>% mutate(lab = sprintf("%s   %.0f ppm", grp, val))
  ly <- endM$val; for (i in seq_along(ly)[-1]) ly[i] <- max(ly[i], ly[i - 1] + 8); endM$ly <- ly
  pM <- ggplot(MM, aes(year, val, colour = grp)) +
    geom_line(aes(linewidth = grp == "Observed")) +
    scale_linewidth_manual(values = c(`FALSE` = 1.6, `TRUE` = 1.1), guide = "none") +
    geom_point(data = endM, size = 3.2) +
    geom_segment(data = endM, aes(x = 2021, xend = 2027, y = val, yend = ly), linewidth = 0.6) +
    geom_point(data = endM, aes(x = 2028, y = ly), size = 3.2) +
    geom_text(data = endM, aes(x = 2030, y = ly, label = lab), hjust = 0, size = 5.4, fontface = "bold", colour = INK) +
    scale_colour_manual(values = setNames(c(RED, GREY, INK), lvM), guide = "none") +
    scale_x_continuous(breaks = seq(1900, 2020, 20), limits = c(1900, 2080), expand = expansion(add = c(2, 0))) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = "Atmospheric CO2 (ppm)", title = "Spin-up CO2 with and without pre-2020 permafrost emissions") +
    th + theme(panel.grid.major.x = element_blank())
  save(pM, "M_spinup_co2_permafrost.png")
}

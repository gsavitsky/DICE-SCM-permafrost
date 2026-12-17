# Meeting figures: one point per figure, sized for a 16:9 slide (13.33 x 7.5 in, 300 dpi).
# Reads only data/outputs/*.csv and data/inputs/arora2020_cmip6_4xco2.csv; no models are rerun.
# Run from this folder: Rscript make_meeting_figures.R   -> PNGs in figures/meeting/
# All SCCs: DICE 2023 default controls (fixed, not re-optimized), 2020 emission.
suppressPackageStartupMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2)})
OUTD <- "../data/outputs"; IND <- "../data/inputs"; FIG <- "meeting"
dir.create(FIG, showWarnings = FALSE)
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e1"; GREY <- "#8a8984"; BAND <- "#e4e3de"
RED <- "#e34948"; BLUE <- "#2a78d6"; ORANGE <- "#eb6834"     # fig08 reinforcing / balancing; fig01 SCM colour
TXT <- 6.2                                                  # annotation text size (mm), ~18 pt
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
thick_keys <- guides(fill = guide_legend(override.aes = list(linewidth = 0)), colour = guide_legend(override.aes = list(size = 7)))
save <- function(p, f) ggsave(file.path(FIG, f), p, width = 13.33, height = 7.5, dpi = 300, bg = "white")
rd <- function(f, dir = OUTD) read_csv(file.path(dir, f), show_col_types = FALSE)
CHECK <- list()   # every number placed on a figure, for the verification table
chk <- function(fig, what, value, source) CHECK[[length(CHECK) + 1]] <<- tibble(figure = fig, quantity = what, value = value, source = source)

# ---- 1. SCC by carbon cycle, with and without permafrost ----
# configurations.csv rows matching the README table (45.0, 48.9, 45.6, 49.9): the four without "gradual only".
CF <- rd("configurations.csv")
rows1 <- c("DICE 2023", "DICE 2023 + permafrost", "DICE-C (SCM)", "DICE-CP (SCM + permafrost)")
D1 <- CF %>% filter(configuration %in% rows1) %>%
  mutate(cc = factor(ifelse(grepl("SCM", configuration), "SCM", "DFAIR"), levels = c("DFAIR", "SCM")),
         perma = factor(ifelse(grepl("permafrost", configuration), "With permafrost", "Without permafrost"),
                        levels = c("Without permafrost", "With permafrost")))
for (i in seq_len(nrow(D1))) chk("1", paste("SCC2020", D1$configuration[i]), D1$SCC2020[i], "configurations.csv")
p1 <- ggplot(D1, aes(cc, SCC2020, colour = perma, group = perma)) +
  geom_line(linewidth = 1.8) + geom_point(size = 9) +
  geom_text(aes(label = sprintf("$%.1f", SCC2020), hjust = ifelse(cc == "DFAIR", 1.45, -0.45)),
            size = TXT + 0.6, fontface = "bold", colour = INK) +
  scale_colour_manual(values = c("Without permafrost" = GREY, "With permafrost" = RED)) +
  scale_x_discrete(expand = expansion(add = 0.6)) +
  scale_y_continuous(limits = c(42, 52), breaks = seq(42, 52, 2), labels = function(x) paste0("$", x)) +
  labs(x = "Carbon model", y = "SCC in 2020 ($ per tCO2)", title = "SCC in 2020 by carbon model, with and without permafrost") +
  guides(colour = guide_legend(override.aes = list(size = 7, linewidth = 2.5))) +
  th + theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 19, colour = INK, face = "bold"))
save(p1, "m1_scc_by_carbon_cycle.png")

# ---- 2a. SCC in 2020 by feedback (horizontal bars, as fig08) ----
SV <- rd("shapley_values.csv") %>% filter(metric == "SCC2020")
nm <- c(ocean = "Ocean buffer saturation", oceanT = "Ocean warming", fert = "CO2 fertilisation",
        photoT = "Photosynthesis warming response", vegT = "Plant respiration", soilT = "Soil respiration", perma = "Permafrost")
off <- SV$all_off[1]; on <- SV$all_on[1]
for (i in seq_len(nrow(SV))) chk("2a", paste("Shapley", SV$process[i]), SV$shapley[i], "shapley_values.csv")
chk("2a", "net (all_on - all_off)", on - off, "shapley_values.csv")
B <- bind_rows(SV %>% transmute(lab = nm[process], v = shapley) %>% arrange(v), tibble(lab = "Net: all feedbacks", v = on - off)) %>%
  mutate(type = factor(case_when(lab == "Net: all feedbacks" ~ "Net", v > 0 ~ "Reinforcing (raises SCC)", TRUE ~ "Balancing (lowers SCC)"),
                       levels = c("Reinforcing (raises SCC)", "Balancing (lowers SCC)", "Net")),
         lab = factor(lab, levels = lab))
p2 <- ggplot(B, aes(v, lab, fill = type)) + geom_col(width = 0.7) + geom_vline(xintercept = 0, colour = INK, linewidth = 0.8) +
  geom_text(aes(x = v + sign(v) * 0.4, label = MINUS(sprintf("%+.1f", v)), hjust = ifelse(v >= 0, 0, 1)), size = TXT, fontface = "bold", colour = INK) +
  scale_fill_manual(values = c("Reinforcing (raises SCC)" = RED, "Balancing (lowers SCC)" = BLUE, "Net" = GREY),
                    breaks = c("Reinforcing (raises SCC)", "Balancing (lowers SCC)")) +
  scale_x_continuous(limits = c(-18, 18), breaks = seq(-15, 15, 5), labels = function(x) MINUS(ifelse(x < 0, sprintf("-$%d", -x), sprintf("$%d", x)))) +
  labs(x = "Contribution to the SCC in 2020 ($ per tCO2)", y = NULL, title = "SCC in 2020 by feedback") +
  th + thick_keys + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 17, colour = INK))
save(p2, "m2a_scc_by_feedback.png")

# ---- 2b. Balancing vs reinforcing totals ----
pos <- sum(SV$shapley[SV$shapley > 0]); neg <- sum(SV$shapley[SV$shapley < 0])
chk("2b", "sum of positive Shapley", pos, "shapley_values.csv"); chk("2b", "sum of negative Shapley", neg, "shapley_values.csv")
chk("2b", "net (pos + neg)", pos + neg, "shapley_values.csv")
T2 <- tibble(lab = c("Reinforcing feedbacks", "Balancing feedbacks", "Net"), v = c(pos, neg, pos + neg), type = c("up", "down", "net")) %>%
  mutate(lab = factor(lab, levels = rev(lab)))
p2b <- ggplot(T2, aes(v, lab, fill = type)) + geom_col(width = 0.62) + geom_vline(xintercept = 0, colour = INK, linewidth = 0.8) +
  geom_text(aes(x = v + sign(v) * 1.2, label = MINUS(sprintf("%s$%.1f", ifelse(v > 0, "+", "-"), abs(v))), hjust = ifelse(v > 0, 0, 1)),
            size = TXT + 1.5, fontface = "bold", colour = INK) +
  scale_fill_manual(values = c(up = RED, down = BLUE, net = GREY)) +
  scale_x_continuous(limits = c(-36, 42), breaks = seq(-30, 40, 10), labels = function(x) MINUS(ifelse(x < 0, sprintf("-$%d", -x), sprintf("$%d", x)))) +
  labs(x = "Contribution to the SCC in 2020 ($ per tCO2)", y = NULL, title = "Contribution of balancing and reinforcing feedbacks to the SCC") +
  th + theme(legend.position = "none", panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 20, colour = INK, face = "bold"))
save(p2b, "m2b_balancing_vs_reinforcing.png")

# ---- 3a / 3b. Ocean beta and gamma vs CMIP6 range ----
# C4MIP idealised experiment: CO2 rises 1%/yr from pre-industrial; beta and gamma are read at 4xCO2 (year 140),
# i.e. cumulative uptake divided by the CO2 (or warming) change over those 140 years, as in Arora et al. (2020).
A <- rd("arora2020_cmip6_4xco2.csv", IND); C <- rd("c4mip_feedbacks.csv")
ocean_fig <- function(par, title, xlab, lims, file, fig) {
  lo <- min(A[[par]]); hi <- max(A[[par]])
  chk(fig, paste("CMIP6 min", par), lo, "arora2020_cmip6_4xco2.csv"); chk(fig, paste("CMIP6 max", par), hi, "arora2020_cmip6_4xco2.csv")
  for (m in C$model) chk(fig, paste(m, par, "(position only, not labelled)"), C[[par]][C$model == m], "c4mip_feedbacks.csv")
  d <- C %>% transmute(model, value = .data[[par]])
  # when the two models are close, push the labels apart (lower value left-aligned leftwards, higher rightwards)
  close <- diff(range(d$value)) < 0.15 * diff(lims)
  d <- d %>% mutate(hj = if (close) ifelse(value == min(value), 1, 0) else 0.5,
                    lx = if (close) value + ifelse(value == min(value), -0.01, 0.01) * diff(lims) else value)
  ggplot() +
    annotate("rect", xmin = lo, xmax = hi, ymin = -0.5, ymax = 0.5, fill = BAND) +
    annotate("text", x = (lo + hi) / 2, y = 0.68, label = "CMIP6 range (11 models)", size = TXT, colour = INK2) +
    geom_point(data = d, aes(value, 0, colour = model), size = 11, shape = 18) +
    geom_text(data = d, aes(lx, -0.72, colour = model, label = model, hjust = hj), size = TXT + 0.8, fontface = "bold") +
    scale_colour_manual(values = c(SCM = ORANGE, DFAIR = BLUE)) +
    scale_x_continuous(limits = lims, labels = function(x) MINUS(format(x))) + scale_y_continuous(limits = c(-1, 1)) +
    labs(x = xlab, y = NULL, title = title) +
    th + theme(legend.position = "none", axis.text.y = element_blank(), panel.grid.major.y = element_blank())
}
save(ocean_fig("beta_ocean", "Ocean carbon-concentration feedback strength (GtC/ppm)",
               "Ocean carbon uptake per ppm CO2 increase (GtC per ppm)", c(0.6, 1.2), "m3a", "3a"), "m3a_ocean_beta.png")
save(ocean_fig("gamma_ocean", "Ocean carbon-climate feedback strength (GtC/°C)",
               "Change in ocean carbon uptake per °C of warming (GtC per °C)", c(-60, 0), "m3b", "3b"), "m3b_ocean_gamma.png")
save(ocean_fig("beta_land", "Land carbon-concentration feedback strength (GtC/ppm)",
               "Land carbon uptake per ppm CO2 increase (GtC per ppm)", c(0.2, 2.0), "m3c", "3c"), "m3c_land_beta.png")
save(ocean_fig("gamma_land", "Land carbon-climate feedback strength (GtC/\u00b0C)",
               "Change in land carbon uptake per \u00b0C of warming (GtC per \u00b0C)", c(-170, 25), "m3d", "3d"), "m3d_land_gamma.png")

# ---- 4. Permafrost carbon feedback strength across configurations ----
# Colour = carbon cycle; shade = thaw type (full colour = gradual + abrupt thaw, light = gradual thaw only).
cfg4 <- tibble(configuration = c("DICE 2023 + permafrost (gradual only)", "DICE 2023 + permafrost",
                                 "DICE-CP (SCM + permafrost, gradual only)", "DICE-CP (SCM + permafrost)"),
               cc = c("DFAIR", "DFAIR", "SCM", "SCM"),
               thaw = c("Gradual thaw only", "Gradual + abrupt thaw", "Gradual thaw only", "Gradual + abrupt thaw"))
D4 <- CF %>% inner_join(cfg4, by = "configuration") %>%
  mutate(v = PgC_per_degC_2100, y = ifelse(cc == "SCM", 0.15, -0.15),
         thaw = factor(thaw, levels = c("Gradual thaw only", "Gradual + abrupt thaw")))
for (i in seq_len(nrow(D4))) chk("4", paste(D4$cc[i], D4$thaw[i], "GtC/degC (position only)"), D4$v[i], paste("configurations.csv:", D4$configuration[i]))
p4 <- ggplot(D4) +
  annotate("rect", xmin = 3.1, xmax = 41, ymin = -0.4, ymax = 0.4, fill = BAND) +
  annotate("text", x = 22, y = 0.55, label = "AR6 assessed range (Canadell et al. 2021)", size = TXT, colour = INK2) +
  geom_point(aes(v, y, colour = cc, alpha = thaw), size = 10) +
  scale_colour_manual(values = c(DFAIR = BLUE, SCM = ORANGE)) +
  scale_alpha_manual(values = c("Gradual + abrupt thaw" = 1, "Gradual thaw only" = 0.4)) +
  scale_x_continuous(limits = c(0, 45), breaks = seq(0, 40, 10)) + scale_y_continuous(limits = c(-0.6, 0.65)) +
  labs(x = "Permafrost carbon released by 2100 per \u00b0C of warming (GtC per \u00b0C)", y = NULL,
       title = "Comparing strength of permafrost carbon feedback across model configurations") +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 8, shape = 16)),
         alpha = guide_legend(order = 2, override.aes = list(size = 8, colour = INK2))) +
  th + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(), plot.title = element_text(face = "bold", size = 22, margin = margin(b = 18)),
             legend.spacing.x = unit(2, "lines"))
save(p4, "m4_permafrost_by_configuration.png")

# ---- 5. Photosynthesis temperature response ----
# SCM photosynthesis (models/scm.py, land()): Photo = ... * (15 + T)^2 * (25 - T) / 5625, T = global warming (degC).
# The 15 degC baseline is fixed inside the formula, so warming is the only input; no other values had to be chosen.
# The factor peaks at T = 35/3 = 11.7 degC; it rises monotonically over 0-3 degC.
f <- function(T) (15 + T)^2 * (25 - T) / 5625
TM <- rd("permafrost_damage_timing.csv")
T20 <- TM$`TATM_SCM + permafrost`[TM$year == 2020]
Tpk <- CF$peak_T[CF$configuration == "DICE-CP (SCM + permafrost)"]
chk("5", "2020 warming (degC, position only)", T20, "permafrost_damage_timing.csv TATM_SCM + permafrost, 2020")
chk("5", "peak warming DICE-CP (degC, position only)", Tpk, "configurations.csv peak_T DICE-CP")
Tmax <- 35 / 3
chk("5", "warming at maximum photosynthesis (degC)", Tmax, "formula: d/dT = 0")
chk("5", "multiplier at maximum (position only)", f(Tmax), "formula")
cur <- tibble(T = seq(0, 20, 0.05), y = f(T))
mk <- tibble(T = c(T20, Tpk), y = f(c(T20, Tpk)), lab = c("2020", "Peak warming, DICE 2023 path"))
p5 <- ggplot(cur, aes(T, y)) +
  geom_hline(yintercept = 1, colour = INK2, linewidth = 0.6, linetype = "22") +
  geom_line(colour = BLUE, linewidth = 2.2) +
  geom_point(data = mk, colour = BLUE, size = 7) +
  geom_text(data = mk, aes(T + 0.45, y - 0.01, label = lab), hjust = 0, vjust = 1, size = TXT, colour = INK) +
  annotate("point", x = Tmax, y = f(Tmax), colour = INK2, size = 6, shape = 21, fill = "white", stroke = 2) +
  annotate("text", x = Tmax, y = f(Tmax) + 0.06, label = sprintf("Maximum at %.1f \u00b0C", Tmax), size = TXT, colour = INK) +
  scale_x_continuous(limits = c(0, 20), breaks = seq(0, 20, 5), labels = function(x) paste0(x, " \u00b0C"), expand = expansion(add = c(0.2, 0.4))) +
  scale_y_continuous(limits = c(0.9, 1.8), breaks = seq(1, 1.8, 0.2), labels = function(x) sprintf("\u00d7%.1f", x)) +
  labs(x = "Global warming above pre-industrial", y = "Photosynthesis multiplier", title = "Photosynthesis response to warming in the SCM") +
  th
save(p5, "m5_photosynthesis_response.png")

# ---- 6. Other land feedback response curves (equations from models/scm.py, land()) ----
# Each curve is the multiplier on the flux relative to pre-industrial; markers as in m5 (2020 and DICE-CP peak warming).
t_curve <- function(fn, col, title, ylab, ylim, ybreaks, file, fig) {
  cur <- tibble(T = seq(0, 20, 0.05), y = fn(T))
  mk <- tibble(T = c(T20, Tpk), y = fn(c(T20, Tpk)), lab = c("2020", "Peak warming, DICE 2023 path"))
  for (i in 1:2) chk(fig, paste("multiplier at", mk$lab[i], "(position only)"), mk$y[i], "formula")
  ggplot(cur, aes(T, y)) +
    geom_hline(yintercept = 1, colour = INK2, linewidth = 0.6, linetype = "22") +
    geom_line(colour = col, linewidth = 2.2) +
    geom_point(data = mk, colour = col, size = 7) +
    geom_text(data = mk, aes(T + c(0, 0.5), y + c(0.05, -0.02) * diff(ylim), label = lab), hjust = c(0.5, 0), vjust = c(0, 1), size = TXT, colour = INK) +
    scale_x_continuous(limits = c(0, 20), breaks = seq(0, 20, 5), labels = function(x) paste0(x, " \u00b0C"), expand = expansion(add = c(0.2, 0.4))) +
    scale_y_continuous(limits = ylim, breaks = ybreaks, labels = function(x) sprintf("\u00d7%.1f", x)) +
    labs(x = "Global warming above pre-industrial", y = ylab, title = title) + th
}
# Plant respiration: Arrhenius, Ea = 54830 J/mol, reference 288 K (15 degC) plus warming.
f_plant <- function(T) exp(-54830 / (8.314 * (288 + T))) / exp(-54830 / (8.314 * 288))
# Soil respiration: Lenton's form 2.7^(-308.56 / (288 + T - 227.13)), relative to T = 0.
f_soil <- function(T) exp(log(2.7) * (-308.56 / (288 + T - 227.13))) / exp(log(2.7) * (-308.56 / (288 - 227.13)))
save(t_curve(f_plant, RED, "Plant respiration response to warming in the SCM", "Plant respiration multiplier",
             c(0.9, 4.6), seq(1, 4.5, 0.5), "m6a", "6a"), "m6a_plant_respiration_response.png")
save(t_curve(f_soil, RED, "Soil respiration response to warming in the SCM", "Soil respiration multiplier",
             c(0.9, 3.7), seq(1, 3.5, 0.5), "m6b", "6b"), "m6b_soil_respiration_response.png")

# CO2 fertilisation: Michaelis-Menten (ppm - 29) / (K_M + ppm - 29), K_M = 145, relative to pre-industrial 280 ppm.
# 2020 and peak CO2 come from one DICE-CP run on the DICE 2023 default controls (meeting_curves.py -> meeting/dicecp_path.csv).
f_fert <- function(c) ((c - 29) / (145 + c - 29)) / ((280 - 29) / (145 + 280 - 29))
PATH <- rd("dicecp_path.csv", FIG)
C20 <- PATH$CO2ppm[PATH$year == 2020]; Cpk <- max(PATH$CO2ppm); Ypk <- PATH$year[which.max(PATH$CO2ppm)]
chk("6c", "2020 CO2 (ppm, position only)", C20, "meeting/dicecp_path.csv (DICE-CP run)")
chk("6c", "peak CO2 (ppm, position only)", Cpk, paste("meeting/dicecp_path.csv, year", Ypk))
chk("6c", "multiplier at 2020 / peak CO2 (position only)", f_fert(C20), "formula")
sat <- 1 / ((280 - 29) / (145 + 280 - 29))
chk("6c", "saturation limit", sat, "formula, CO2 -> infinity")
mkC <- function(fn) tibble(c = c(C20, Cpk), y = fn(c(C20, Cpk)), lab = c("2020", "Peak CO2, DICE 2023 path"))
c_labels <- function(mk, span) geom_text(data = mk, aes(c + c(0, 15), y + c(0.05, -0.02) * span, label = lab),
                                         hjust = c(0.5, 0), vjust = c(0, 1), size = TXT, colour = INK)
curC <- tibble(c = seq(280, 1200, 2), y = f_fert(c))
p6c <- ggplot(curC, aes(c, y)) +
  geom_hline(yintercept = 1, colour = INK2, linewidth = 0.6, linetype = "22") +
  geom_hline(yintercept = sat, colour = INK2, linewidth = 0.6, linetype = "22") +
  annotate("text", x = 1200, y = sat + 0.02, label = "Saturation limit", hjust = 1, vjust = 0, size = TXT, colour = INK) +
  geom_line(colour = BLUE, linewidth = 2.2) +
  geom_point(data = mkC(f_fert), colour = BLUE, size = 7) + c_labels(mkC(f_fert), 0.7) +
  scale_x_continuous(limits = c(280, 1200), breaks = seq(300, 1200, 150)) +
  scale_y_continuous(limits = c(0.95, 1.65), breaks = seq(1, 1.6, 0.1), labels = function(x) sprintf("\u00d7%.1f", x)) +
  labs(x = "Atmospheric CO2 (ppm)", y = "Photosynthesis multiplier", title = "Photosynthesis response to CO2 in the SCM") + th
save(p6c, "m6c_co2_fertilisation_response.png")

# ---- 6d. Ocean buffer saturation (meeting_curves.py: SCM carbonate chemistry, surface boxes at equilibrium) ----
OB <- rd("curve_ocean_buffer.csv", FIG)
f_ob <- function(c) approx(OB$CO2ppm, OB$multiplier, c)$y
chk("6d", "uptake capacity at 2020 CO2 (position only)", f_ob(C20), "meeting/curve_ocean_buffer.csv")
chk("6d", "uptake capacity at peak CO2 (position only)", f_ob(Cpk), "meeting/curve_ocean_buffer.csv")
p6d <- ggplot(OB, aes(CO2ppm, multiplier)) +
  geom_hline(yintercept = 1, colour = INK2, linewidth = 0.6, linetype = "22") +
  annotate("text", x = 1200, y = 1.02, label = "Without buffer saturation", hjust = 1, vjust = 0, size = TXT, colour = INK) +
  geom_line(colour = RED, linewidth = 2.2) +
  geom_point(data = mkC(f_ob), aes(c, y), colour = RED, size = 7) +
  geom_text(data = mkC(f_ob), aes(c + 15, y + 0.03, label = lab), hjust = 0, vjust = 0, size = TXT, colour = INK) +
  scale_x_continuous(limits = c(280, 1200), breaks = seq(300, 1200, 150)) +
  scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.2), labels = function(x) sprintf("\u00d7%.1f", x)) +
  labs(x = "Atmospheric CO2 (ppm)", y = "Ocean uptake per ppm, relative to pre-industrial",
       title = "Ocean buffer saturation in the SCM") + th
save(p6d, "m6d_ocean_buffer_response.png")

# ---- 6e. Ocean warming: surface-ocean carbon at equilibrium with 2020 CO2, as the surface warms ----
OW <- rd("curve_ocean_warming.csv", FIG)
f_ow <- function(T) approx(OW$dT, OW$change_GtC, T)$y
chk("6e", "surface carbon change at 2020 warming (GtC, position only)", f_ow(T20), "meeting/curve_ocean_warming.csv")
chk("6e", "surface carbon change at peak warming (GtC, position only)", f_ow(Tpk), "meeting/curve_ocean_warming.csv")
mkT <- tibble(T = c(T20, Tpk), y = f_ow(c(T20, Tpk)), lab = c("2020", "Peak warming, DICE 2023 path"))
p6e <- ggplot(OW, aes(dT, change_GtC)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.6, linetype = "22") +
  geom_line(colour = RED, linewidth = 2.2) +
  geom_point(data = mkT, aes(T, y), colour = RED, size = 7) +
  geom_text(data = mkT, aes(T + 0.15, y + 0.8, label = lab), hjust = 0, vjust = 0, size = TXT, colour = INK) +
  scale_x_continuous(limits = c(0, 10), breaks = seq(0, 10, 2), labels = function(x) paste0(x, " \u00b0C"), expand = expansion(add = c(0.1, 0.2))) +
  scale_y_continuous(limits = c(-36, 2), breaks = seq(-35, 0, 5), labels = function(x) MINUS(format(x))) +
  labs(x = "Global warming above pre-industrial (applied to the ocean surface)", y = "Change in surface-ocean carbon (GtC)",
       title = "Ocean warming response in the SCM") + th
save(p6e, "m6e_ocean_warming_response.png")

CK <- bind_rows(CHECK) %>% mutate(value = signif(value, 5))
write_csv(CK, file.path(FIG, "numbers_checked.csv"))
print(as.data.frame(CK), right = FALSE)

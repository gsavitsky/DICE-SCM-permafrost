# Paper 2 figures (run from this folder: Rscript make_paper2_figures.R) -> PNGs in figures/results 12.16/
# Style follows make_figures.R; no titles, subtitles or captions. Carbon in GtC.
# Configuration names: DICE + DFAIR, DICE + DFAIR + permafrost, DICE + SCM, DICE + SCM + permafrost; bare SCM / DFAIR
# for the carbon-cycle-only experiments (C4MIP, SSPs). Each configuration has one colour in every figure (CONFCOL).
# lambda (λ) = CO2-fertilization scale (cfg['fert_scale'] / column `s` in the CSVs).
# Reads data/outputs/*.csv and data/inputs/arora2020_cmip6_4xco2.csv, fert_literature.csv. No model code is run here.
suppressPackageStartupMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
OUTD <- "../data/outputs"; IND <- "../data/inputs"; FIG <- "results 12.16"
dir.create(FIG, showWarnings = FALSE)
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e1"; GREY <- "#8a8984"; BAND <- "#ecebe6"
# one colour per configuration (checked for colour-vision-deficiency separation, OKLab ΔE >= 16 for every pair)
CONFCOL <- c("DICE + DFAIR" = "#7fb2ea", "DICE + DFAIR + permafrost" = "#1c4f9c",
             "DICE + SCM" = "#f4a37a", "DICE + SCM + permafrost" = "#b3400f")
C_DFAIR <- CONFCOL[["DICE + DFAIR"]]; C_DFAIR_P <- CONFCOL[["DICE + DFAIR + permafrost"]]
C_SCM <- CONFCOL[["DICE + SCM"]];     C_SCM_P <- CONFCOL[["DICE + SCM + permafrost"]]
th <- theme_minimal(base_size = 16) +
  theme(text = element_text(colour = INK), axis.text = element_text(colour = INK2), panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = 0.4), strip.text = element_text(face = "bold", size = 14),
        legend.position = "bottom", plot.margin = margin(10, 18, 8, 10),
        plot.background = element_rect(fill = "white", colour = NA))
save <- function(p, f, w = 10, h = 5.625) ggsave(file.path(FIG, f), p, width = w, height = h, dpi = 300, bg = "white")
rd <- function(f, dir = OUTD) read_csv(file.path(dir, f), show_col_types = FALSE)
MINUS <- function(s) gsub("-", "−", s)
dollars <- function(x) MINUS(ifelse(x < 0, sprintf("-$%g", -x), sprintf("$%g", x)))
lam <- function(s) sprintf("λ = %s", ifelse(abs(s - 1) < 1e-9, "1", sprintf("%.2f", s)))
tint <- function(col, f) {                                       # mix a colour with white (f = 0: unchanged, 1: white)
  m <- grDevices::col2rgb(col) / 255; grDevices::rgb(t(m + (1 - m) * f))
}
num <- function(v) MINUS(ifelse(abs(v) < 10, sprintf("%.2f", v), sprintf("%.0f", v)))

# ============ C4MIP inputs (figures 1 and S1) ============
A6 <- rd("arora2020_cmip6_4xco2.csv", IND) %>% mutate(beta_total = beta_land + beta_ocean, gamma_total = gamma_land + gamma_ocean)
C4 <- rd("c4mip_feedbacks.csv")
# SCM at λ = 1, 0.63, 0.30 with λ applied ONLY above 2020 CO2 (same anchoring as the DICE runs);
# data/outputs/c4mip_fert_anchor2020.csv from experiments/run_c4mip_anchor2020.py
CA20 <- rd("c4mip_fert_anchor2020.csv")
TG <- CA20 %>% filter(sapply(fert_scale, function(v) any(abs(v - c(1, 0.63, 0.30)) < 1e-6))) %>% arrange(desc(fert_scale)) %>%
  rename(s = fert_scale)
stopifnot(abs(TG$beta_land[1] - C4$beta_land[C4$model == "SCM"]) < 1e-9)   # λ = 1 row = standard SCM
band <- function(pars, labs) tibble(par = factor(labs, levels = labs),
                                    lo = sapply(pars, function(p) min(A6[[p]])), hi = sapply(pars, function(p) max(A6[[p]])),
                                    mn = sapply(pars, function(p) mean(A6[[p]])))
dotstrip <- function(d, b, cols) {                              # points (outlined diamonds) on the CMIP6 min-max band
  ggplot(d, aes(value, row)) +
    geom_rect(data = b, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = BAND) +
    geom_vline(data = b, aes(xintercept = mn), colour = INK2, linewidth = 0.6, linetype = "22") +
    geom_point(aes(fill = row), shape = 23, size = 5, colour = INK2, stroke = 0.6) +
    geom_text(aes(label = num(value)), vjust = -1.2, size = 4, colour = INK) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_continuous(labels = function(x) MINUS(format(x, trim = TRUE)), expand = expansion(mult = 0.08)) +
    labs(x = NULL, y = NULL) +
    th + theme(axis.text.y = element_text(size = 13, colour = INK), panel.grid.major = element_blank())
}

# ============ 1. Total beta and gamma: SCM at λ = 1, 0.63, 0.30 and DFAIR vs CMIP6 (shaded = min-max, dashed = mean) ============
P1 <- c(beta_total = "(a) Total β, land + ocean (GtC/ppm)", gamma_total = "(b) Total γ, land + ocean (GtC/°C)")
rows1 <- c(paste("SCM,", lam(TG$s)), "DFAIR")
D1 <- bind_rows(TG %>% transmute(row = paste("SCM,", lam(s)), beta_total, gamma_total),
                C4 %>% filter(model == "DFAIR") %>% transmute(row = "DFAIR", beta_total, gamma_total)) %>%
  pivot_longer(-row, names_to = "par") %>%
  mutate(par = factor(P1[par], levels = P1), row = factor(row, levels = rev(rows1)))
p <- dotstrip(D1, band(names(P1), P1), setNames(c(rep(C_SCM, 3), C_DFAIR), rows1)) +
  facet_wrap(~par, scales = "free_x") + theme(panel.spacing = unit(2, "lines"))
save(p, "total_feedback_CMIP.png", h = 4.6)

# ============ S1. SCM only: land and ocean beta and gamma (only land β shown by λ; land γ and ocean values at λ = 1, row "SCM") ============
PS <- c(beta_land = "(a) Land β (GtC/ppm)", beta_ocean = "(b) Ocean β (GtC/ppm)", gamma_land = "(c) Land γ (GtC/°C)", gamma_ocean = "(d) Ocean γ (GtC/°C)")
DS <- bind_rows(TG %>% transmute(row = paste("SCM,", lam(s)), beta_land) %>% pivot_longer(-row, names_to = "par"),
                TG %>% slice(1) %>% transmute(row = "SCM", beta_ocean, gamma_land, gamma_ocean) %>% pivot_longer(-row, names_to = "par")) %>%
  mutate(par = factor(PS[par], levels = PS), row = factor(row, levels = rev(c(rows1[1:3], "SCM"))))
p <- dotstrip(DS, band(names(PS), PS), setNames(rep(C_SCM, 4), c(rows1[1:3], "SCM"))) +
  facet_wrap(~par, scales = "free", nrow = 2) + scale_y_discrete(expand = expansion(add = 0.8)) +
  theme(axis.text.y = element_text(size = 12.5, colour = INK), panel.spacing = unit(1.6, "lines"))
save(p, "land_ocean_feedbacks_CMIP.png", h = 6.2)

# ============ 3. Permafrost carbon per °C vs AR6 (Canadell et al. 2021: 18 [3.1-41] GtC/°C) ============
# Permafrost carbon added to the atmosphere 2020-2100 (flux above its 2020 value, i.e. the 2020 anchor) per °C of
# warming in 2100. The CSVs store the release before the anchor; the anchor subtracts F2020 every year:
# model.perma_flux_2020(dict(m=1.0, abrupt='smooth')) = 0.81278 GtC/yr (m = 1, same for SCM and DFAIR).
F2020 <- 0.8127833
rows3 <- c("AR6 (Canadell et al. 2021)", "DICE + SCM + permafrost", "DICE + DFAIR + permafrost")
D3 <- bind_rows(tibble(conf = rows3[1], value = 18, lo = 3.1, hi = 41),
                rd("permafrost_magnitude.csv") %>% filter(m == 1) %>%
                  transmute(conf = ifelse(carbon == "SCM", rows3[2], rows3[3]), value = (release_2100_GtC - 80 * F2020) / T2100)) %>%
  mutate(conf = factor(conf, levels = rev(rows3)))
p <- ggplot(D3, aes(value, conf, colour = conf, shape = conf)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 1, na.rm = TRUE) +
  geom_point(size = 4.8) +
  geom_text(aes(label = sprintf("%.0f", value)), vjust = -1.1, size = 4, colour = INK) +
  scale_colour_manual(values = setNames(c(INK, C_SCM_P, C_DFAIR_P), rows3), guide = "none") +
  scale_shape_manual(values = setNames(c(15, 16, 16), rows3), guide = "none") +
  scale_x_continuous(limits = c(0, 45), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Permafrost carbon added to the atmosphere by 2100 (GtC per °C of warming)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 13.5, colour = INK), panel.grid.major.y = element_blank())
save(p, "permafrost_emission_AR6.png", w = 11, h = 3.8)

# ============ B and J. Shapley contributions at λ = 1, 0.63, 0.30 (bars in the configuration's colour, lighter = weaker λ) ============
# Labels rounded to one decimal (displayed bars may not sum exactly to the displayed net).
lvB <- c("λ = 1 (standard)", "λ = 0.63", "λ = 0.30")
nmP <- c(ocean = "Ocean buffer saturation", oceanT = "Ocean warming", fert = "CO₂ fertilization",
         photoT = "Photosynthesis warming response", vegT = "Plant respiration", soilT = "Soil respiration",
         perma = "Permafrost", net = "Net: all feedbacks")
shap_bars <- function(file, col) {
  Z <- rd(file) %>% filter(metric == "SCC2020", target_reduction_pct %in% c(0, 37, 70))
  Z <- bind_rows(Z %>% select(target_reduction_pct, process, shapley),
                 Z %>% distinct(target_reduction_pct, all_on, all_off) %>% transmute(target_reduction_pct, process = "net", shapley = all_on - all_off))
  ord <- Z %>% filter(target_reduction_pct == 0, process != "net") %>% arrange(shapley) %>% pull(process)
  Z <- Z %>% mutate(lab = factor(nmP[process], levels = nmP[c("net", ord)]),
                    grp = factor(lvB[match(target_reduction_pct, c(0, 37, 70))], levels = rev(lvB)))
  ggplot(Z, aes(shapley, lab, fill = grp)) +
    geom_col(position = position_dodge(width = 0.82), width = 0.78, colour = col, linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = INK, linewidth = 0.8) +
    geom_text(aes(x = shapley + sign(shapley) * 0.4, label = MINUS(sprintf("%+.1f", shapley)), hjust = ifelse(shapley >= 0, 0, 1)),
              position = position_dodge(width = 0.82), size = 3.6, colour = INK) +
    scale_fill_manual(values = setNames(c(col, tint(col, 0.45), tint(col, 0.75)), lvB), breaks = lvB, name = NULL) +
    scale_x_continuous(expand = expansion(mult = 0.12), labels = dollars) +
    labs(x = "Contribution to the SCC in 2020 ($ per tCO₂)", y = NULL) +
    th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 13, colour = INK))
}
save(shap_bars("fert_sweep_shapley_full.csv", C_SCM_P), "shapley+permafrost.png", h = 6.6)
save(shap_bars("fert_sweep_shapley_dicec.csv", C_SCM), "shapley_noperma.png", h = 6.6)

# ============ A. (a) literature λ estimates, (b) SCC2020 vs λ (shared x-axis; x = 100 (1 - λ), labelled λ) ============
# λ scales the whole CO2-fertilization increment above 2020 CO2. Measured from 2020 onward, the land response to CO2 is
# λ x standard, so a literature reduction r (a ratio of normalized CO2 sensitivities) maps to λ = 1 - r.
# The pre-2020 state is untouched; nothing is applied before 2020.
RMAX <- 100
XR <- c(-6, 86)
xsc <- scale_x_continuous(breaks = seq(0, 80, 10), labels = function(x) sprintf("%.1f", 1 - x / 100))
LIT <- read_csv(file.path(IND, "fert_literature.csv"), comment = "#", show_col_types = FALSE) %>%
  mutate(source_label = sub("Fleischer et al\\. 2022", "Fleischer & Terrer 2022", source_label),
         src = factor(source_label, levels = unique(source_label)), y = 4 - as.integer(src),
         glob = grepl("global", scope), nut = sub(" vs carbon-only", "", comparison),
         lam = 1 - reduction_pct / RMAX, reach = lam >= 0, x = ifelse(reach, 100 * (1 - lam), 100))
rowsL <- LIT %>% group_by(src, scope, y, glob) %>% summarise(lo = min(x), hi = max(x), open = any(!reach), .groups = "drop")
LM <- 200                                                      # left margin for the literature row labels (pt)
pTop <- ggplot() +
  geom_segment(data = rowsL %>% filter(hi > lo, !open), aes(x = lo, xend = hi, y = y, yend = y), colour = GREY, linewidth = 1.2) +
  geom_segment(data = rowsL %>% filter(open), aes(x = lo, xend = 106, y = y, yend = y), colour = GREY, linewidth = 1.2,
               arrow = arrow(length = unit(0.12, "inches"), type = "closed")) +
  geom_point(data = LIT %>% filter(reach), aes(x, y, shape = glob, size = glob), colour = INK) +
  geom_text(data = LIT, aes(x, y + ifelse(glob, 0.44, 0.38),
                            label = ifelse(reach, sprintf("%s: λ ≈ %.2f", nut, lam), sprintf("%s: below λ = 0", nut))),
            size = 3.4, fontface = "bold", colour = INK) +
  geom_text(data = rowsL, aes(x = -9, y = y + 0.12, label = src), hjust = 1, size = 3.6, fontface = "bold", colour = INK) +
  geom_text(data = rowsL, aes(x = -9, y = y - 0.26, label = scope), hjust = 1, size = 3.2, colour = INK2) +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
  scale_size_manual(values = c(`TRUE` = 6, `FALSE` = 4), guide = "none") +
  xsc + scale_y_continuous(breaks = NULL) +
  coord_cartesian(xlim = XR, ylim = c(0.55, 3.75), expand = FALSE, clip = "off") +
  labs(x = NULL, y = NULL) +
  th + theme(axis.text.x = element_blank(), panel.grid.major = element_blank(), plot.margin = margin(14, 18, 2, LM))
Rn <- rd("fert_sweep.csv")
refn <- Rn$SCC2020[Rn$configuration == "DICE 2023"]; refp <- Rn$SCC2020[Rn$configuration == "DICE 2023 + permafrost"]
An <- Rn %>% filter(configuration %in% c("DICE-C", "DICE-CP")) %>%
  mutate(red = 100 * (1 - s), configuration = factor(recode(configuration, "DICE-C" = "DICE + SCM", "DICE-CP" = "DICE + SCM + permafrost"),
                                levels = c("DICE + SCM", "DICE + SCM + permafrost")))
endsn <- An %>% group_by(configuration) %>% filter(red == min(red) | red == max(red)) %>% ungroup()
ylo <- floor(min(An$SCC2020, refn, refp) / 5) * 5 - 1; yhi <- ceiling(max(An$SCC2020, refn, refp) / 5) * 5 + 1
pBot <- ggplot() +
  geom_hline(yintercept = refn, colour = C_DFAIR, linewidth = 1, linetype = "22") +
  geom_hline(yintercept = refp, colour = C_DFAIR_P, linewidth = 1, linetype = "22") +
  annotate("text", x = 85, y = refn, label = sprintf("DICE + DFAIR  $%.1f", refn), hjust = 1, vjust = 1.6, size = 4.2, colour = INK2, fontface = "bold") +
  annotate("text", x = 85, y = refp, label = sprintf("DICE + DFAIR + permafrost  $%.1f", refp), hjust = 1, vjust = -0.6, size = 4.2, colour = INK2, fontface = "bold") +
  geom_line(data = An, aes(red, SCC2020, colour = configuration), linewidth = 1.5) +
  geom_point(data = An, aes(red, SCC2020, colour = configuration), size = 3.6) +
  geom_text(data = endsn, aes(red, SCC2020, label = sprintf("$%.1f", SCC2020), hjust = ifelse(red < 35, 0.3, -0.3),
                              vjust = ifelse(red < 35, -1.0, 0.5)), size = 4.2, fontface = "bold", colour = INK) +
  scale_colour_manual(values = CONFCOL[c("DICE + SCM", "DICE + SCM + permafrost")], name = NULL) +
  xsc + scale_y_continuous(labels = dollars) +
  coord_cartesian(xlim = XR, ylim = c(ylo, yhi), expand = FALSE, clip = "off") +
  labs(x = "λ   (CO₂ fertilization strength = λ × native SCM response)", y = "SCC in 2020 ($ per tCO₂)") +
  guides(colour = guide_legend(override.aes = list(linewidth = 2, size = 4.5))) +
  th + theme(panel.grid.major.x = element_blank(), plot.margin = margin(2, 18, 8, 10))
pA <- pTop / pBot + plot_layout(heights = c(0.32, 0.68)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(plot.tag = element_text(face = "bold", size = 15))
save(pA, "SCC_fertsweep.png", w = 11, h = 7)

# ============ 6. Trajectories of the four configurations, λ = 1, controls fixed at the DICE 2023 optimum ============
# data/outputs/config_trajectories.csv from experiments/run_trajectories.py
TR <- rd("config_trajectories.csv") %>% mutate(configuration = factor(configuration, levels = names(CONFCOL))) %>%
  pivot_longer(c(TATM, CO2ppm), names_to = "var") %>%
  mutate(var = factor(var, levels = c("TATM", "CO2ppm"),
                      labels = c("(a) Warming (°C above pre-industrial)", "(b) Atmospheric CO₂ (ppm)")))
p <- ggplot(TR, aes(year, value, colour = configuration, linetype = configuration)) + geom_line(linewidth = 1.1) +
  facet_wrap(~var, scales = "free_y") +
  scale_colour_manual(values = CONFCOL, name = NULL) +
  scale_linetype_manual(values = c("DICE + DFAIR" = "22", "DICE + DFAIR + permafrost" = "solid",
                                   "DICE + SCM" = "22", "DICE + SCM + permafrost" = "solid"), name = NULL) +
  scale_x_continuous(breaks = seq(2025, 2200, 25)) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  labs(x = NULL, y = NULL) +
  th + theme(panel.spacing = unit(2, "lines"))
save(p, "temp_co2_trajectories.png", h = 5)

# ============ 6b. Warming and CO2 across the CO2-fertilization sweep: DICE + SCM (top) and DICE + SCM + permafrost (bottom) ============
# λ applied only above 2020 CO2; permafrost 2020-anchored; controls fixed at the DICE 2023 optimum.
# data/outputs/config_trajectories_lambda.csv from experiments/run_trajectories_lambda.py. λ = 1 = config colour; lower λ = lighter.
TL <- rd("config_trajectories_lambda.csv") %>% mutate(lam = sprintf("%.2f", fert_scale), lam = ifelse(lam == "1.00", "1", lam))
LAMS <- TL %>% distinct(fert_scale, lam) %>% arrange(desc(fert_scale)) %>% pull(lam)
lamshade <- function(col) setNames(sapply(seq(0, 0.55, length.out = length(LAMS)), function(f) tint(col, f)), LAMS)
YL <- list(TATM = range(TL$TATM), CO2ppm = range(TL$CO2ppm))           # same y-range in both rows of each column
YT <- c(TATM = "Warming (°C above pre-industrial)", CO2ppm = "Atmospheric CO₂ (ppm)")
lampanel <- function(cfg, col, v, tag) {
  d <- TL %>% filter(configuration == cfg) %>% mutate(value = .data[[v]], lam = factor(lam, levels = rev(LAMS)))   # λ = 1 drawn last
  ggplot(d, aes(year, value, colour = lam, group = lam)) +
    geom_line(aes(linewidth = lam == "1")) +
    scale_colour_manual(values = lamshade(col), breaks = LAMS, labels = paste("λ =", LAMS), name = cfg) +
    scale_linewidth_manual(values = c(`TRUE` = 1.6, `FALSE` = 1.0), guide = "none") +
    scale_x_continuous(breaks = seq(2050, 2200, 50)) +
    coord_cartesian(ylim = YL[[v]]) +
    guides(colour = guide_legend(override.aes = list(linewidth = 2))) +
    labs(x = NULL, y = YT[[v]], title = tag) +
    th + theme(legend.position = "right", legend.title = element_text(face = "bold", size = 13, colour = INK),
               plot.title = element_text(face = "bold", size = 14, hjust = 0), axis.title.y = element_text(size = 14))
}
p <- (lampanel("DICE + SCM", C_SCM, "TATM", "(a) DICE + SCM") + lampanel("DICE + SCM", C_SCM, "CO2ppm", "(b) DICE + SCM") +
      lampanel("DICE + SCM + permafrost", C_SCM_P, "TATM", "(c) DICE + SCM + permafrost") +
      lampanel("DICE + SCM + permafrost", C_SCM_P, "CO2ppm", "(d) DICE + SCM + permafrost")) +
  plot_layout(ncol = 2, guides = "collect")
save(p, "temp_co2_lambda.png", h = 8.4)

# ============ 7. SSP warming, 2081-2100 mean, vs AR6 (Lee et al. 2021, Table 4.5: best estimate, very likely range) ============
ar6 <- tibble(scen = c("SSP1-1.9", "SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5"), best = c(1.4, 1.8, 2.7, 3.6, 4.4),
              lo = c(1.0, 1.3, 2.1, 2.8, 3.3), hi = c(1.8, 2.4, 3.5, 4.6, 5.7), who = "AR6 assessed")
lv7 <- c("AR6 assessed", "DFAIR", "DFAIR + permafrost", "SCM", "SCM + permafrost")
W <- bind_rows(ar6, rd("ssp_emissions_driven.csv") %>% filter(model %in% lv7[-1]) %>%
                 transmute(scen = recode(scenario, ssp119 = "SSP1-1.9", ssp126 = "SSP1-2.6", ssp245 = "SSP2-4.5",
                                         ssp370 = "SSP3-7.0", ssp585 = "SSP5-8.5"), best = T2081_2100, who = model)) %>%
  mutate(who = factor(who, levels = lv7))
p <- ggplot(W, aes(scen, best, colour = who, shape = who)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12, linewidth = 0.9, position = position_dodge(0.7), na.rm = TRUE) +
  geom_point(size = 3.6, position = position_dodge(0.7)) +
  scale_colour_manual(values = setNames(c(INK, C_DFAIR, C_DFAIR_P, C_SCM, C_SCM_P), lv7), name = NULL) +
  scale_shape_manual(values = setNames(c(15, 16, 16, 17, 17), lv7), name = NULL) +
  labs(x = NULL, y = "Warming, 2081–2100 mean (°C)") +
  th + theme(panel.grid.major.x = element_blank())
save(p, "warming_SSP.png", h = 5.4)

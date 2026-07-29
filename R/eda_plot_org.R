# ============================================================
# Debug: 2-comp oral model with WT effect on CL
# ============================================================

library(nlmixr2)
library(rxode2)
library(dplyr)
library(readr)
library(tibble)
library(ggplot2)

rxode2::setRxThreads(1L)

# ------------------------------------------------------------
# 1. Data loading
# ------------------------------------------------------------
setwd("C:/Users/takeu/OneDrive/Github/poppk_demo/data/derived")
dat <- read_csv(
  "analysis_dataset.csv",
  na = c(".", "NA", ""),
  show_col_types = FALSE
)

dim(dat)
names(dat)
glimpse(dat)

n_distinct(dat$ID)  # 被験者数
nrow(dat)           # 全レコード数

dat %>%
  summarise(
    n_subjects    = n_distinct(ID),
    n_records     = n(),
    n_dose        = sum(EVID == 1),
    n_observations = sum(EVID == 0 & MDV == 0),
    n_blq         = sum(BLQ == 1, na.rm = TRUE)
  )


dat %>%
  distinct(ID, WT, eGFR) %>%
  summarise(
    across(
      c(WT, eGFR),
      list(
        min = ~min(.x, na.rm = TRUE),
        q1 = ~quantile(.x, 0.25, na.rm = TRUE),
        median = ~median(.x, na.rm = TRUE),
        mean = ~mean(.x, na.rm = TRUE),
        q3 = ~quantile(.x, 0.75, na.rm = TRUE),
        max = ~max(.x, na.rm = TRUE)
      )
    )
  )

stopifnot(
  all(c("ID", "TIME", "AMT", "EVID", "CMT", "DV", "MDV") %in% names(dat)),
  !anyNA(dat$ID),
  !anyNA(dat$TIME),
  all(dat$TIME >= 0),
  all(dat$AMT[dat$EVID == 1] > 0)
)

# 観測レコードなのにDVが欠測していないか
dat %>%
  filter(EVID == 0, MDV == 0, is.na(DV))

# ID内で時刻順に並べる
dat_nlmixr <- dat %>%
  arrange(ID, TIME, desc(EVID)) %>%
  as.data.frame()

obs <- dat %>%
  filter(EVID == 0, MDV == 0, !is.na(DV))

ggplot(obs, aes(TIME, DV, group = ID, colour = FOOD)) +
  geom_line(alpha = 0.15) +
  geom_point(alpha = 0.5) +
  facet_wrap(~ DOSE, scales = "free_y") +
  labs(
    x = "Time (h)",
    y = "Concentration (mg/L)",
    colour = "Food"
  ) +
  theme_bw()


model_2c_iiv_cl_vc_ka <- function() {
  ini({
    lka <- log(1.0)
    lcl <- log(7.0)
    lvc <- log(30)
    lq <- log(10)
    lvp <- log(70)
    
    eta.ka ~ 0.20
    eta.cl ~ 0.10
    eta.vc ~ 0.08
    
    add.sd <- c(1e-5, 0.02, 0.5)
    prop.sd <- c(1e-4, 0.20, 1)
  })
  model({
    ka <- exp(lka + eta.ka)
    cl <- exp(lcl + eta.cl)
    vc <- exp(lvc + eta.vc)
    q <- exp(lq)
    vp <- exp(lvp)
    
    linCmt() ~ add(add.sd) + prop(prop.sd)
  })
}

table_settings <- tableControl(
  cwres = TRUE,
  npde = FALSE,
  eta = TRUE,
  state = TRUE,
  covariates = TRUE,
  addDosing = FALSE
)


start_time <- Sys.time()

fit_2c_debug <- nlmixr2(
  model_2c_iiv_cl_vc_ka,
  dat,
  est = "focei",
  control = foceiControl(
    interaction = TRUE,
    print = 5,
    calcTables = TRUE,
    covMethod = "r,s"
  ),
  table = table_settings
)

Sys.time() - start_time

print(fit_2c_debug)

fit_2c_debug$parFixedDf
fit_2c_debug$omega
fit_2c_debug$shrink
fit_2c_debug$runInfo


library(xpose.nlmixr2)
library(xpose)

xpdb <- xpose_data_nlmixr(fit_2c_debug)
xpdb <- update_themes(
  xpdb     = xpdb,
  gg_theme = theme_bw2(),
  xp_theme = theme_xp_xpose4()
)

library(patchwork)

p1 <- dv_vs_pred(
  xpdb,
  type  = "ps",
  guide = TRUE,
  title = "DV vs PRED"
)

p2 <- dv_vs_ipred(
  xpdb,
  type  = "ps",
  guide = TRUE,
  title = "DV vs IPRED"
)

p3 <- res_vs_pred(
  xpdb,
  res   = "CWRES",
  type  = "ps",
  guide = TRUE,
  title = "CWRES vs PRED"
)

p4 <- res_vs_idv(
  xpdb,
  res   = "CWRES",
  type  = "ps",
  guide = TRUE,
  title = "CWRES vs TIME"
)

gof_panel <- (p1 | p2) / (p3 | p4)

gof_panel

p1_log <- dv_vs_pred(
  xpdb,
  type = "ps",
  log  = "xy",
  title = "DV vs PRED: log-log"
)

p2_log <- dv_vs_ipred(
  xpdb,
  type = "ps",
  log  = "xy",
  title = "DV vs IPRED: log-log"
)

ind_plots(
  xpdb,
  ncol = 4,
  nrow = 4,
  page = 1
)

eta_distrib(
  xpdb,
  type = "hdr"
)

eta_qq(xpdb)

library(dplyr)
library(tidyr)
library(ggplot2)

plot_eta_vs_cov <- function(
    fit,
    covariate,
    etas,
    categorical = FALSE,
    ncol = 2
) {
  dat <- as.data.frame(fit) |>
    distinct(ID, .keep_all = TRUE) |>
    select(ID, all_of(covariate), all_of(etas)) |>
    filter(
      !is.na(.data[[covariate]]),
      !.data[[covariate]] %in% c(-99, "-99")
    ) |>
    pivot_longer(
      cols      = all_of(etas),
      names_to  = "ETA",
      values_to = "eta_value"
    )
  
  if (categorical) {
    dat[[covariate]] <- factor(dat[[covariate]])
    
    ggplot(
      dat,
      aes(x = .data[[covariate]], y = eta_value)
    ) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.15, alpha = 0.5) +
      geom_hline(yintercept = 0, linetype = 2) +
      facet_wrap(~ ETA, ncol = ncol, scales = "free_y")
  } else {
    ggplot(
      dat,
      aes(x = .data[[covariate]], y = eta_value)
    ) +
      geom_point(alpha = 0.6) +
      geom_smooth(method = "loess", se = TRUE) +
      geom_hline(yintercept = 0, linetype = 2) +
      facet_wrap(~ ETA, ncol = ncol, scales = "free_y")
  }
}

plot_eta_vs_cov(
  fit         = fit_2c_debug,
  covariate   = "WT",
  etas        = c("eta.CL", "eta.VC", "eta.KA"),
  categorical = FALSE
)

manual_bins <- c(
  0,
  0.5,
  1,
  2,
  4,
  8,
  12,
  24,
  48
)


p_vpc <- nlmixr2plot::vpcPlot(
  fit = fit_2c_debug,
  n = 200,
  # bins = "jenks",
  show = list(
    obs_dv = TRUE
  ),
  bins = manual_bins,
  bin_mid = "mean",
  pi = c(0.05, 0.95),
  ci = c(0.025, 0.975),
  pred_corr = FALSE,
  log_y = FALSE,
  stratify = "DOSE",
  smooth = TRUE,
  seed = 1234,
  xlab = "Time (h)",
  ylab = "Concentration",
  title = "Visual predictive check"
) +
  theme_bw()

p_vpc

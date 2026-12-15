library(dplyr)
library(survival)

data_dir <- Sys.getenv("VITAL_DATA_DIR", "path/to/VITAL_SAS_files")   # folder with the unzipped .sas7bdat files
LM <- 56

j <- read.csv(file.path(data_dir, "vital_joint_ecog.csv"), na.strings = ".")

# one row per patient: OS time/status (TIME > 0 row of YTYPE 3), covariates
os <- j %>% filter(YTYPE == 3, TIME > 0) %>%
  select(ID, os_t = TIME, death = DV, lCIRC0, ECOG) %>% distinct(ID, .keep_all = TRUE)

sld <- j %>% filter(YTYPE == 1)
base <- sld %>% filter(TIME == 0) %>% group_by(ID) %>% summarise(SLD0 = mean(DV), .groups = "drop")
early <- sld %>% filter(TIME > 0, TIME <= LM) %>% group_by(ID) %>%
  slice_max(TIME, n = 1, with_ties = FALSE) %>% ungroup() %>% select(ID, t_early = TIME, SLD_early = DV)

lm_dat <- os %>% inner_join(base, by = "ID") %>% inner_join(early, by = "ID") %>%
  filter(os_t > LM) %>%                                   # alive & followed at landmark
  mutate(pct_chg   = 100 * (SLD_early - SLD0) / SLD0,
         pct10     = pct_chg / 10,                        # per 10% increase
         lSLD0     = log2(SLD0 / median(SLD0)),           # per doubling
         lCIRC0_2  = lCIRC0 / log(2),                     # per doubling of baseline ANC
         ECOG      = factor(ECOG),
         t_lm      = os_t - LM)

cat("Patients in landmark analysis:", nrow(lm_dat), "| deaths after day 56:", sum(lm_dat$death), "\n")
cat("Timing of the early scan (days):\n"); print(summary(lm_dat$t_early))
cat("% change in SLD by week 8:\n");        print(summary(lm_dat$pct_chg))
cat("Early response category (RECIST-like):\n")
print(table(cut(lm_dat$pct_chg, c(-Inf, -30, 20, Inf),
                labels = c("shrink >=30%", "stable", "grow >=20%"))))

fit_u <- coxph(Surv(t_lm, death) ~ pct10, data = lm_dat)
fit_m <- coxph(Surv(t_lm, death) ~ pct10 + lSLD0 + lCIRC0_2 + ECOG, data = lm_dat)

show <- function(f, lab) {
  s <- summary(f)
  cat("\n====", lab, "====\n")
  print(round(cbind(HR = s$conf.int[, 1], lo95 = s$conf.int[, 3], hi95 = s$conf.int[, 4],
                    p = s$coefficients[, 5]), 4))
  cat("Concordance:", round(s$concordance[1], 3), "\n")
}
show(fit_u, "Univariable: per 10% increase in SLD by week 8")
show(fit_m, "Multivariable: + baseline SLD (per doubling), baseline ANC (per doubling), ECOG")
cat("\nProportional-hazards check (cox.zph):\n"); print(cox.zph(fit_m))

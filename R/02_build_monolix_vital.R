library(haven)
library(dplyr)
library(tidyr)

data_dir <- Sys.getenv("VITAL_DATA_DIR", "path/to/VITAL_SAS_files")   # folder with the unzipped .sas7bdat files
rd <- function(x) read_sas(file.path(data_dir, paste0(x, ".sas7bdat")))
dm <- rd("dm"); ex <- rd("ex"); lb <- rd("lb"); ls <- rd("ls"); ds <- rd("ds")

# SDTM study day has no day 0 (day 1 = reference day): convert to continuous days
sdtm_to_t <- function(dy) ifelse(dy > 0, dy - 1, dy)

# ---------------- Doses ----------------
dose <- ex %>%
  filter(toupper(EXTRT) == "DOCETAXEL", !is.na(EXDOSE), EXNAT != "Y", !is.na(EXSTDY)) %>%
  mutate(traw = sdtm_to_t(EXSTDY), LEVEL = as.numeric(EXPDOSE)) %>%
  select(RUSUBJID, traw, AMT = EXDOSE, LEVEL)

t0 <- dose %>% group_by(RUSUBJID) %>% summarise(t_first = min(traw), .groups = "drop")
dose <- dose %>% inner_join(t0, by = "RUSUBJID") %>% mutate(TIME = traw - t_first)

cat("Dosed patients:", n_distinct(dose$RUSUBJID), " | doses:", nrow(dose), "\n")
cat("Dose levels (mg/m2):\n"); print(table(dose$LEVEL, useNA = "ifany"))

# ---------------- Covariates ----------------
bsa <- dose %>% filter(!is.na(LEVEL), LEVEL > 0) %>%
  mutate(bsa_i = AMT / LEVEL) %>%
  group_by(RUSUBJID) %>% summarise(BSA = round(median(bsa_i), 2), .groups = "drop")

cov <- dm %>% select(RUSUBJID, AGE, SEX) %>%
  mutate(SEX = ifelse(toupper(SEX) == "F", 1, 0)) %>%      # 1 = female
  left_join(bsa, by = "RUSUBJID")
cat("BSA (m2, derived from mg / mg/m2):\n"); print(summary(cov$BSA))

# ---------------- SLD (sum of target-lesion longest diameters) ----------------
tl <- ls %>% filter(LSCAT == "TARGET", LSTESTCD == "LENGTH", !is.na(LSSTRESN), !is.na(LSDY))

sld <- tl %>%
  group_by(RUSUBJID, VISITNUM) %>%
  summarise(LSDY = min(LSDY), DV = sum(LSSTRESN), nles = n(), .groups = "drop") %>%
  inner_join(t0, by = "RUSUBJID") %>%
  mutate(TIME = sdtm_to_t(LSDY) - t_first)

# baseline = last assessment on/before first dose; keep its lesion count
base_sld <- sld %>% filter(TIME <= 0) %>% group_by(RUSUBJID) %>%
  slice_max(TIME, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(RUSUBJID, VISITNUM_b = VISITNUM, nles_b = nles)

sld <- sld %>% inner_join(base_sld, by = "RUSUBJID") %>%
  filter(TIME > 0 | VISITNUM == VISITNUM_b) %>%
  mutate(incomplete = TIME > 0 & nles < nles_b)
cat("SLD visits:", nrow(sld), " | incomplete (fewer lesions than baseline), dropped:",
    sum(sld$incomplete), "\n")
sld <- sld %>% filter(!incomplete) %>% mutate(TIME = pmax(TIME, 0), YTYPE = 1, CENS = 0, LIMIT = NA) %>%
  select(RUSUBJID, TIME, DV, YTYPE, CENS, LIMIT)
cat("Patients with baseline SLD:", n_distinct(sld$RUSUBJID),
    " | with >=1 post-baseline SLD:", n_distinct(sld$RUSUBJID[sld$TIME > 0]), "\n")
cat("Baseline SLD (mm):\n"); print(summary(sld$DV[sld$TIME == 0]))

# ---------------- ANC ----------------
LLOQ_ANC <- 0.1   # 10^9/L; values below are treated as left-censored
anc <- lb %>% filter(LBTESTCD == "NEUT", !is.na(LBSTRESN), !is.na(LBDY)) %>%
  inner_join(t0, by = "RUSUBJID") %>%
  mutate(TIME = sdtm_to_t(LBDY) - t_first) %>%
  group_by(RUSUBJID, TIME) %>% summarise(DV = mean(LBSTRESN), .groups = "drop")

base_anc <- anc %>% filter(TIME <= 0) %>% group_by(RUSUBJID) %>%
  slice_max(TIME, n = 1, with_ties = FALSE) %>% ungroup() %>% select(RUSUBJID, tb = TIME)
anc <- anc %>% left_join(base_anc, by = "RUSUBJID") %>%
  filter(TIME > 0 | (!is.na(tb) & TIME == tb)) %>%
  mutate(TIME = pmax(TIME, 0),
         CENS = ifelse(DV < LLOQ_ANC, 1, 0),
         LIMIT = ifelse(CENS == 1, 0, NA),
         DV = ifelse(CENS == 1, LLOQ_ANC, DV),
         YTYPE = 2) %>%
  select(RUSUBJID, TIME, DV, YTYPE, CENS, LIMIT)
cat("ANC obs:", nrow(anc), " | patients:", n_distinct(anc$RUSUBJID),
    " | with baseline:", n_distinct(anc$RUSUBJID[anc$TIME == 0]),
    " | below", LLOQ_ANC, ":", sum(anc$CENS), "\n")

# ---------------- OS ----------------
# Death dates are de-identified to study WEEK (DSSTHWK); take the week's midpoint
# (study week w covers study days 7(w-1)+1 ... 7w  ->  midpoint day 7(w-1)+4).
# One death lacks DSSTHWK: fall back to AE's AEDTHWK if present.
ae <- rd("ae")
wk_mid <- function(w) 7 * (w - 1) + 4
ae_dth <- ae %>% filter(!is.na(AEDTHWK)) %>%
  group_by(RUSUBJID) %>% summarise(aewk = min(AEDTHWK), .groups = "drop")
dead  <- ds %>% filter(DSDECOD == "DEAD") %>%
  group_by(RUSUBJID) %>%
  summarise(wk = suppressWarnings(min(DSSTHWK, na.rm = TRUE)), .groups = "drop") %>%
  mutate(wk = ifelse(is.infinite(wk), NA, wk)) %>%
  left_join(ae_dth, by = "RUSUBJID") %>%
  mutate(wk = coalesce(wk, aewk))
cat("Deaths with a week:", sum(!is.na(dead$wk)), "of", nrow(dead), "\n")
dead <- dead %>% filter(!is.na(wk)) %>% transmute(RUSUBJID, dy = wk_mid(wk), event = 1)
alive <- ds %>% filter(DSDECOD == "ALIVE", !is.na(DSSTDY)) %>%
  group_by(RUSUBJID) %>% summarise(dy = max(DSSTDY), .groups = "drop") %>% mutate(event = 0)
# last known day from any domain, for patients with neither record
lastdy <- bind_rows(
  ex %>% transmute(RUSUBJID, dy = EXSTDY), lb %>% transmute(RUSUBJID, dy = LBDY),
  ls %>% transmute(RUSUBJID, dy = LSDY),   ds %>% transmute(RUSUBJID, dy = DSSTDY)) %>%
  filter(!is.na(dy)) %>% group_by(RUSUBJID) %>% summarise(dy = max(dy), .groups = "drop") %>%
  mutate(event = 0)

os <- bind_rows(dead, alive %>% anti_join(dead, by = "RUSUBJID")) %>%
  bind_rows(lastdy %>% anti_join(dead, by = "RUSUBJID") %>% anti_join(alive, by = "RUSUBJID")) %>%
  left_join(lastdy %>% rename(last_dy = dy) %>% select(-event), by = "RUSUBJID") %>%
  mutate(moved = event == 1 & !is.na(last_dy) & dy < last_dy,
         dy = ifelse(moved, last_dy, dy)) %>%      # death cannot precede a recorded visit
  inner_join(t0, by = "RUSUBJID") %>%
  mutate(TIME = sdtm_to_t(dy) - t_first)
cat("Deaths moved to last recorded visit (midpoint fell before it):", sum(os$moved), "\n")
cat("OS: deaths =", sum(os$event), " | censored =", sum(os$event == 0),
    " | non-positive times (check):", sum(os$TIME <= 0), "\n")
cat("OS time (days):\n"); print(summary(os$TIME))

os_rows <- bind_rows(
  os %>% transmute(RUSUBJID, TIME = 0, DV = 0, YTYPE = 3),           # Monolix TTE start row
  os %>% transmute(RUSUBJID, TIME = pmax(TIME, 0.5), DV = event, YTYPE = 3)
) %>% mutate(CENS = 0, LIMIT = NA)

# ---------------- Assemble ----------------
obs  <- bind_rows(sld, anc, os_rows) %>% mutate(AMT = NA, ADM = NA)
dose_rows <- dose %>% transmute(RUSUBJID, TIME, AMT, ADM = 1, DV = NA, YTYPE = NA, CENS = NA, LIMIT = NA)

dat <- bind_rows(dose_rows, obs) %>%
  inner_join(cov, by = "RUSUBJID") %>%
  semi_join(dose, by = "RUSUBJID") %>%                 # dosed patients only
  mutate(ID = as.integer(factor(RUSUBJID)),
         ord = ifelse(is.na(AMT), 1, 0)) %>%             # dose before obs at same time
  arrange(ID, TIME, ord, YTYPE) %>%
  select(ID, TIME, AMT, ADM, DV, YTYPE, CENS, LIMIT, AGE, SEX, BSA)

out <- file.path(data_dir, "vital_monolix.csv")
write.csv(dat, out, row.names = FALSE, na = ".")
cat("\nWROTE", out, "\n")
cat("Rows:", nrow(dat), " | IDs:", n_distinct(dat$ID), "\n")
print(dat %>% count(YTYPE))
cat("Done.")

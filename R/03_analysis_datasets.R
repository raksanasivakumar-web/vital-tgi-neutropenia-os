library(dplyr)
library(haven)

data_dir <- Sys.getenv("VITAL_DATA_DIR", "path/to/VITAL_SAS_files")   # folder with the unzipped .sas7bdat files
dat <- read.csv(file.path(data_dir, "vital_monolix.csv"), na.strings = ".")

# ---------------------------------------------------------------------------
# A. Fix missing BSA and split into single-output files (run01, run03, run04)
# ---------------------------------------------------------------------------
dat$BSA[is.na(dat$BSA)] <- median(dat$BSA, na.rm = TRUE)
write.csv(dat, file.path(data_dir, "vital_monolix.csv"), row.names = FALSE, na = ".")

# Tumour only (doses + SLD); average 2 same-day duplicate SLD visits
sld_only <- dat %>% filter(YTYPE == 1 | !is.na(AMT))
sld_fix <- bind_rows(
  sld_only %>% filter(!is.na(AMT)),
  sld_only %>% filter(YTYPE == 1) %>%
    group_by(ID, TIME, YTYPE, CENS, LIMIT, AGE, SEX, BSA) %>%
    summarise(DV = mean(DV), .groups = "drop") %>% mutate(AMT = NA, ADM = NA)
) %>% mutate(ord = ifelse(is.na(AMT), 1, 0)) %>%
  arrange(ID, TIME, ord) %>%
  select(ID, TIME, AMT, ADM, DV, YTYPE, CENS, LIMIT, AGE, SEX, BSA)
write.csv(sld_fix, file.path(data_dir, "vital_sld.csv"), row.names = FALSE, na = ".")
cat("vital_sld.csv   SLD rows:", sum(sld_fix$YTYPE == 1, na.rm = TRUE), "\n")      # 1864

# Neutrophils only (doses + ANC)
anc_only <- dat %>% filter(YTYPE == 2 | !is.na(AMT))
write.csv(anc_only, file.path(data_dir, "vital_anc.csv"), row.names = FALSE, na = ".")
cat("vital_anc.csv   ANC rows:", sum(anc_only$YTYPE == 2, na.rm = TRUE), "\n")     # 4055

# Survival only
os_only <- dat %>% filter(YTYPE == 3)
write.csv(os_only, file.path(data_dir, "vital_os.csv"), row.names = FALSE, na = ".")
cat("vital_os.csv    rows:", nrow(os_only), "| deaths:",
    sum(os_only$DV == 1 & os_only$TIME > 0), "\n")                                 # 906 | 310

# ---------------------------------------------------------------------------
# B. Two-stage survival covariates (run04b-run06): needs run01 + run03 results
#    -> first run 04_make_os_cov.R (writes vital_os_cov.csv), then:
# ---------------------------------------------------------------------------
if (file.exists(file.path(data_dir, "vital_os_cov.csv"))) {
  oscov <- read.csv(file.path(data_dir, "vital_os_cov.csv"), na.strings = ".")
  oscov <- oscov %>% mutate(
    lKG    = log(KG    / median(KG)),
    lKS    = log(KS    / median(KS)),
    lBASE  = log(BASE  / median(BASE)),
    lSLOPE = log(SLOPE / median(SLOPE)),
    lCIRC0 = log(CIRC0 / median(CIRC0)))
  write.csv(oscov, file.path(data_dir, "vital_os_cov.csv"), row.names = FALSE, na = ".")
  cat("vital_os_cov.csv updated with log-centred covariates\n")
}

# ---------------------------------------------------------------------------
# C. Joint tumour + survival dataset (run07, run07b): needs run03 results
# ---------------------------------------------------------------------------
ebe3 <- read.csv(file.path(data_dir, "run03_friberg", "IndividualParameters",
                           "estimatedIndividualParameters.txt"))
names(ebe3)[1] <- "ID"
c0 <- ebe3 %>% transmute(ID, lCIRC0 = log(CIRC0_mode / median(CIRC0_mode)))

sldj <- read.csv(file.path(data_dir, "vital_sld.csv"), na.strings = ".") %>% filter(YTYPE == 1)
osj  <- read.csv(file.path(data_dir, "vital_os.csv"),  na.strings = ".")
joint <- bind_rows(sldj, osj) %>%
  select(ID, TIME, DV, YTYPE, AGE, SEX, BSA) %>%
  left_join(c0, by = "ID") %>% arrange(ID, TIME, YTYPE)
write.csv(joint, file.path(data_dir, "vital_joint_tgi_os.csv"), row.names = FALSE, na = ".")
cat("vital_joint_tgi_os.csv  IDs:", n_distinct(joint$ID), "| SLD:", sum(joint$YTYPE == 1),
    "| OS rows:", sum(joint$YTYPE == 3), "| missing lCIRC0:", sum(is.na(joint$lCIRC0)), "\n")

# ---------------------------------------------------------------------------
# D. Baseline ECOG added to the joint dataset (run08, landmark analysis)
# ---------------------------------------------------------------------------
vs <- read_sas(file.path(data_dir, "vs.sas7bdat"))
ex <- read_sas(file.path(data_dir, "ex.sas7bdat"))
dosed <- ex %>% filter(toupper(EXTRT) == "DOCETAXEL", !is.na(EXDOSE), EXNAT != "Y", !is.na(EXSTDY))
idmap <- tibble(RUSUBJID = sort(unique(dosed$RUSUBJID))) %>% mutate(ID = row_number())
d1    <- dosed %>% group_by(RUSUBJID) %>% summarise(d1 = min(EXSTDY), .groups = "drop")

ecog <- vs %>% filter(VSTESTCD == "ECOG") %>%
  mutate(val = ifelse(!is.na(VSSTRESN), VSSTRESN, suppressWarnings(as.numeric(VSORRES)))) %>%
  filter(!is.na(val)) %>%
  inner_join(d1, by = "RUSUBJID") %>%
  filter(is.na(VSDY) | VSDY <= d1 | VSBLFL == "Y") %>%
  group_by(RUSUBJID) %>% arrange(VSDY, .by_group = TRUE) %>% slice_tail(n = 1) %>% ungroup() %>%
  select(RUSUBJID, ECOG = val) %>% inner_join(idmap, by = "RUSUBJID") %>% select(ID, ECOG)
cat("Baseline ECOG found for", nrow(ecog), "of", nrow(idmap), "patients\n")
print(table(ecog$ECOG, useNA = "ifany"))                                          # 149 / 281 / 23

joint_ecog <- joint %>% left_join(ecog, by = "ID")
write.csv(joint_ecog, file.path(data_dir, "vital_joint_ecog.csv"), row.names = FALSE, na = ".")

# ---------------------------------------------------------------------------
# E. Week-8 sensitivity dataset (run10 series)
# ---------------------------------------------------------------------------
j8 <- joint %>% filter(YTYPE == 3 | TIME <= 56)
write.csv(j8, file.path(data_dir, "vital_joint_wk8.csv"), row.names = FALSE, na = ".")
cat("vital_joint_wk8.csv  SLD rows:", sum(j8$YTYPE == 1),
    "| patients with post-baseline scan by day 56:",
    n_distinct(j8$ID[j8$YTYPE == 1 & j8$TIME > 0]), "\n")                          # 837 | 396

# ---------------------------------------------------------------------------
# F. Full tumour + neutrophil + survival dataset (run09, run09b)
# ---------------------------------------------------------------------------
ancj <- read.csv(file.path(data_dir, "vital_anc.csv"), na.strings = ".")
full <- bind_rows(ancj, sldj, osj) %>%
  mutate(ord = ifelse(!is.na(AMT), 0, 1)) %>%
  arrange(ID, TIME, ord, YTYPE) %>%
  select(ID, TIME, AMT, ADM, DV, YTYPE, CENS, LIMIT, AGE, SEX, BSA)
write.csv(full, file.path(data_dir, "vital_joint_full.csv"), row.names = FALSE, na = ".")
print(full %>% count(YTYPE))                                                       # 1864 / 4055 / 906 / 2472

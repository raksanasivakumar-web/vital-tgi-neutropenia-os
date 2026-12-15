# install.packages(c("haven", "dplyr")) 
library(haven)
library(dplyr)

data_dir <- Sys.getenv("VITAL_DATA_DIR", "path/to/VITAL_SAS_files")  
rd <- function(x) read_sas(file.path(data_dir, paste0(x, ".sas7bdat")))

dm <- rd("dm"); ex <- rd("ex"); lb <- rd("lb"); ls <- rd("ls"); ds <- rd("ds"); pc <- rd("pc")

cat("\n==== DM: patients and arms ====\n")
print(count(dm, ARM))
cat("Age: "); print(summary(dm$AGE))

cat("\n==== EX: treatments recorded ====\n")
print(count(ex, EXTRT, EXDOSU))
doc <- ex %>% filter(grepl("DOCETAX", toupper(EXTRT)))
cat("Patients with docetaxel records:", n_distinct(doc$RUSUBJID), "\n")
cat("Docetaxel administrations per patient (cycles):\n")
print(summary(as.numeric(table(doc$RUSUBJID))))
cat("Docetaxel EXDOSE distribution:\n"); print(summary(doc$EXDOSE))
cat("Planned dose (EXPDOSE) distribution:\n"); print(summary(doc$EXPDOSE))

cat("\n==== LB: neutrophil data ====\n")
print(lb %>% filter(grepl("NEUT|ANC", toupper(LBTESTCD)) | grepl("NEUTRO", toupper(LBTEST))) %>%
        count(LBTESTCD, LBTEST, LBSTRESU))
anc <- lb %>% filter(grepl("NEUT|ANC", toupper(LBTESTCD)) | grepl("NEUTRO", toupper(LBTEST)),
                     !is.na(LBSTRESN))
cat("Patients with >=1 ANC:", n_distinct(anc$RUSUBJID), "\n")
cat("ANC samples per patient:\n"); print(summary(as.numeric(table(anc$RUSUBJID))))

# KEY GO/NO-GO: how many ANC samples fall mid-cycle (near the nadir, days 4-14 after a dose)?
dose_days <- doc %>% select(RUSUBJID, EXSTDY) %>% filter(!is.na(EXSTDY))
mid <- anc %>% select(RUSUBJID, LBDY) %>% filter(!is.na(LBDY)) %>%
  inner_join(dose_days, by = "RUSUBJID", relationship = "many-to-many") %>%
  mutate(tad = LBDY - EXSTDY) %>% filter(tad >= 0) %>%
  group_by(RUSUBJID, LBDY) %>% summarise(tad = min(tad), .groups = "drop")
cat("Time-after-last-dose of ANC samples (days):\n")
print(table(cut(mid$tad, c(-0.5, 0.5, 3.5, 14.5, 21.5, 1000),
                labels = c("day0 (pre-dose)", "1-3", "4-14 (nadir window)", "15-21", ">21"))))
cat("Patients with >=1 ANC in nadir window (4-14 d):",
    n_distinct(mid$RUSUBJID[mid$tad >= 4 & mid$tad <= 14]), "\n")

cat("\n==== LS: tumour lesion data ====\n")
print(count(ls, LSCAT, LSTESTCD, LSTEST, LSSTRESU))
cat("Lesion records with numeric value:", sum(!is.na(ls$LSSTRESN)), "\n")
cat("Patients with lesion measurements:", n_distinct(ls$RUSUBJID[!is.na(ls$LSSTRESN)]), "\n")
cat("Assessment visits per patient:\n")
print(summary(as.numeric(table(unique(ls[!is.na(ls$LSSTRESN), c("RUSUBJID","LSDY")])$RUSUBJID))))

cat("\n==== DS: deaths / disposition ====\n")
print(count(ds, DSCAT, DSDECOD) %>% arrange(desc(n)) %>% head(25))

cat("\n==== PC: what analyte was measured? ====\n")
print(count(pc, PCTEST, PCSTRESU))

cat("\nDone.")

library(haven)
library(dplyr)

data_dir <- Sys.getenv("VITAL_DATA_DIR", "path/to/VITAL_SAS_files")

rd <- function(name) {
  f <- list.files(data_dir, pattern = paste0("^", name, "\\.sas7bdat$"),
                  ignore.case = TRUE, full.names = TRUE)
  if (length(f) == 0) stop("Cannot find ", name, ".sas7bdat in ", data_dir)
  read_sas(f[1])
}
# Project Data Sphere renames the subject ID (RUSUBJID)
idof <- function(d) intersect(c("USUBJID", "RUSUBJID", "RSUBJID", "SUBJID"), names(d))[1]
pct  <- function(n, N) sprintf("%d (%.1f)", n, 100 * n / N)

# ---- analysis population: patients with at least one docetaxel dose ----------
ex <- rd("ex"); idx <- idof(ex)
dosed <- unique(ex[[idx]][grepl("DOCETAXEL", toupper(ex$EXTRT)) &
                          !is.na(ex$EXDOSE) & ex$EXDOSE > 0])
N <- length(dosed)
cat("Patients dosed with docetaxel:", N, "\n")

# ---- demographics -------------------------------------------------------------
dm <- rd("dm"); dm <- dm[dm[[idof(dm)]] %in% dosed, ]
cat("\nAge, median (IQR; range):", median(dm$AGE),
    "(", quantile(dm$AGE, .25), "-", quantile(dm$AGE, .75), ";",
    min(dm$AGE), "-", max(dm$AGE), ")\n")
cat("\n== SEX ==\n");  print(table(dm$SEX, useNA = "ifany"))
cat("\n== RACE ==\n"); print(table(dm$RACE, useNA = "ifany"))

# ---- disease characteristics (CD): histology, extent, stage -------------------
cd <- rd("cd"); idd <- idof(cd); cd <- cd[cd[[idd]] %in% dosed, ]
cat("\n== Disease characteristics (CD) ==\n")
print(as.data.frame(cd %>% group_by(CDTEST, CDORRES) %>%
      summarise(patients = n_distinct(.data[[idd]]), .groups = "drop")),
      row.names = FALSE)

# ---- lesion sites at baseline (LS, LSBLFL = "Y") ------------------------------
ls <- rd("ls"); idl <- idof(ls); ls <- ls[ls[[idl]] %in% dosed, ]
base <- ls[ls$LSBLFL %in% "Y", ]
cat("\nPatients with baseline lesions:", n_distinct(base[[idl]]), "\n")
print(as.data.frame(base %>% group_by(LSLOC) %>%
      summarise(patients = n_distinct(.data[[idl]]), .groups = "drop") %>%
      arrange(desc(patients))), row.names = FALSE)

# ---- prior bevacizumab (CM, anti-tumour therapy) -----------------------------
cm <- rd("cm"); idc <- idof(cm); cm <- cm[cm[[idc]] %in% dosed, ]
nbev <- n_distinct(cm[[idc]][grepl("BEVACIZ", toupper(cm$CMDECOD)) &
                             cm$CMCAT %in% "ANTI-TUMOR THERAPY"])
cat("\nPrior bevacizumab, n (%):", pct(nbev, N), "\n")

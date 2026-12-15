library(dplyr)

data_dir <- Sys.getenv("VITAL_DATA_DIR", "path/to/VITAL_SAS_files")   # folder with the unzipped .sas7bdat files

read_ebe <- function(run, pars) {
  f <- file.path(data_dir, run, "IndividualParameters", "estimatedIndividualParameters.txt")
  if (!file.exists(f)) stop("Not found: ", f)
  x <- read.csv(f, check.names = FALSE)
  names(x)[1] <- "ID"                                   # Monolix calls it 'id'
  modes <- paste0(pars, "_mode")
  miss <- setdiff(modes, names(x))
  if (length(miss)) stop("Columns missing in ", run, ": ", paste(miss, collapse = ", "),
                         "\nAvailable: ", paste(names(x), collapse = ", "))
  x %>% select(ID, all_of(modes)) %>% rename_with(~ sub("_mode$", "", .x), all_of(modes))
}

tgi <- read_ebe("run01_stein",   c("BASE", "KS", "KG"))
anc <- read_ebe("run03_friberg", c("CIRC0", "MTT", "GAMMA", "SLOPE"))
os  <- read.csv(file.path(data_dir, "vital_os.csv"), na.strings = ".")

cat("OS patients:", n_distinct(os$ID), "| with TGI EBEs:", nrow(tgi),
    "| with ANC EBEs:", nrow(anc), "\n")

oscov <- os %>%
  select(ID, TIME, DV, AGE, SEX, BSA) %>%
  inner_join(tgi, by = "ID") %>%
  inner_join(anc, by = "ID") %>%
  arrange(ID, TIME)

cat("Patients in linked OS dataset:", n_distinct(oscov$ID),
    "| deaths:", sum(oscov$DV == 1 & oscov$TIME > 0), "\n\n")

cat("Individual parameter summaries (one row per patient):\n")
print(summary(oscov %>% distinct(ID, .keep_all = TRUE) %>%
              select(BASE, KS, KG, CIRC0, MTT, GAMMA, SLOPE)))

out <- file.path(data_dir, "vital_os_cov.csv")
write.csv(oscov, out, row.names = FALSE, na = ".")
cat("\nWROTE", out, "\n")

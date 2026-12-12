suppressMessages(library(data.table))
B <- file.path(Sys.getenv("WHI_DIR"), "10_Rebuild_v2"); O <- file.path(B, "wu_checks")
mm <- readLines(file.path(O, "mismatch_iid.txt"))
al <- fread(file.path(B, "alias_all.txt"), header = FALSE, colClasses = "character", na.strings = ""); amap <- setNames(al$V2, al$V1)
resolve <- function(id) { for (k in 1:5) { j <- !is.na(amap[id]); if (!any(j)) break; id[j] <- amap[id[j]] }; id }
for (s in c("black_hipbmd", "black_clean_spinebmd", "hispanic_hipbmd", "hispanic_clean_spinebmd", "ai_an_hipbmd")) {
  f <- file.path(O, paste0("pheno_", s, "_unrel.csv")); ph <- fread(f, colClasses = list(character = "IID"))
  if (!file.exists(paste0(f, ".bak"))) file.copy(f, paste0(f, ".bak"))
  r <- resolve(ph$IID) %in% mm
  fwrite(ph[!r], f)
  k <- fread(file.path(O, paste0("unrel_", s, ".txt")), header = FALSE, colClasses = "character", na.strings = "")
  k2 <- k[!V2 %in% mm]; writeLines(paste(k2$V1, k2$V2), file.path(O, paste0("unrel2_", s, ".txt")))
  cat(sprintf("%s: removed %d mismatched women (%d visits) -> %d women in the unrelated subset\n", s, uniqueN(ph$IID[r]), sum(r), nrow(k2)))
}

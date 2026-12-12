suppressMessages(library(data.table))
R0 <- Sys.getenv("WHI_DIR"); B <- file.path(R0, "10_Rebuild_v2"); O <- file.path(B, "wu_checks")
rf <- function(f) fread(f, header = FALSE, colClasses = "character", na.strings = "")
al <- rf(file.path(B, "alias_all.txt")); amap <- setNames(al$V2, al$V1)
resolve <- function(id) { for (k in 1:5) { j <- !is.na(amap[id]); if (!any(j)) break; id[j] <- amap[id[j]] }; id }
fam <- rf(file.path(B, "WHI_v5_r08.fam"))[, .(FID = V1, IID = V2)]; coh <- rf(file.path(B, "cohort_by_iid.txt"))[, .(IID = V1, cohort = V2)]
mm <- readLines(file.path(O, "mismatch_iid.txt"))
pf <- function(cg) { f <- c(file.path(B, sprintf("PAGE_%s_v2.fam", cg)), Sys.glob(file.path(B, "*", sprintf("PAGE_%s_v2.fam", cg))))
  f <- f[file.exists(f)][1]; if (is.na(f)) stop("cannot find PAGE_", cg, "_v2.fam under ", B)
  x <- rf(f)$V2; cat(sprintf("PAGE %s file %s: %d women\n", cg, sub(B, "B", f, fixed = TRUE), length(x))); unique(c(x, resolve(x))) }
c1 <- pf("c1"); c2 <- pf("c2")
sets <- data.table(set = c("black_hipbmd", "black_clean_spinebmd", "hispanic_hipbmd", "hispanic_clean_spinebmd", "ai_an_hipbmd"),
  pheno = c(file.path(R0, "01_Black/pheno_black_hipbmd_data.csv"), file.path(B, "pheno_rebuild/out/01_Black/pheno_black_spinebmd_data.csv"),
            file.path(R0, "03_Hispanic/pheno_hispanic_hipbmd_data.csv"), file.path(B, "pheno_rebuild/out/03_Hispanic/pheno_hispanic_spinebmd_data.csv"),
            file.path(R0, "04_AI_AN/pheno_ai_hipbmd_data.csv")))
for (r in seq_len(nrow(sets))) { s <- sets$set[r]
  an <- rf(file.path(O, paste0("an_", s, ".txt")))$V2; cc <- coh$cohort[match(an, coh$IID)]
  pg <- an[cc %in% "PAGE"]; i1 <- pg %in% c1; i2 <- pg %in% c2
  cat(sprintf("\n== %s: analysed %d | by sub-study: %s | PAGE c1 %d, c2 %d, both %d, neither %d | mismatched women in set %d\n", s, length(an),
      paste(names(table(cc)), table(cc), sep = "=", collapse = " "), sum(i1 & !i2), sum(i2 & !i1), sum(i1 & i2), sum(!i1 & !i2), sum(an %in% mm)))
  if (any(!i1 & !i2)) stop("PAGE women not found in either consent-group file: check ID format")
  ph0 <- fread(sets$pheno[r], colClasses = list(character = "IID")); rid <- resolve(ph0$IID)
  d08 <- unique(c(pg[i2], an[cc %in% "WHISP"], mm))
  fwrite(ph0[!rid %in% d08], file.path(O, paste0("pheno_", s, "_r08.csv")))
  fwrite(fam[IID %in% setdiff(an, d08)], file.path(O, paste0("r08_", s, ".txt")), sep = " ", col.names = FALSE)
  cat(sprintf("   R2 >= 0.8 subset: drop PAGE c2 %d, WHISP %d, mismatched %d -> %d women\n", sum(i2), sum(cc %in% "WHISP"), sum(an %in% mm), length(setdiff(an, d08))))
  if (!grepl("^ai_an", s)) {
    fwrite(ph0[!rid %in% mm], file.path(O, paste0("pheno_", s, "_ex.csv")))
    fwrite(fam[IID %in% setdiff(an, mm)], file.path(O, paste0("ex_", s, ".txt")), sep = " ", col.names = FALSE)
    cat(sprintf("   without the mismatched women: %d women\n", length(setdiff(an, mm)))) } }

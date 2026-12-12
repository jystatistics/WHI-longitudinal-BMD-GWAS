suppressMessages(library(data.table))
B <- file.path(Sys.getenv("WHI_DIR"), "10_Rebuild_v2"); O <- file.path(B, "wu_checks"); TG <- file.path(B, "trajgwas")
options(width = 250)
fl <- strsplit(trimws(readLines(file.path(B, "WHI_v5_r08.fam"))), "[[:space:]]+")
fam <- data.table(FID = vapply(fl, `[`, "", 1), IID = vapply(fl, `[`, "", 2))
lam <- function(p) { p <- p[is.finite(p) & p > 0 & p <= 1]; median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
lw <- fread(file.path(O, "lead_score_wald_check.csv"))
sets <- data.table(set = c("black_hipbmd", "black_clean_spinebmd", "hispanic_hipbmd", "hispanic_clean_spinebmd", "ai_an_hipbmd"),
                   unrel = c("black_unrel_hipbmd", "black_unrel_spinebmd", "hispanic_unrel_hipbmd", "hispanic_unrel_spinebmd", "ai_an_unrel_hipbmd"))
scan <- function(dir, keep, tag) {
  ids <- fread(keep, header = FALSE, colClasses = "character", na.strings = "")$V2
  kp <- fam[IID %in% ids]; writeLines(paste(kp$FID, kp$IID), file.path(O, "tmp36_keep.txt"))
  rc <- system(sprintf("plink --bfile %s --keep %s --freq --hardy --out %s > /dev/null 2>&1", file.path(B, "WHI_v5_r08"), file.path(O, "tmp36_keep.txt"), file.path(O, "tmp36")))
  if (rc != 0) stop("plink failed: ", tag)
  fq <- fread(file.path(O, "tmp36.frq"), select = c("SNP", "MAF", "NCHROBS"))
  hw <- fread(file.path(O, "tmp36.hwe"), select = c("SNP", "TEST", "P"))[TEST %in% c("ALL", "ALL(NP)"), .(SNP, hwe = P)]
  f <- file.path(TG, dir, sprintf("chr%d.pval.txt", 1:22)); miss <- sum(!file.exists(f))
  d <- rbindlist(lapply(f[file.exists(f)], fread, select = c("chr", "pos", "snpid", "betapval", "taupval"), colClasses = list(character = "snpid")))
  for (v in c("betapval", "taupval")) set(d, j = v, value = suppressWarnings(as.numeric(d[[v]])))
  d <- hw[fq[d, on = c(SNP = "snpid")], on = "SNP"]
  q <- d[MAF >= 0.01 & MAF * NCHROBS >= 20 & hwe >= 1e-6]
  list(n = nrow(kp), chr_missing = miss, q = q,
       row = data.table(scan = tag, women = nrow(kp), chr_files_missing = miss, variants_QC = nrow(q), lambda_beta = round(lam(q$betapval), 3),
                        lambda_tau = round(lam(q$taupval), 3), beta_P_lt_1e5 = sum(q$betapval < 1e-5, na.rm = TRUE), tau_P_lt_1e5 = sum(q$taupval < 1e-5, na.rm = TRUE),
                        min_beta_P = signif(min(q$betapval, na.rm = TRUE), 3), min_tau_P = signif(min(q$taupval, na.rm = TRUE), 3)))
}
for (r in seq_len(nrow(sets))) {
  s <- sets$set[r]; cat("\n==========", s, "\n")
  a <- scan(s, file.path(O, paste0("an_", s, ".txt")), "full sample")
  b <- scan(sets$unrel[r], file.path(O, paste0("unrel2_", s, ".txt")), "unrelated subset")
  print(rbind(a$row, b$row))
  for (t in c("betapval", "taupval")) {
    x <- b$q[order(get(t))][1:3]; cat("  unrelated subset, top 3", t, ":", paste0(x$SNP, " P=", signif(x[[t]], 3), collapse = "; "), "\n") }
  l <- lw[set == s, .(snpid, test, full_P = score_p)]
  l[, unrel_P := ifelse(grepl("tau", test), b$q$taupval[match(snpid, b$q$SNP)], b$q$betapval[match(snpid, b$q$SNP)])]
  l[, ratio_log10 := round(log10(unrel_P / full_P), 2)]
  cat("  full-sample leads in the unrelated subset (NA = fails QC in the subset):\n")
  print(l[order(test, full_P), .(test, snpid, full_P = signif(full_P, 3), unrel_P = signif(unrel_P, 3), ratio_log10)], nrows = 30)
  for (v in c(s, sets$unrel[r])) { f <- file.path(TG, v, "chr2.sptbn1_rs4233949.pval.txt"); w <- file.path(TG, v, "chr2.sptbn1_rs4233949.wald.txt")
    if (file.exists(f)) { p <- fread(f); cat(sprintf("  rs4233949 %-26s score: beta P %.3g, tau P %.3g\n", v, p$betapval[1], p$taupval[1])) } else cat("  rs4233949", v, ": no score file\n")
    if (file.exists(w)) { p <- fread(w); cat("  rs4233949", v, "Wald:", paste(names(p), unlist(p[1]), sep = "=", collapse = " "), "\n") } }
}
unlink(Sys.glob(file.path(O, "tmp36*")))

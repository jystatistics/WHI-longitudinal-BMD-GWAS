suppressMessages(library(data.table)); options(width = 250)
B <- file.path(Sys.getenv("WHI_DIR"), "10_Rebuild_v2"); O <- file.path(B, "wu_checks"); TG <- file.path(B, "trajgwas")
rf <- function(f) fread(f, header = FALSE, colClasses = "character", na.strings = "")
fam <- rf(file.path(B, "WHI_v5_r08.fam"))[, .(FID = V1, IID = V2)]
lam <- function(p) { p <- p[is.finite(p) & p > 0 & p <= 1]; median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
jobs <- fread(file.path(O, "r2_jobs.txt"), header = FALSE, col.names = c("set", "kind", "group", "outcome", "J", "J1", "J2"), colClasses = "character")
lw <- fread(file.path(O, "lead_score_wald_check.csv"))
WIN <- list(new = c(54259707, 55059707), old = c(54400000, 55200000))
f6 <- function(x) sprintf("%.6g", x)
logN <- function(j, task) { f <- file.path(B, sprintf("trajgwas_v2_%s_%d.out", j, task)); if (!file.exists(f)) return("no log")
  x <- grep("women, .* visits", readLines(f), value = TRUE); if (length(x)) sub("^.*chr[0-9]+: ", "", x[1]) else "no N line" }
scan <- function(dir, keep, tag) {
  ids <- rf(keep)$V2; kp <- fam[IID %in% ids]; fwrite(kp, file.path(O, "tmp37c_keep.txt"), sep = " ", col.names = FALSE)
  if (system(sprintf("plink --bfile %s --keep %s --freq --hardy --out %s > /dev/null 2>&1", file.path(B, "WHI_v5_r08"), file.path(O, "tmp37c_keep.txt"), file.path(O, "tmp37c"))) != 0) stop("plink failed: ", tag)
  fq <- fread(file.path(O, "tmp37c.frq"), select = c("SNP", "MAF", "NCHROBS"))
  hw <- fread(file.path(O, "tmp37c.hwe"), select = c("SNP", "TEST", "P"))[TEST %in% c("ALL", "ALL(NP)"), .(SNP, hwe = P)]
  f <- file.path(TG, dir, sprintf("chr%d.pval.txt", 1:22)); miss <- sum(!file.exists(f))
  d <- rbindlist(lapply(f[file.exists(f)], fread, select = c("chr", "pos", "snpid", "betapval", "taupval"), colClasses = list(character = "snpid")))
  for (v in c("betapval", "taupval")) set(d, j = v, value = suppressWarnings(as.numeric(d[[v]])))
  d <- hw[fq[d, on = c(SNP = "snpid")], on = "SNP"]; q <- d[MAF >= 0.01 & MAF * NCHROBS >= 20 & hwe >= 1e-6]
  reg <- rbindlist(lapply(names(WIN), function(w) rbindlist(lapply(list(all = d, QC = q), function(z) { x <- z[chr == 2 & pos >= WIN[[w]][1] & pos <= WIN[[w]][2]]
    data.table(n = nrow(x), min_beta_P = signif(min(x$betapval, na.rm = TRUE), 3), min_tau_P = signif(min(x$taupval, na.rm = TRUE), 3),
               beta_P_lt_1e3 = sum(x$betapval < 1e-3, na.rm = TRUE), tau_P_lt_1e3 = sum(x$taupval < 1e-3, na.rm = TRUE)) }), idcol = "variants")[, window := w]))
  bq <- q[which.min(betapval)]; tq <- q[which.min(taupval)]
  list(q = q, reg = reg[, c(7, 1:6)][, scan := tag],
       row = data.table(scan = tag, women = nrow(kp), chr_files_missing = miss, variants_QC = nrow(q), lambda_beta = round(lam(q$betapval), 3),
                        lambda_tau = round(lam(q$taupval), 3), beta_P_lt_1e5 = sum(q$betapval < 1e-5, na.rm = TRUE), tau_P_lt_1e5 = sum(q$taupval < 1e-5, na.rm = TRUE),
                        min_beta_P = f6(bq$betapval), min_beta_SNP_chr = bq$chr, min_tau_P = f6(tq$taupval), min_tau_SNP_chr = tq$chr))
}
rs <- function(dir) { f <- file.path(TG, dir, "chr2.sptbn1_rs4233949.pval.txt"); w <- file.path(TG, dir, "chr2.sptbn1_rs4233949.wald.txt")
  a <- if (file.exists(f)) { p <- fread(f); sprintf("score beta P %.3g, tau P %.3g", p$betapval[1], p$taupval[1]) } else "no score file"
  b <- if (file.exists(w)) { p <- fread(w); sprintf("Wald beta %.4f (SE %.4f) P %.3g; tau %.3f (SE %.3f) P %.3g", p$betaeffect[1], p$betastderr[1], p$betapval[1], p$taueffect[1], p$taustderr[1], p$taupval[1]) } else "no Wald file"
  paste(a, "|", b) }
cat("== A. Full sample vs without the 2 mismatched women; +/-400 kb window around rs4233949 (new = 54,259,707-55,059,707; old = 54.4-55.2 Mb)\n")
for (s in c(jobs[kind == "ex", set], "ai_an_hipbmd")) { cat("\n==========", s, "\n")
  a <- scan(s, file.path(O, paste0("an_", s, ".txt")), "full sample"); out <- list(a$row); rg <- list(a$reg)
  e <- jobs[set == s & kind == "ex"]
  if (nrow(e)) { cat("  rerun N (chr1 log):", logN(e$J, 1), "\n")
    b <- scan(paste0(e$group, "_", e$outcome), file.path(O, paste0("ex_", s, ".txt")), "without 2 women"); out <- c(out, list(b$row)); rg <- c(rg, list(b$reg))
    l <- lw[set == s, .(snpid, test, full_P = score_p)]
    l[, ex_P := ifelse(grepl("tau", test), b$q$taupval[match(snpid, b$q$SNP)], b$q$betapval[match(snpid, b$q$SNP)])]
    l[, ratio_log10 := round(log10(ex_P / full_P), 2)]
    for (t in c("betapval", "taupval")) { x <- b$q[order(get(t))][1:3]; cat("  without 2 women, top 3", t, ":", paste0(x$SNP, " P=", signif(x[[t]], 3), collapse = "; "), "\n") }
    cat("  full-sample leads without the 2 women:\n"); print(l[order(test, full_P), .(test, snpid, full_P = signif(full_P, 3), ex_P = signif(ex_P, 3), ratio_log10)], nrows = 30) }
  print(rbindlist(out)); cat("  rs4233949 window:\n"); print(rbindlist(rg))
  cat("  rs4233949 full sample:", rs(s), "\n")
  if (nrow(e)) cat("  rs4233949 without 2 women:", rs(paste0(e$group, "_", e$outcome)), "\n") }
cat("\n== B. rs4233949 restricted to batches with R2 >= 0.8 (PAGE c2 and WHISP dropped; mismatched women dropped)\n")
lk <- rf(file.path(B, "lookup/sptbn1_rs4233949.fam"))
for (r in which(jobs$kind == "r08")) { e <- jobs[r]; s <- e$set
  k <- lk[V2 %in% rf(file.path(O, paste0("r08_", s, ".txt")))$V2, .(V1, V2)]; fwrite(k, file.path(O, "tmp37c_k.txt"), sep = " ", col.names = FALSE)
  system(sprintf("plink --bfile %s --keep %s --freq --hardy --out %s > /dev/null 2>&1", file.path(B, "lookup/sptbn1_rs4233949"), file.path(O, "tmp37c_k.txt"), file.path(O, "tmp37c_r")))
  fq <- fread(file.path(O, "tmp37c_r.frq")); hw <- fread(file.path(O, "tmp37c_r.hwe"))[TEST %in% c("ALL", "ALL(NP)")]
  cat(sprintf("\n  %s: %s\n    genotyped women %d, C freq %.3f, genotype counts (A1 %s hom/het/other hom) %s\n    %s\n", s, logN(e$J1, 2), fq$NCHROBS[1] / 2,
      ifelse(fq$A1[1] == "C", fq$MAF[1], 1 - fq$MAF[1]), fq$A1[1], hw$GENO[1], rs(paste0(e$group, "_", e$outcome)))) }
cat("\n== C. Exact minimum P in the lead tables used for S5-S8 (summary/leads_*.csv)\n")
for (s in c("black_hipbmd", "black_clean_spinebmd", "hispanic_hipbmd", "hispanic_clean_spinebmd", "ai_an_hipbmd")) {
  f <- c(file.path(TG, "summary", paste0("leads_", s, ".csv")), file.path(TG, "summary_clean", paste0("leads_", s, ".csv")), file.path(TG, "summary", paste0("leads_", sub("_clean", "", s), ".csv")))
  f <- f[file.exists(f)][1]; if (is.na(f)) { cat(" ", s, ": no leads file\n"); next }
  x <- fread(f, colClasses = list(character = "snpid")); b <- x[grepl("mean", test)][which.min(betapval)]; t <- x[grepl("var", test)][which.min(taupval)]
  cat(sprintf("  %-24s (%s) mean lead %s P %s | variability lead %s P %s\n", s, basename(dirname(f)), b$snpid, f6(b$betapval), t$snpid, f6(t$taupval))) }
unlink(Sys.glob(file.path(O, "tmp37c*")))

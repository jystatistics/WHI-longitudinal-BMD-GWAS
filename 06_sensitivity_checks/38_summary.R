suppressMessages(library(data.table)); options(width = 250)
B <- file.path(Sys.getenv("WHI_DIR"), "10_Rebuild_v2"); TG <- file.path(B, "trajgwas"); O <- file.path(B, "wu_checks")
A <- file.path(TG, "_with2_2026-12-10")
sets <- data.table(set = c("black_hipbmd", "hispanic_hipbmd", "black_clean_spinebmd", "hispanic_clean_spinebmd"), S = c("summary", "summary", "summary_clean", "summary_clean"))
mm <- readLines(file.path(O, "mismatch_iid.txt"))
cat("== 1. Group QC: with the 2 women (archived) vs final\n")
for (k in unique(sets$S)) { n <- fread(file.path(TG, k, "groupqc_summary.csv")); o <- fread(file.path(A, k, "groupqc_summary.csv"))
  print(rbind(cbind(version = "with 2", o), cbind(version = "final", n))[set %in% sets$set][order(set, version)], digits = 4) }
cat("\n== 2. Lead SNPs: final vs with the 2 women (same = in both lists)\n")
for (r in seq_len(nrow(sets))) { s <- sets$set[r]; S <- sets$S[r]
  ln <- fread(file.path(TG, S, paste0("leads_", s, ".csv")), colClasses = list(character = "snpid")); lo <- fread(file.path(A, S, paste0("leads_", s, ".csv")), colClasses = list(character = "snpid"))
  for (t in unique(ln$test)) { a <- ln[test == t]; b <- lo[test == t]; p <- if (grepl("mean", t)) "betapval" else "taupval"
    cat(sprintf("  %-24s %-18s same %d of %d | new leads: %s\n", s, t, sum(a$snpid %in% b$snpid), nrow(a),
        if (all(a$snpid %in% b$snpid)) "none" else paste0(a[!snpid %in% b$snpid, snpid], " P=", signif(a[!snpid %in% b$snpid][[p]], 3), collapse = "; ")))
    cat(sprintf("     top lead %s P %s (before: %s P %s)\n", a$snpid[1], sprintf("%.6g", a[[p]][1]), b$snpid[1], sprintf("%.6g", b[[p]][1]))) } }
cat("\n== 3. Lead SNPs: saddle-point (SPA) vs normal-approximation (no-SPA) vs Wald P\n")
X <- rbindlist(lapply(seq_len(nrow(sets)), function(r) { s <- sets$set[r]; S <- sets$S[r]
  w <- fread(file.path(TG, S, "lead_snps_wald.csv"), colClasses = list(character = "snpid"))[set == s]
  d <- file.path(TG, s); sp <- fread(file.path(d, paste0("chr1.leads2_", s, ".pval.txt")), colClasses = list(character = "snpid"))
  ns <- fread(file.path(d, paste0("chr1.leads2_", s, ".nospa.pval.txt")), colClasses = list(character = "snpid"))
  w[, `:=`(spa = ifelse(grepl("tau", test), sp$taupval[match(snpid, sp$snpid)], sp$betapval[match(snpid, sp$snpid)]),
           nospa = ifelse(grepl("tau", test), ns$taupval[match(snpid, ns$snpid)], ns$betapval[match(snpid, ns$snpid)]),
           scan = ifelse(grepl("tau", test), taupval, betapval), wald = ifelse(grepl("tau", test), wald_taup, wald_betap))] }), fill = TRUE)
X[, r := wald / spa]
print(X[, .(n = .N, rerun_eq_scan = sum(signif(spa, 3) == signif(scan, 3)), spa_eq_nospa = sum(signif(spa, 3) == signif(nospa, 3)),
            wald_within_10x = sum(r >= 0.1 & r <= 10), wald_gt_10x = sum(r > 10), wald_lt_0.1x = sum(r < 0.1)), by = .(set, test)])
cat("  top mean lead per set (SPA / no-SPA / Wald):\n")
print(X[grepl("mean", test), .SD[which.min(scan)], by = set][, .(set, snpid, spa = signif(spa, 3), nospa = signif(nospa, 3), wald = signif(wald, 3))])
cat("\n== 4. Related pairs (PI_HAT >= 0.1875) in each analytic sample: with the 2 women / without them\n")
for (s in c(sets$set, "ai_an_hipbmd")) { f <- file.path(O, paste0("rel_", s, ".genome")); if (!file.exists(f)) { cat(" ", s, ": no genome file\n"); next }
  g <- fread(f, colClasses = list(character = c("IID1", "IID2")))[PI_HAT >= 0.1875]
  cat(sprintf("  %-24s %d / %d\n", s, nrow(g), nrow(g[!IID1 %in% mm & !IID2 %in% mm]))) }

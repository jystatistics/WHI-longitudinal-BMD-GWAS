suppressMessages(library(data.table)); options(width = 220)
B <- file.path(Sys.getenv("WHI_DIR"), "10_Rebuild_v2"); O <- file.path(B, "wu_checks"); T <- file.path(O, "tmp37")
rf <- function(f) fread(f, header = FALSE, colClasses = "character", na.strings = "")
pl <- function(a) { out <- sub(".*--out ", "", a); rc <- system(paste("plink", a, "> /dev/null 2>&1"))
  if (rc != 0) { lg <- paste0(out, ".log"); cat("  PLINK ERROR:", if (file.exists(lg)) grep("Error", readLines(lg), value = TRUE) else "no log", "\n") }
  rc == 0 }
prune <- file.path(B, "prune_v5.prune.in")
mm <- readLines(file.path(O, "mismatch_iid.txt")); th <- readLines(file.path(O, "third_iid.txt"))
W <- data.table(IID = c(mm, th), kind = c(rep("copies look like different people", length(mm)), rep("whole-chromosome discordance", length(th))))
sets <- c("black_hipbmd", "black_clean_spinebmd", "hispanic_hipbmd", "hispanic_clean_spinebmd", "ai_an_hipbmd")
an <- rbindlist(lapply(sets, function(s) rf(file.path(O, paste0("an_", s, ".txt")))[, .(IID = V2, set = s)]))
an[, grp := fifelse(grepl("^black", set), "Black", fifelse(grepl("^hispanic", set), "Hispanic", "AI/AN"))]
g1 <- unique(an[, .(IID, grp)]); coh <- rf(file.path(B, "cohort_by_iid.txt"))[, .(IID = V1, cohort = V2)]
W[, grp := g1$grp[match(IID, g1$IID)]][is.na(grp), grp := "not analysed"]
W[, sets := vapply(IID, function(i) paste(an[IID == i, set], collapse = ", "), "")]
W[, label := sprintf("woman %d (%s; %s)", .I, grp, kind)]
cat("== Women checked\n"); print(W[, .(label, sets)])

v5f <- rf(file.path(B, "WHI_v5_r08.fam")); pgf <- rf(file.path(O, "pg.fam")); shf <- rf(file.path(O, "sh.fam"))
cat("records found: analysed file", sum(W$IID %in% v5f$V2), "| PAGE copies", sum(W$IID %in% pgf$V2), "| SHARE copies", sum(W$IID %in% shf$V2), "\n")
pl(sprintf("--bfile %s --extract %s --make-bed --out %s_v5", file.path(B, "WHI_v5_r08"), prune, T))
for (k in c("pg", "sh")) {
  x <- (if (k == "pg") pgf else shf)[V2 %in% W$IID]
  fwrite(x[, .(V1, V2)], paste0(T, "_k", k, ".txt"), sep = " ", col.names = FALSE)
  fwrite(x[, .(V1, V2, "COPY", paste0(V2, "_", k))], paste0(T, "_u", k, ".txt"), sep = " ", col.names = FALSE)
  pl(sprintf("--bfile %s --keep %s_k%s.txt --extract %s --make-bed --out %s_%s0", file.path(O, k), T, k, prune, T, k))
  pl(sprintf("--bfile %s_%s0 --update-ids %s_u%s.txt --make-bed --out %s_%s", T, k, T, k, T, k))
}
writeLines(paste0(T, c("_pg", "_sh")), paste0(T, "_ml.txt"))
ok <- pl(sprintf("--bfile %s_v5 --merge-list %s_ml.txt --make-bed --out %s_all", T, T, T))
if (!ok && file.exists(paste0(T, "_all-merge.missnp"))) {
  cat("  excluding", length(readLines(paste0(T, "_all-merge.missnp"))), "SNPs with allele conflicts and retrying\n")
  for (k in c("v5", "pg", "sh")) pl(sprintf("--bfile %s_%s --exclude %s_all-merge.missnp --make-bed --out %s_%sx", T, k, T, T, k))
  writeLines(paste0(T, c("_pgx", "_shx")), paste0(T, "_ml.txt"))
  ok <- pl(sprintf("--bfile %s_v5x --merge-list %s_ml.txt --make-bed --out %s_all", T, T, T))
}
if (!ok) stop("merge failed")
allf <- rf(paste0(T, "_all.fam")); cat("combined pruned file:", nrow(allf), "records,", length(readLines(paste0(T, "_all.bim"))), "SNPs\n")
R <- rbindlist(lapply(seq_len(nrow(W)), function(i) { w <- W$IID[i]
  data.table(woman = i, rec = c("analysed", "PAGE copy", "SHARE copy"), FID = c(v5f$V1[match(w, v5f$V2)], "COPY", "COPY"),
             IID = c(w, paste0(w, "_pg"), paste0(w, "_sh"))) }))
R <- R[IID %in% allf$V2]; fwrite(R[, .(FID, IID)], paste0(T, "_k9.txt"), sep = " ", col.names = FALSE)

## (a) direct comparison of the records on the pruned SNPs
pl(sprintf("--bfile %s_all --keep %s_k9.txt --recode A --out %s_raw", T, T, T))
raw <- fread(paste0(T, "_raw.raw"), colClasses = list(character = "IID"))
G <- as.matrix(raw[, -(1:6)]); rownames(G) <- raw$IID; s3 <- sub(":.*", "", colnames(G)) %in% c("6", "9", "17")
dis <- function(a, b, m) { ok <- m & !is.na(a) & !is.na(b); if (!any(ok)) return(NA_real_); round(mean(a[ok] != b[ok]), 4) }
cr <- function(a, m) round(mean(!is.na(a[m])), 4)
cat("\n== (a) Records compared directly on", ncol(G), "pruned SNPs (", sum(s3), "on chr6/9/17 )\n")
D <- list()
for (i in seq_len(nrow(W))) { r <- R[woman == i]; g <- function(k) G[r$IID[r$rec == k], ]
  cat(W$label[i], "\n"); for (k in r$rec) cat(sprintf("   call rate %-10s all other chr %.4f | chr6/9/17 %.4f\n", k, cr(g(k), !s3), cr(g(k), s3)))
  for (p in list(c("analysed", "PAGE copy"), c("analysed", "SHARE copy"), c("PAGE copy", "SHARE copy"))) if (all(p %in% r$rec)) {
    a <- dis(g(p[1]), g(p[2]), !s3); b <- dis(g(p[1]), g(p[2]), s3)
    D[[length(D) + 1]] <- data.table(woman = i, pair = paste(p, collapse = " vs "), other_chr = a, chr6_9_17 = b)
    cat(sprintf("   discordance %-24s other chr %.4f | chr6/9/17 %s\n", paste(p, collapse = " vs "), a, b)) } }
D <- rbindlist(D)

## (b) pairwise IBD among each woman's own records, and every record against all women in the genotype file
pl(sprintf("--bfile %s_all --freq --out %s_f", T, T))
pl(sprintf("--bfile %s_all --keep %s_k9.txt --read-freq %s_f.frq --genome --out %s_own", T, T, T, T))
go <- fread(paste0(T, "_own.genome"), colClasses = list(character = c("FID1", "IID1", "FID2", "IID2")))
go[, `:=`(w1 = R$woman[match(IID1, R$IID)], r1 = R$rec[match(IID1, R$IID)], w2 = R$woman[match(IID2, R$IID)], r2 = R$rec[match(IID2, R$IID)])]
cat("\n== (b1) IBD among each woman's own records (PI_HAT about 1 = same person, about 0 = unrelated)\n")
print(go[w1 == w2, .(woman = w1, pair = paste(r1, "vs", r2), PI_HAT = round(PI_HAT, 3), Z0 = round(Z0, 3), Z1 = round(Z1, 3))][order(woman)])
pl(sprintf("--bfile %s_all --read-freq %s_f.frq --genome --min 0.1875 --out %s_g", T, T, T))
g <- fread(paste0(T, "_g.genome"), colClasses = list(character = c("FID1", "IID1", "FID2", "IID2")))
cat("\n== (b2) Each record against all", nrow(allf), "records: pairs with PI_HAT >= 0.1875, other than the woman's own records\n")
M <- list()
for (j in seq_len(nrow(R))) { id <- R$IID[j]; own <- R[woman == R$woman[j], IID]
  x <- g[(IID1 == id & !IID2 %in% own) | (IID2 == id & !IID1 %in% own)]; x[, partner := ifelse(IID1 == id, IID2, IID1)]
  x[, cls := fifelse(PI_HAT >= 0.9, "same person", fifelse(PI_HAT >= 0.375, "first-degree-like", "second-degree-like"))]
  x[, pgrp := fifelse(partner %in% R$IID, "record of another checked woman", fifelse(partner %in% g1$IID, paste("analysed", g1$grp[match(partner, g1$IID)]), "not analysed"))]
  x[, pcoh := coh$cohort[match(partner, coh$IID)]]
  M[[j]] <- data.table(woman = R$woman[j], rec = R$rec[j], same_person = sum(x$cls == "same person"), first_degree = sum(x$cls == "first-degree-like"),
                       second_degree = sum(x$cls == "second-degree-like"), max_PI_HAT = if (nrow(x)) round(max(x$PI_HAT), 3) else NA_real_,
                       same_person_partner = if (any(x$cls == "same person")) paste(unique(paste0(x[cls == "same person", pgrp], " (", x[cls == "same person", pcoh], ")")), collapse = "; ") else "") }
M <- rbindlist(M); print(M)

## (c) ancestry PCs and heterozygosity of each record against the self-reported group
pl(sprintf("--bfile %s_all --pca 10 --out %s_pca", T, T)); pl(sprintf("--bfile %s_all --het --out %s_het", T, T))
pc <- fread(paste0(T, "_pca.eigenvec"), header = FALSE, colClasses = list(character = 1:2)); setnames(pc, c("FID", "IID", paste0("PC", 1:10)))
h <- fread(paste0(T, "_het.het"), colClasses = list(character = c("FID", "IID"))); pc[, F := h$F[match(IID, h$IID)]]
pc[, grp := g1$grp[match(IID, g1$IID)]]; ref <- pc[!is.na(grp) & !IID %in% R$IID]; v <- paste0("PC", 1:4)
st <- lapply(split(ref, ref$grp), function(x) { m <- as.matrix(x[, ..v]); list(mu = colMeans(m), S = cov(m), d = mahalanobis(m, colMeans(m), cov(m)), F = x$F, x = x) })
cat("\n== (c) Ancestry PCs 1-4 (Mahalanobis distance to each group's centre; percentile = share of that group's analysed women closer to their own centre) and heterozygosity F\n")
for (j in seq_len(nrow(R))) { y <- unlist(pc[IID == R$IID[j], ..v]); sg <- W$grp[R$woman[j]]
  dd <- sapply(st, function(s) mahalanobis(y, s$mu, s$S)); own <- if (sg %in% names(st)) st[[sg]] else NULL
  cat(sprintf("  woman %d %-10s PC1 %7.4f PC2 %7.4f | nearest group %-8s | own group (%s) distance percentile %s | F %.4f (own-group 1st/50th/99th pct %s)\n",
      R$woman[j], R$rec[j], y[1], y[2], names(which.min(dd)), sg,
      if (is.null(own)) "NA" else round(100 * mean(own$d <= mahalanobis(y, own$mu, own$S)), 1), pc[IID == R$IID[j], F],
      if (is.null(own)) "NA" else paste(round(quantile(own$F, c(.01, .5, .99)), 4), collapse = "/"))) }

## (d) third woman: call rates on chr6/9/17 in the genotype files TrajGWAS reads (all variants, not only pruned)
cat("\n== (d) Women with whole-chromosome discordance: call rate in trajgwas genotype files geno/chrN\n")
for (i in which(W$kind == "whole-chromosome discordance")) for (cc in c(6, 9, 17, 1)) {
  gf <- rf(file.path(B, "geno", paste0("chr", cc, ".fam"))); k <- gf[V2 == W$IID[i], .(V1, V2)]
  if (!nrow(k)) { cat("  woman", i, "chr", cc, ": not in geno file\n"); next }
  fwrite(k, paste0(T, "_k3.txt"), sep = " ", col.names = FALSE)
  if (pl(sprintf("--bfile %s --keep %s_k3.txt --missing --out %s_m3", file.path(B, "geno", paste0("chr", cc)), T, T))) {
    im <- fread(paste0(T, "_m3.imiss")); cat(sprintf("  woman %d chr%-2d (%s): %d of %d variants called (call rate %.4f)\n", i, cc,
      ifelse(cc == 1, "reference chromosome", "discordant chromosome"), im$N_GENO[1] - im$N_MISS[1], im$N_GENO[1], 1 - im$F_MISS[1])) } }

## verdicts (rule agreed with Dr. Wu's request: keep a woman only if the analysed record is confirmed; otherwise exclude)
cat("\n== Verdicts\n"); dec <- character(0)
for (i in seq_len(nrow(W))) { d <- D[woman == i]; m <- M[woman == i]
  src <- d[pair %in% c("analysed vs PAGE copy", "analysed vs SHARE copy")][which.min(other_chr)]
  srcrec <- sub("analysed vs ", "", src$pair); other <- setdiff(c("PAGE copy", "SHARE copy"), srcrec)
  if (W$kind[i] == "copies look like different people") {
    conf <- m[rec == other, same_person] > 0 && m[rec == srcrec, same_person] == 0
    v <- if (conf) "KEEP: the copy not used is another participant's sample, so the analysed copy is the woman's own" else
         "EXCLUDE: neither copy can be tied to the BMD record by genotype"
  } else {
    a <- R[woman == i & rec == "analysed", IID]; o <- R[woman == i & rec == other, IID]
    cr_a <- cr(G[a, ], s3); cr_o <- cr(G[o, ], s3); dsrc <- d[pair == src$pair, chr6_9_17]
    v <- if (cr_a < 0.1) "KEEP: the analysed record has no calls on chr6/9/17, so she adds no genotype information there" else
         if (cr_a >= 0.9 && cr_o < 0.1 && (is.na(dsrc) || dsrc < 0.05)) "KEEP: the discordance comes from missing calls in the copy not used; the analysed genotypes are complete and consistent" else
         "EXCLUDE: conflicting genotype calls on chr6/9/17"
  }
  cat(sprintf("  %s | analysed record = %s (discordance %.4f on other chromosomes) -> %s\n", W$label[i], srcrec, src$other_chr, v))
  dec <- c(dec, paste(W$kind[i], sub(":.*", "", v)))
}
writeLines(dec, file.path(O, "identity_verdicts.txt"))
unlink(Sys.glob(paste0(T, "_*")))

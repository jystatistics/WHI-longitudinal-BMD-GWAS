# 2026-12-02. Dr. Wu item 1 (+ item 3 ID matching). For each final WHI analysis set: rebuild the analysed women exactly as
# 07_trajgwas.jl does (alias -> unique IID/time -> PCs + cohort -> complete outcome/time/AGE/HEIGHTX/WEIGHTX -> in genotype fam),
# count related pairs among them (PLINK --genome on the PCA-pruned SNPs), and write an unrelated subset with a documented rule:
#   pairs with PI_HAT >= 0.1875 (second degree or closer); repeatedly drop the woman in the most such pairs; ties -> drop the woman
#   with fewer BMD visits; remaining ties -> lower position in the genotype file order.
# Writes (on OSC only): wu_checks/an_<set>.txt, unrel_<set>.txt, pheno_<set>_unrel.csv. Prints counts only.
suppressMessages(library(data.table))
R0 <- Sys.getenv("WU_R0", Sys.getenv("WHI_DIR")); B <- file.path(R0, "10_Rebuild_v2"); O <- file.path(B, "wu_checks")
dir.create(O, showWarnings = FALSE)
sets <- data.table(
  set = c("black_hipbmd", "black_clean_spinebmd", "hispanic_hipbmd", "hispanic_clean_spinebmd", "ai_an_hipbmd"),
  group = c("black", "black_clean", "hispanic", "hispanic_clean", "ai_an"),
  pheno = c(file.path(R0, "01_Black/pheno_black_hipbmd_data.csv"), file.path(B, "pheno_rebuild/out/01_Black/pheno_black_spinebmd_data.csv"),
            file.path(R0, "03_Hispanic/pheno_hispanic_hipbmd_data.csv"), file.path(B, "pheno_rebuild/out/03_Hispanic/pheno_hispanic_spinebmd_data.csv"),
            file.path(R0, "04_AI_AN/pheno_ai_hipbmd_data.csv")),
  outcome = c("hipbmd", "spinebmd", "hipbmd", "spinebmd", "hipbmd"),
  expect = c(1076, 1072, 589, 587, 118))
fam <- fread(file.path(B, "WHI_v5_r08.fam"), header = FALSE, colClasses = "character")[, .(FID = V1, IID = V2, ord = .I)]
pcs <- fread(file.path(B, "WHI_PCA_v5_r08.eigenvec"), header = FALSE, colClasses = list(character = 1:2))$V2
coh <- fread(file.path(B, "cohort_by_iid.txt"), header = FALSE, colClasses = "character")[, .(IID = V1, cohort = V2)]
al  <- fread(file.path(B, "alias_all.txt"), header = FALSE, colClasses = "character"); amap <- setNames(al$V2, al$V1)
resolve <- function(id) { for (k in 1:5) { j <- !is.na(amap[id]); if (!any(j)) break; id[j] <- amap[id[j]] }; id }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
cat("genotype file women:", nrow(fam), "| unique IIDs:", uniqueN(fam$IID), "| PCA women:", length(pcs), "| cohort file women:", nrow(coh),
    "| alias entries:", nrow(al), "\n")
cat("PCA IIDs all in fam:", all(pcs %in% fam$IID), "| cohort IIDs all in fam:", all(coh$IID %in% fam$IID), "\n\n")
prune <- file.path(B, "prune_v5.prune.in"); if (!file.exists(prune)) stop("missing ", prune)
summ <- list()
for (r in seq_len(nrow(sets))) {
  s <- sets$set[r]; y <- sets$outcome[r]
  ph0 <- fread(sets$pheno[r], colClasses = list(character = "IID")); ph0[, rid := .I]
  if (any(grepl("^0", ph0$IID))) cat("  NOTE:", uniqueN(ph0$IID[grepl("^0", ph0$IID)]), "phenotype IDs start with 0\n")
  ph <- copy(ph0); n_alias <- sum(!is.na(amap[ph$IID])); ph[, IID := resolve(IID)]
  n_ids_raw <- uniqueN(ph0$IID); n_ids <- uniqueN(ph$IID)
  ph <- unique(ph, by = c("IID", "time"))
  no_geno <- setdiff(unique(ph$IID), fam$IID)
  ph <- ph[IID %in% pcs & IID %in% coh$IID]
  for (v in c(y, "time", "AGE", "HEIGHTX", "WEIGHTX")) set(ph, j = v, value = num(ph[[v]]))
  ph <- ph[complete.cases(ph[, c(y, "time", "AGE", "HEIGHTX", "WEIGHTX"), with = FALSE])]
  ph <- ph[IID %in% fam$IID]
  an <- fam[IID %in% ph$IID]; nv <- ph[, .N, by = IID]
  cat(sprintf("== %s: phenotype IDs %d (after alias %d; %d rows re-labelled); IDs without genotypes %d; analysed women %d (expected %d) %s, visits %d\n",
              s, n_ids_raw, n_ids, n_alias, length(no_geno), nrow(an), sets$expect[r], ifelse(nrow(an) == sets$expect[r], "OK", "MISMATCH"), nrow(ph)))
  fwrite(an[, .(FID, IID)], file.path(O, paste0("an_", s, ".txt")), sep = " ", col.names = FALSE)
  pre <- file.path(O, paste0("rel_", s))
  system(sprintf("plink --bfile %s --keep %s --extract %s --genome --min 0.05 --out %s > /dev/null 2>&1",
                 file.path(B, "WHI_v5_r08"), file.path(O, paste0("an_", s, ".txt")), prune, pre))
  g <- if (file.exists(paste0(pre, ".genome"))) fread(paste0(pre, ".genome"), colClasses = list(character = c("FID1", "IID1", "FID2", "IID2"))) else data.table()
  rel <- if (nrow(g)) g[PI_HAT >= 0.1875] else g
  if (nrow(rel)) {
    rel[, cls := fifelse(PI_HAT >= 0.9, "duplicate/MZ", fifelse(Z1 >= 0.75 & Z0 < 0.25, "parent-offspring",
                 fifelse(Z0 < 0.5 & Z2 >= 0.1, "full-sibling-like", "second-degree-like")))]
    rel <- merge(rel, coh, by.x = "IID1", by.y = "IID", all.x = TRUE); setnames(rel, "cohort", "c1")
    rel <- merge(rel, coh, by.x = "IID2", by.y = "IID", all.x = TRUE); setnames(rel, "cohort", "c2")
    rel[, cc := paste(pmin(c1, c2), pmax(c1, c2), sep = "-")]
    cat("  pairs PI_HAT >= 0.1875:", nrow(rel), "| women involved:", uniqueN(c(rel$IID1, rel$IID2)), "| max PI_HAT", round(max(rel$PI_HAT), 3),
        "| max Z2", round(max(rel$Z2), 3), "\n  by class:", paste(names(table(rel$cls)), table(rel$cls), sep = "=", collapse = ", "),
        "\n  mean Z0/Z1/Z2 by class:\n"); print(rel[, .(n = .N, Z0 = round(mean(Z0), 2), Z1 = round(mean(Z1), 2), Z2 = round(mean(Z2), 2), PI_HAT = round(mean(PI_HAT), 2)), by = cls])
    cat("  by sub-study pair:", paste(names(table(rel$cc)), table(rel$cc), sep = "=", collapse = ", "), "\n")
  } else cat("  pairs PI_HAT >= 0.1875: 0\n")
  if (nrow(g)) cat("  for reference, pairs PI_HAT 0.1-0.1875 (third degree or distant/admixture):", nrow(g[PI_HAT >= 0.1 & PI_HAT < 0.1875]), "\n")
  # greedy removal
  p <- if (nrow(rel)) rel[, .(a = IID1, b = IID2)] else data.table(a = character(), b = character())
  drop <- character()
  while (nrow(p)) {
    d <- data.table(IID = c(p$a, p$b))[, .N, by = IID]
    d[, nvis := nv$N[match(IID, nv$IID)]]; d[, ord := fam$ord[match(IID, fam$IID)]]
    setorder(d, -N, nvis, ord); w <- d$IID[1]; drop <- c(drop, w); p <- p[a != w & b != w]
  }
  keep_ids <- setdiff(an$IID, drop)
  fwrite(fam[IID %in% keep_ids, .(FID, IID)], file.path(O, paste0("unrel_", s, ".txt")), sep = " ", col.names = FALSE)
  # unrelated phenotype file = original rows (original IDs) whose resolved ID was not dropped
  ph0[, rIID := resolve(IID)]
  fwrite(ph0[!rIID %in% drop, !c("rid", "rIID")], file.path(O, paste0("pheno_", s, "_unrel.csv")))
  cat(sprintf("  unrelated subset: removed %d women (%d visits) -> %d women, %d visits\n\n", length(drop), sum(nv[IID %in% drop]$N),
              length(keep_ids), sum(nv[IID %in% keep_ids]$N)))
  summ[[s]] <- data.table(set = s, women = nrow(an), visits = nrow(ph), rel_pairs = nrow(rel), removed = length(drop), unrel_women = length(keep_ids))
}
S <- rbindlist(summ); print(S); fwrite(S, file.path(O, "relatedness_summary.csv"))
# whole genotype set: are any duplicates left? (rel_v5.genome was run with --min 0.3)
gv <- file.path(B, "rel_v5.genome")
if (file.exists(gv)) { g <- fread(gv); cat("\nAll 2,363 women (rel_v5.genome, PI_HAT >= 0.3): pairs", nrow(g), "| max PI_HAT", round(max(g$PI_HAT), 3),
  "| max Z2", round(max(g$Z2), 3), "| pairs PI_HAT >= 0.9:", sum(g$PI_HAT >= 0.9), "| pairs Z2 >= 0.5:", sum(g$Z2 >= 0.5), "\n") }

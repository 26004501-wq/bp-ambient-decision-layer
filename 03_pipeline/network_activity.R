# P3-A (v2): multi-omics network activity layer for the BP / AD / PSO arms.
#
# Question: the gene-level CCS asks whether a GENE claim survives two
# correctors. This layer asks the same question one level up: does the
# REGULON / PATHWAY activity that the gene belongs to survive the same two
# correctors, and do independent activity algorithms agree with each other?
#
# Tier 1 (stats input, differential activity): the project's own full-gene DE
#   statistics (ccs_input_<arm>_<corrector>.csv: lfc + padj) are converted to
#   t-like statistics t = sign(lfc) * qnorm(1 - padj/2) and fed to decoupleR:
#     mlm, ulm, and the wsum family (run_wsum returns THREE statistics per
#     source -- wsum, norm_wsum, corr_wsum -- so the method label is taken from
#     the returned `statistic` column; wsum permutations raised to times=1000
#     to lower the resolution floor of BH-adjusted permutation p-values).
#   Resources: PROGENy pathways (get_progeny top 500) and DoRothEA regulons
#   (get_dorothea, confidence A/B, >=10 targets).
#   Arms: BP pilot (Fibroblast1/Keratinocyte1), AD, PSO x {raw, DecontX, SoupX}.
# Tier 2 (matrix input, per-unit activity): BP full-cohort pseudobulk
#   (pb = raw, pb_dec = DecontX; skin Fibroblast/Keratinocyte units) scored with
#   decoupleR::run_gsva (gsva + ssgsea) and decoupleR::run_aucell.
#
# Outputs: TableS100 (differential activity), TableS101 (activity-level CCS +
# cross-method consensus), TableS102 (algorithm concordance), TableS103
# (per-unit scores). Seed 42 throughout; gene-level CCS tables untouched.

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(decoupleR)
})
set.seed(42)
root <- "D:/workbuddyUSB/2026-11-30-22-36-40/BP_scrna_project"
tab  <- file.path(root, "05_report/tables")
say  <- function(...) cat("[netact]", format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = " ")

## ---- resources -------------------------------------------------------------
# FIX(2026-12-17, audit v4 M4): read the versioned local cache first so the
# activity layer is reproducible offline. The cache files were written by
# fetch_progeny_dorothea.R with the SAME decoupleR calls and parameters
# (get_progeny(top=500), get_dorothea()); the online path is kept only as a
# fallback for regeneration. Filter (A/B confidence, >=10 targets) is applied
# identically after loading in both cases.
netdir <- file.path(root, "02_public_data", "network_resources")
progeny_rds <- file.path(netdir, "progeny_pathways.rds")
dorothea_rds <- file.path(netdir, "dorothea_regulons_decoupler.rds")
if (file.exists(progeny_rds)) {
  progeny <- as.data.table(readRDS(progeny_rds))
  say("PROGENy loaded from local cache:", progeny_rds)
} else {
  progeny <- as.data.table(get_progeny(organism = "human", top = 500))
  say("PROGENy fetched online (no local cache).")
}
setnames(progeny, c("source", "target", "weight", "p_value"))
if (file.exists(dorothea_rds)) {
  dorothea <- as.data.table(readRDS(dorothea_rds))
  say("DoRothEA loaded from local cache:", dorothea_rds)
} else {
  dorothea <- as.data.table(get_dorothea(organism = "human"))
  say("DoRothEA fetched online (no local cache).")
}
if (!"weight" %in% names(dorothea)) dorothea[, weight := 1]
dorothea <- dorothea[confidence %in% c("A", "B")]
keep_tf <- dorothea[, .(n_targets = .N), by = source][n_targets >= 10]$source
dorothea <- dorothea[source %in% keep_tf]
say("PROGENy pathways:", uniqueN(progeny$source), "| DoRothEA TFs (A/B, >=10 targets):",
    uniqueN(dorothea$source), "| interactions:", nrow(dorothea))

## ---- arm inventory ---------------------------------------------------------
arms <- list(
  list(disease = "BP",  lineage = "Fibroblast",   file = "ccs_input_Fibroblast1_%s.csv"),
  list(disease = "BP",  lineage = "Keratinocyte", file = "ccs_input_Keratinocyte1_%s.csv"),
  list(disease = "AD",  lineage = "Fibroblast",   file = "ccs_input_AD_fibroblast_%s.csv"),
  list(disease = "AD",  lineage = "Keratinocyte", file = "ccs_input_AD_keratinocyte_%s.csv"),
  list(disease = "PSO", lineage = "Fibroblast",   file = "ccs_input_PSO_fibroblast_%s.csv"),
  list(disease = "PSO", lineage = "Keratinocyte", file = "ccs_input_PSO_keratinocyte_%s.csv"))
correctors <- c("raw", "DecontX", "SoupX")

read_stats <- function(f) {
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  if (!"gene" %in% names(d)) return(NULL)
  lfc_col <- intersect(c("lfc", "log2FoldChange"), names(d))
  if (!length(lfc_col) || !"padj" %in% names(d)) return(NULL)
  setnames(d, lfc_col[1], "lfc")
  d <- d[!is.na(padj) & !is.na(lfc) & is.finite(lfc)]
  d[, tstat := sign(lfc) * qnorm(1 - pmin(padj, 1 - 1e-300) / 2)]
  d[!is.na(tstat) & is.finite(tstat)]
}

run_methods <- function(stat_mat, net, tag) {
  out <- list()
  calls <- list(
    mlm  = function() run_mlm(stat_mat, net, .source = "source", .target = "target", .mor = "weight"),
    ulm  = function() run_ulm(stat_mat, net, .source = "source", .target = "target", .mor = "weight"),
    wsum = function() run_wsum(stat_mat, net, .source = "source", .target = "target",
                               .mor = "weight", times = 1000, seed = 42))
  for (nm in names(calls)) {
    res <- try(calls[[nm]](), silent = TRUE)
    if (inherits(res, "try-error") || is.null(res)) {
      say("  ", tag, " ", nm, ": FAILED (", conditionMessage(attr(res, "condition")), ")"); next
    }
    r <- as.data.table(res)
    if (!nrow(r)) next
    if (!"statistic" %in% names(r)) r[, statistic := nm]
    out[[length(out) + 1]] <- r
  }
  rbindlist(out, fill = TRUE)
}

## ---- Tier 1 ----------------------------------------------------------------
rows <- list()
for (a in arms) {
  for (cor in correctors) {
    f <- file.path(tab, sprintf(a$file, cor))
    d <- read_stats(f)
    if (is.null(d) || nrow(d) < 500) { say("skip ", a$disease, " ", a$lineage, " ", cor); next }
    mat <- matrix(d$tstat, ncol = 1,
                  dimnames = list(d$gene, paste0(a$disease, "_", a$lineage, "_", cor)))
    for (net in list(list(name = "PROGENy", data = progeny),
                     list(name = "DoRothEA", data = dorothea))) {
      r <- run_methods(mat, net$data, paste(a$disease, a$lineage, cor, net$name))
      if (!is.null(r) && nrow(r)) {
        r[, `:=`(disease = a$disease, lineage = a$lineage, corrector = cor, resource = net$name)]
        rows[[length(rows) + 1]] <- r
      }
    }
    say(a$disease, " ", a$lineage, " ", cor, ": genes=", nrow(d))
  }
}
act <- rbindlist(rows, fill = TRUE)
if (!"score" %in% names(act)) stop("decoupleR output has no score column")
act[, method := statistic]
act[, padj := p.adjust(p_value, "BH"), by = .(disease, lineage, corrector, resource, method)]
stopifnot(!anyDuplicated(act[, .(disease, lineage, corrector, resource, method, source)]))
# FIX(2026-12-17, audit-v3 open item C): fwrite writes 15 significant
# digits; downstream TableS102 was computed from the in-memory full-precision
# scores, so 4/360 method pairs differed by up to 0.0029 when recomputed from
# the deposited TableS100. Reload after writing so every downstream table is
# computed from exactly the deposited bytes -> TableS100 <-> S102 invariant.
fwrite(act, file.path(tab, "TableS100_network_activity_differential.csv"))
act <- fread(file.path(tab, "TableS100_network_activity_differential.csv"))
say("TableS100 rows:", nrow(act), "| methods:", paste(sort(unique(act$method)), collapse = ","))

## ---- TableS101: activity-level CCS ----------------------------------------
sig <- act[!is.na(padj) & padj < 0.05]
wide <- dcast(sig, disease + lineage + resource + method + source ~ corrector,
              value.var = "source", fun.aggregate = length)
for (cc in correctors) if (!cc %in% names(wide)) wide[, (cc) := 0L]
wide[, `:=`(raw_sig = raw > 0, dx_sig = DecontX > 0, sx_sig = SoupX > 0)]
# FIX(2026-12-17, audit v4 M1): ccs_activity is a *corrector-retention* score
# and is only defined for units that reached raw significance. A step-0 unit
# (never raw-significant) must not carry ccs_activity 0.5/1.0, because that
# reads as "one/two correctors retained it" when in fact no raw hit existed --
# a direct violation of the project's "step-0 failure is not falsification"
# rule. Step-0 rows now get NA and the explicit step-0 verdict.
wide[, ccs_activity := fifelse(raw_sig,
                               (as.integer(dx_sig) + as.integer(sx_sig)) / 2,
                               NA_real_)]
wide[, verdict := fifelse(!raw_sig, "not-reproducible-at-step-0",
                  fifelse(!is.na(ccs_activity) & ccs_activity == 1, "robust",
                  fifelse(!is.na(ccs_activity) & ccs_activity == 0.5, "tool-specific", "erased")))]
# FIX(2026-12-17, audit v3 blocker): the consensus must be computed ONLY over
# raw-significant units. Previously units that were not raw-significant were
# pooled in and, because neither corrector "retained" them, fell through to
# "erased" -- which contradicts the project's own rule that step-0 failure is
# not falsification. Step-0 units are now counted separately.
cons <- wide[raw_sig == TRUE, .(n_methods = .N,
                 n_robust = sum(verdict == "robust"),
                 n_tool = sum(verdict == "tool-specific"),
                 n_erased = sum(verdict == "erased"),
                 consensus = fifelse(sum(verdict == "robust") >= 0.5 * .N, "robust",
                             fifelse(sum(verdict %in% c("robust", "tool-specific")) >= 0.5 * .N,
                                     "tool-dependent", "erased"))),
             by = .(disease, lineage, resource, source)]
# FIX(2026-12-17, audit v4 M2): report the step-0 denominator precisely.
# Two distinct quantities exist and the manuscript had conflated them:
#   (a) units with >=1 step-0 method  (wide[raw_sig==FALSE], 70 DoRothEA / 5 PROGENy)
#   (b) units with ALL methods step-0, i.e. truly excluded from consensus
#       (43 DoRothEA / 3 PROGENy)
# Only (b) is excluded from the consensus; units in (a) \ (b) still enter it
# via their raw-significant methods. Record both, and the per-unit step-0
# method count, so the manuscript can state the exact口径.
# (the exact "any step-0 method" and "all methods step-0" denominators are
# printed below; the first draft's uniqueN over disease+lineage+source was
# superseded because it omitted the resource key)
# per-unit count of step-0 methods, attached to every consensus row
n_step0_by_unit <- wide[, .(n_step0_methods = sum(!raw_sig)),
                         by = .(disease, lineage, resource, source)]
cons <- merge(cons, n_step0_by_unit, by = c("disease", "lineage", "resource", "source"),
              all.x = TRUE)
# keep every per-method row (including step-0 units) and mark the consensus
# explicitly; step-0 units get the step-0 label instead of being dropped
out101 <- merge(wide, cons, by = c("disease", "lineage", "resource", "source"),
                all.x = TRUE, suffixes = c("", "_consensus"))
out101[is.na(consensus), consensus := "not-reproducible-at-step-0"]
fwrite(out101, file.path(tab, "TableS101_network_activity_ccs.csv"))
say("TableS101 rows:", nrow(out101), "| consensus verdicts (raw-significant units only):")
print(cons[, .N, by = .(resource, consensus)][order(resource, -N)])
say("unique sources covered by the consensus:")
print(cons[, .(n_unique_sources = uniqueN(source)), by = resource])
# FIX(2026-12-17, audit v4 M2): distinguish "any step-0 method" from
# "step 0 in every method". Only the latter are fully excluded from the
# consensus; units with some step-0 methods can still qualify via other
# methods. Report both so the manuscript can quote the correct denominator.
step0_any <- wide[raw_sig == FALSE,
                  .(n_units_any_step0 = uniqueN(paste(disease, lineage, resource, source))),
                  by = resource]
step0_all <- wide[, .(n_raw_methods = sum(raw_sig), .N),
                  by = .(disease, lineage, resource, source)][
                    n_raw_methods == 0, .(n_units_all_step0 = .N), by = resource]
say("step-0 unit denominators (any method vs every method):")
print(merge(step0_any, step0_all, by = "resource", all = TRUE))
stopifnot(nrow(cons) == 198L)  # 165 DoRothEA + 33 PROGENy raw-significant units
fwrite(cons, file.path(tab, "TableS101b_activity_consensus_rawsig_only.csv"))

## ---- TableS102: algorithm concordance -------------------------------------
con <- list()
keys <- unique(act[, .(disease, lineage, corrector, resource)])
for (k in seq_len(nrow(keys))) {
  sub <- act[disease == keys[k]$disease & lineage == keys[k]$lineage &
             corrector == keys[k]$corrector & resource == keys[k]$resource]
  ms <- sort(unique(sub$method))
  if (length(ms) < 2) next
  w <- dcast(sub, source ~ method, value.var = "score")
  for (i in seq_len(length(ms) - 1)) for (j in (i + 1):length(ms)) {
    m1 <- ms[i]; m2 <- ms[j]
    ok <- complete.cases(w[[m1]], w[[m2]])
    if (sum(ok) < 10) next
    rho <- suppressWarnings(cor(w[[m1]][ok], w[[m2]][ok], method = "spearman"))
    s1 <- sub[method == m1 & !is.na(padj) & padj < 0.05]$source
    s2 <- sub[method == m2 & !is.na(padj) & padj < 0.05]$source
    jacc <- if (length(union(s1, s2))) length(intersect(s1, s2)) / length(union(s1, s2)) else NA_real_
    con[[length(con) + 1]] <- data.table(
      disease = keys[k]$disease, lineage = keys[k]$lineage,
      corrector = keys[k]$corrector, resource = keys[k]$resource,
      method_a = m1, method_b = m2, spearman_rho = round(rho, 4),
      n_sources = sum(ok), jaccard_significant = round(jacc, 4),
      n_sig_a = length(s1), n_sig_b = length(s2))
  }
}
con_dt <- rbindlist(con, fill = TRUE)
stopifnot(nrow(con_dt) > 0, !any(is.na(con_dt$spearman_rho)))
fwrite(con_dt, file.path(tab, "TableS102_network_algorithm_concordance.csv"))
say("TableS102 rows:", nrow(con_dt), "| method-pair summary:")
print(con_dt[, .(n_pairs = .N,
                 median_rho = round(median(spearman_rho), 3),
                 min_rho = round(min(spearman_rho), 3),
                 median_jaccard = round(median(jaccard_significant, na.rm = TRUE), 3)),
             by = .(resource, corrector)][order(resource, corrector)])

## ---- Tier 2: BP per-unit activity -----------------------------------------
pb <- readRDS(file.path(root, "04_results/full_cohort/qc2/pseudobulk_matrices.rds"))
keep <- grep("_skin\\|", colnames(pb$pb), value = TRUE)
keep <- keep[grepl("\\|(Fibroblast|Keratinocyte)$", keep)]
say("BP skin units (fib/ker):", length(keep))
if (length(keep) >= 6) {
  unit_rows <- list()
  nets <- list(PROGENy = progeny, DoRothEA = dorothea)
  for (arm in c("pb", "pb_dec")) {
    m <- as.matrix(pb[[arm]][, keep, drop = FALSE])
    m <- m[rowSums(m > 0) >= 5, , drop = FALSE]
    m <- log2(m + 1)
    for (nn in names(nets)) {
      net <- nets[[nn]]
      for (fn in c("gsva", "ssgsea")) {
        res <- try(run_gsva(m, net, .source = "source", .target = "target",
                            method = fn, verbose = FALSE), silent = TRUE)
        if (inherits(res, "try-error")) {
          say("  ", arm, " ", nn, " ", fn, ": FAILED (", conditionMessage(attr(res, "condition")), ")"); next
        }
        dt <- as.data.table(res)
        keep_cols <- intersect(c("source", "condition", "score"), names(dt))
        dt <- dt[, ..keep_cols]
        dt[, `:=`(arm = arm, method = fn, resource = nn)]
        unit_rows[[length(unit_rows) + 1]] <- dt
      }
      res <- try(run_aucell(m, net, .source = "source", .target = "target",
                            aucMaxRank = ceiling(0.05 * nrow(m)), nproc = 1, seed = 42),
                 silent = TRUE)
      if (!inherits(res, "try-error")) {
        dt <- as.data.table(res)
        keep_cols <- intersect(c("source", "condition", "score"), names(dt))
        dt <- dt[, ..keep_cols]
        dt[, `:=`(arm = arm, method = "aucell", resource = nn)]
        unit_rows[[length(unit_rows) + 1]] <- dt
      } else say("  ", arm, " ", nn, " aucell: FAILED (", conditionMessage(attr(res, "condition")), ")")
    }
  }
  units <- rbindlist(unit_rows, fill = TRUE)
  if (nrow(units)) {
    fwrite(units, file.path(tab, "TableS103_network_activity_unit_scores_bp.csv"))
    say("TableS103 rows:", nrow(units), "| methods:", paste(sort(unique(units$method)), collapse = ","))
  } else say("Tier 2 produced no rows")
} else say("too few BP skin units -- Tier 2 skipped")

say("DONE")

# Lane dcond (design round d089): the generated blocks of
# dev/dcond-findings.md. Reads the tables the other dcond scripts wrote
# and prints markdown between "<!-- BEGIN name -->" / "<!-- END name -->"
# markers, which are pasted into the findings verbatim.
# Run: Rscript dev/dcond-report.R > dev/dcond-out/report.md
rd <- function(p) utils::read.delim(p, stringsAsFactors = FALSE, quote = "",
                                    comment.char = "", na.strings = c("", "NA"))
md <- function(df) {
  df[] <- lapply(df, function(x) {
    x <- as.character(x)
    x[is.na(x)] <- ""
    gsub("|", "/", x, fixed = TRUE)
  })
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
block <- function(name, lines) {
  cat(sprintf("<!-- BEGIN %s -->\n", name))
  writeLines(lines)
  cat(sprintf("<!-- END %s -->\n\n", name))
}

# --- the scan and the classification --------------------------------------
scan <- readLines("dev/dcond-out/scan.txt")
cls <- rd("dev/design-d089/dcond-classify.tsv")
inv <- rd("dev/design-d089/dcond-inventory.tsv")
kind <- ifelse(grepl("^piece ", cls$class), "in a piece",
               ifelse(cls$class == "consumer", "consumer",
                      ifelse(grepl("^out:", cls$class), "out", "UNCLASSIFIED")))
out_reasons <- sort(table(cls$class[kind == "out"]), decreasing = TRUE)
block("scan", c(
  paste0("    ", grep("^(files parsed|top-level|candidates|unmapped|classified ids|RESULT)",
                      scan, value = TRUE)),
  "",
  md(data.frame(class = names(table(kind)), candidates = as.integer(table(kind)))),
  "",
  "Out-of-scope candidates by reason:",
  "",
  md(data.frame(reason = sub("^out: ", "", names(out_reasons)),
                candidates = as.integer(out_reasons)))))

block("inventory", md(data.frame(
  id = inv$id, piece = inv$piece, location = inv$location,
  members = inv$n_members, tests = inv$n_test_files,
  commit = paste(inv$commit, inv$commit_date),
  why = inv$commit_subject)))

block("inventory-detail", unlist(lapply(seq_len(nrow(inv)), function(i) {
  r <- inv[i, ]
  c(sprintf("- **%s %s** (`%s`, %s).", r$id, r$piece, r$primary, r$location),
    sprintf("  Trigger: %s.", r$trigger),
    sprintf("  Changes: %s.", r$changes),
    sprintf("  Stages: %s.", r$coords),
    sprintf("  Cost: %s. Test files naming a member: %d (%s).",
            r$cost, r$n_test_files, if (is.na(r$test_files)) "none" else r$test_files),
    sprintf("  Members: %s.", r$members),
    if (!is.na(r$extra) && nzchar(r$extra)) {
      sprintf("  Helpers the scan does not flag: %s.", r$extra)
    })
})))

# --- probes -----------------------------------------------------------------
if (file.exists("dev/dcond-out/coords-probe.txt")) {
  x <- readLines("dev/dcond-out/coords-probe.txt")
  a <- grep("BEGIN coords probe", x)
  b <- grep("END coords probe", x)
  block("coords-probe", paste0("    ", x[(a + 1L):(b - 1L)]))
}
if (file.exists("dev/dcond-out/axisgap-probe.txt")) {
  x <- readLines("dev/dcond-out/axisgap-probe.txt")
  block("axisgap-probe", paste0("    ", c(
    grep("^draws |largest fall", x, value = TRUE),
    substr(grep("^k = 1 warning", x, value = TRUE), 1L, 200L))))
}

# --- the instrument's control and pilot (dev/dcond-pilot.R) ----------------
if (file.exists("dev/dcond-out/pilot.txt")) {
  x <- readLines("dev/dcond-out/pilot.txt")
  keep <- grepl("^ *(system|natural|units|optimizer|design|jacobi_opt|jacobi_start|white_start|package) ", x) |
    grepl("^ *id ", x) | grepl("^[0-9] f[0-9]", x) | grepl("^f[0-9] seconds", x)
  block("pilot", paste0("    ", x[keep]))
}

# --- the coordinates map (dev/dcond-coords.R) -------------------------------
if (file.exists("dev/dcond-out/coords.md")) {
  x <- readLines("dev/dcond-out/coords.md")
  a <- grep("BEGIN coords-map", x)
  b <- grep("END coords-map", x)
  block("coords-map", x[(a + 1L):(b - 1L)])
}

# --- the scale measurement --------------------------------------------------
if (file.exists("dev/dcond-out/summary.txt")) {
  x <- readLines("dev/dcond-out/summary.txt")
  for (nm in c("totals", "systems", "classes", "resolve", "thresholds")) {
    a <- grep(paste0("^BEGIN ", nm, "( |$)"), x)
    b <- grep(paste0("^END ", nm, "( |$)"), x)
    if (length(a) && length(b)) {
      block(paste("scale", nm), paste0("    ", x[(a[1L] + 1L):(b[1L] - 1L)]))
    }
  }
}

# --- punch round 1: controls, the MEDIUM, route (b) restarts, harm checks ---
sect <- function(file, from, to, name) {
  if (!file.exists(file)) return(invisible(NULL))
  x <- readLines(file)
  a <- grep(from, x)
  b <- grep(to, x)
  if (length(a) && length(b)) {
    block(name, paste0("    ", x[(a[1L] + 1L):(b[1L] - 1L)]))
  }
}
sect("dev/dcond-out/instrument-check.txt", "^BEGIN partA", "^END partA",
     "instrument-A")
if (file.exists("dev/dcond-out/instrument-check.txt")) {
  x <- readLines("dev/dcond-out/instrument-check.txt")
  block("instrument-B", paste0("    ", grep("^directions", x, value = TRUE)))
}
if (file.exists("dev/dcond-out/instrument-check-B.tsv")) {
  B <- rd("dev/dcond-out/instrument-check-B.tsv")
  B <- B[B$k == ave(B$k, B$fit, B$system, FUN = max) |
           B$verdict != "resolved", ]
  block("instrument-B-small", md(B))
}
sect("dev/dcond-out/axisgap2.txt", "^BEGIN axisgap2", "^END axisgap2",
     "axisgap2")
sect("dev/dcond-out/routeb-restarts.txt", "^BEGIN routeb restarts",
     "^END routeb restarts", "routeb-restarts")
vf <- Sys.glob("dev/dcond-out/verify-*.tsv")
if (length(vf)) {
  V <- do.call(rbind, lapply(vf, rd))
  V <- V[!is.na(V$system), ]
  block("verify", c(
    sprintf(paste("directions checked %d (all systems checked of the harm",
                  "fits); truth from the AD Hessian %d, from",
                  "the objective %d, unknown %d; the verdict agrees with",
                  "the truth on %d, disagrees on %d"),
            nrow(V), sum(V$truth_from == "ad"),
            sum(V$truth_from == "objective"), sum(V$truth_verdict == "unknown"),
            sum(V$confirmed %in% TRUE), sum(V$confirmed %in% FALSE))))
}
sect("dev/dcond-out/harm.txt", "^BEGIN harm", "^END harm", "harm")
sect("dev/dcond-out/instrument-check.txt", "^BEGIN partC", "^END partC",
     "instrument-C")
qf <- Sys.glob("dev/dcond-out/quick-test-*.tsv")
if (length(qf)) {
  Q <- do.call(rbind, lapply(qf, rd))
  Q <- Q[!is.na(Q$system), ]
  smp <- if (file.exists("dev/dcond-out/quick-sample.log")) {
    readLines("dev/dcond-out/quick-sample.log")
  }
  bad <- Q[!(Q$agree %in% TRUE), ]
  block("quickcheck", c(paste0("    ", smp),
    sprintf(paste("    checked: %d quick-path directions of %d fits; the",
                  "full scan agrees within 25 percent on %d, disagrees on",
                  "%d, unmeasured %d; full-scan verdicts: %s"),
            nrow(Q), length(unique(Q$id)), sum(Q$agree %in% TRUE),
            sum(Q$agree %in% FALSE), sum(!is.finite(Q$c_full)),
            paste(names(table(Q$full_verdict)), table(Q$full_verdict),
                  sep = "=", collapse = " ")),
    "", if (nrow(bad)) md(bad) else "    (no disagreement)"))
}

# --- phase 1b: the join and the rules (dev/dcond-join-summary.R) -----------
if (file.exists("dev/dcond-out/join-summary.txt")) {
  for (nm in c("join totals", "join package", "join units", "join optimizer",
               "join counts", "rules", "redundancy")) {
    sect("dev/dcond-out/join-summary.txt", paste0("^BEGIN ", nm, "$"),
         paste0("^END ", nm, "$"), gsub(" ", "-", nm))
  }
}

# --- phase 1b punch round 1 (dev/dcond-join-mask.R, -extra-summary.R) ------
sect("dev/dcond-out/join-mask.txt", "^BEGIN mask$", "^END mask$", "mask")
for (nm in c("extra totals", "draws", "ablate", "minority")) {
  sect("dev/dcond-out/join-extra-summary.txt", paste0("^BEGIN ", nm, "$"),
       paste0("^END ", nm, "$"), gsub(" ", "-", nm))
}

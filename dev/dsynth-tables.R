# Lane dsynth (design round d089): the tables of dev/design-certification.md,
# generated from the lane's tables (no fit). From the worktree root:
#   Rscript dev/dsynth-tables.R
# Reads dev/design-d089/dsynth-{arms,cases,cost,se,retire-paths,
# retire-classes}.tsv and lane dcert's dcert-tiers-v2.tsv; writes
# dev/dsynth-out/tables.md, one block per table between
# "<!-- BEGIN name -->" and "<!-- END name -->" marks, each line at most 80
# columns. dev/dsynth-paste.R copies the blocks into the document.
setwd("C:/Users/adf44/source/r/frmtmb-wt-dsynth")
rd <- function(f) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE,
                             na.strings = c("NA", ""))
A <- rd("dev/design-d089/dsynth-arms2.tsv")
Cs <- rd("dev/design-d089/dsynth-cases2.tsv")
Co <- rd("dev/design-d089/dsynth-cost2.tsv")
Se <- rd("dev/design-d089/dsynth-se.tsv")
Rp <- rd("dev/design-d089/dsynth-retire-paths.tsv")
Rc <- rd("dev/design-d089/dsynth-retire-classes.tsv")
Tr <- rd("C:/Users/adf44/source/r/frmtmb-wt-dcert/dev/design-d089/dcert-tiers-v2.tsv")
out <- character(0)
blk <- function(name, lines) {
  w <- max(nchar(lines))
  if (w > 80) stop("table ", name, " is ", w, " columns wide")
  out <<- c(out, paste0("<!-- BEGIN ", name, " -->"), "```", lines, "```",
            paste0("<!-- END ", name, " -->"), "")
}
fmt <- function(df) {
  df[] <- lapply(df, function(x) ifelse(is.na(x), "", as.character(x)))
  w <- pmax(nchar(names(df)), vapply(df, function(x) max(nchar(x), 0L), 0L))
  line <- function(v) paste(mapply(function(s, n) formatC(s, width = n), v, w),
                            collapse = " ")
  c(line(names(df)), vapply(seq_len(nrow(df)), function(i)
    line(unlist(df[i, ])), ""))
}
Gt <- rd("dev/design-d089/dsynth-gate.tsv")
U <- do.call(rbind, lapply(list.files("dev/dsynth-out/seu", "[.]tsv$", full.names = TRUE),
  function(f) { y <- rd(f); y[] <- lapply(y, as.character)
    cn <- c("id", "k", "gap_m", "A_wrong", "A_pdHess", "B_outcome", "B_wcls", "B_over_frm")
    for (c in setdiff(cn, names(y))) y[[c]] <- NA
    y[, cn] }))
P16 <- do.call(rbind, lapply(list.files("dev/dsynth-out/policy", "[.]tsv$", full.names = TRUE),
  function(f) { y <- rd(f); y <- y[y$K == 16, ]; y[] <- lapply(y, as.character)
    y[, c("id", "k", "R_outcome")] }))
arm_lab <- c(B0 = "0.88.0", C = "C flat", G4 = "gate k=4", G8 = "gate k=8",
             G16 = "gate k=16", G16_ode = "+ODE k=16", G16_t3 = "noT4 k=16",
             G16_r = "k16 rep", S16 = "all k=16", W3 = "gate ss3w",
             L16 = "v1 k=16")
pick <- function(sample) {
  x <- A[A$sample == sample & A$arm %in% names(arm_lab), ]
  x <- x[match(names(arm_lab), x$arm), ]
  data.frame(arm = arm_lab[x$arm], ok = x$max_se, value = x$max_value,
             seu = x[["CORRECT-SEU-QUIET"]] + x[["CORRECT-SEU-WARNED"]],
             quiet = x[["CORRECT-QUIET"]] + x[["CORRECT-SEU-QUIET"]],
             shW = x[["SHORT-WARNED"]], shS = x[["SHORT-SILENT"]],
             seW = x[["SE-WRONG-WARNED"]], seS = x[["SE-WRONG-SILENT"]],
             notrun = x[["NOT-RUN"]],
             refus = x[["CORRECT-REFUSED"]] + x[["WRONG-REFUSED-RIGHTLY"]],
             beat = x[["REF-BEATEN"]], unsc = x[["UNSCORED"]],
             silent = x$silent_wrong, draws = x$draws, check.names = FALSE)
}
blk("arms-defect", fmt(pick("DEFECT draws 0-4")))
blk("arms-defect-noc", fmt(pick("DEFECT draws 0-4 without the centered-reference cases")))
blk("arms-norepro", fmt(pick("NOREPRO draw 0")))
ctl <- pick("CONTROL draw 0")
cmap <- c(B0 = NA, C = "C", G4 = "G4", G8 = "G8", G16 = "G16", G16_ode = "G16_ode",
          G16_t3 = "G16_t3", G16_r = "G16", S16 = "S16", W3 = "W3", L16 = "L16")
co <- Co[match(cmap[names(arm_lab)], Co$arm), ]
f2 <- function(v, d) ifelse(is.na(v), "", sprintf(paste0("%.", d, "f"), v))
ctl2 <- data.frame(arm = ctl$arm, quiet = ctl$quiet, warned = ctl$ok - ctl$quiet,
                   beaten = ctl$beat, draws = ctl$draws,
                   cost_sum = f2(co$summed, 2), cost_med = f2(co$median, 2),
                   cost_max = f2(co$max, 1), check.names = FALSE)
ctl2[1, c("cost_sum", "cost_med", "cost_max")] <- "1"
blk("arms-control", fmt(ctl2))
gc2 <- Co[grepl("gated", Co$arm), ]
blk("cost-gated", fmt(data.frame(arm = sub(" [(]all kinds[)]", "", gc2$arm),
  draws = gc2$draws, summed = f2(gc2$summed, 2), median = f2(gc2$median, 2),
  q1 = f2(gc2$q1, 2), q3 = f2(gc2$q3, 2), max = f2(gc2$max, 1))))
# the gate
gk <- as.data.frame.matrix(table(Gt$kind, factor(Gt$gate, c(TRUE, FALSE))))
blk("gate", fmt(data.frame(kind = rownames(gk), gated = gk[["TRUE"]],
  not_gated = gk[["FALSE"]], gated_with_ode = as.integer(table(Gt$kind, Gt$gate_all)[, "TRUE"]))))
gw <- Gt[Gt$gate, ]
gw$why2 <- ifelse(grepl("^family", gw$why), "T3/T4 family", gw$why)
gwt <- as.data.frame.matrix(table(reason = gw$why2, gw$kind))
blk("gate-why", fmt(data.frame(reason = rownames(gwt), gwt, row.names = NULL)))
# routes at the moved points
m <- merge(U, P16, by = c("id", "k"))
m <- m[grepl("^CORRECT", m$R_outcome), ]
rt <- do.call(rbind, lapply(split(m, m$id), function(x) data.frame(id = x$id[1],
  draws = nrow(x), A_wrong = sum(x$A_wrong %in% "TRUE"),
  A_notpd = sum(x$A_pdHess %in% "FALSE"),
  B = paste(names(table(x$B_outcome)), table(x$B_outcome), sep = " ", collapse = ", "),
  B_cost = sprintf("%.2f", stats::median(as.numeric(x$B_over_frm), na.rm = TRUE)))))
blk("routes", fmt(rt))
# per DEFECT case
cc <- data.frame(id = Cs$id, gate = ifelse(Cs$gate, "y", ""),
                 cen = ifelse(Cs$centered, "c", ""),
                 B0 = paste0(Cs$B0_ok, "/", Cs$B0_sil),
                 C = paste0(Cs$C_ok, "/", Cs$C_sil),
                 G4 = paste0(Cs$G4_ok, "/", Cs$G4_sil),
                 G16 = paste0(Cs$G16_ok, "/", Cs$G16_sil),
                 all16 = paste0(Cs$S16_ok, "/", Cs$S16_sil),
                 W3 = paste0(Cs$W3_ok, "/", Cs$W3_sil))
blk("cases", fmt(cc))
# SE run
se <- data.frame(id = Se$id, sw = ifelse(Se$switch, "yes", "no"),
                 baseline = Se$base, an_wrong = ifelse(Se$analysis_se_wrong,
                 "wrong", "right"), draws = Se$draws)
blk("se", fmt(se))
# retirement, paths not KEEP
rp <- Rp[Rp$fate != "KEEP", ]
blk("retire-paths", fmt(data.frame(group = rp$group, path = rp$path,
  lines = rp$lines_with_helpers, acted = ifelse(is.na(rp$acted), "", rp$acted),
  fate = rp$fate, round = rp$round)))
kp <- table(Rp$group[Rp$fate == "KEEP"])
blk("keep-paths", fmt(data.frame(group = names(kp), kept = as.integer(kp),
  paths = vapply(names(kp), function(g) {
    p <- Rp$path[Rp$group == g & Rp$fate == "KEEP"]
    s <- paste(sub("^frmtmb[.]latent::", "", p), collapse = ", ")
    if (nchar(s) > 60) paste0(substr(s, 1, 57), "...") else s
  }, ""))))
rc <- Rc[grepl("^RENAME|KEEP-SUB", Rc$fate), ]
blk("retire-classes", fmt(data.frame(class = rc$class,
  to = sub("^RENAME-frmtmb_", "", ifelse(rc$fate == "KEEP-SUB", "sub of cert_edge", rc$fate)),
  kind = ifelse(rc$type_change %in% c("TRUE", TRUE), paste0(substr(rc$kind, 1, 3), ">", substr(rc$new_kind, 1, 4)),
    substr(rc$kind, 1, 7)),
  wrong = sub(" .*", "", ifelse(is.na(rc$fired_defect_wrong), "-", rc$fired_defect_wrong)),
  right = sub(" .*", "", ifelse(is.na(rc$fired_defect_right), "-", rc$fired_defect_right)),
  control = sub(" .*", "", ifelse(is.na(rc$fired_control), "-", rc$fired_control)))))
kc <- Rc[Rc$fate == "KEEP", ]
blk("keep-classes", fmt(as.data.frame(table(scope = kc$scope), responseName = "kept")))
# tiers
tt <- as.data.frame.matrix(table(Tr$tier, Tr$kind))
tt$tier <- rownames(tt)
wr <- tapply(Tr$wrong > 0 & Tr$kind == "DEFECT", Tr$tier, sum)
si <- tapply(Tr$silent > 0 & Tr$kind == "DEFECT", Tr$tier, sum)
blk("tiers", fmt(data.frame(tier = tt$tier, CONTROL = tt$CONTROL,
  DEFECT = tt$DEFECT, NOREPRO = tt$NOREPRO, defect_wrong = wr[tt$tier],
  defect_silent = si[tt$tier])))
writeLines(out, "dev/dsynth-out/tables.md")
cat("DSYNTH TABLES DONE", sum(grepl("^<!-- BEGIN", out)), "blocks\n")

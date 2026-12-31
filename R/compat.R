# Feature compatibility registry.
#
# The package's worst historical defects were pairwise feature
# combinations that were accepted and then quietly ignored (rescor
# dropping cens(), profile misreading bounds). A guard that does not
# exist looks exactly like a guard that passed, so "no error" was never
# evidence of support. This registry makes the third state explicit:
# every pair is declared to work, declared to be refused, or declared
# untested. Nothing is silently assumed to work.
#
# The registry is declarative data, not the guards themselves. Wiring
# the guards to read from it is a later migration. Until then the tests
# in test-compat.R check the declarations against the real behavior for
# a sample of pairs, and check that every named feature still exists.

# ------------------------------------------------------ contributor seam
#
# A feature that does not live in this file contributes its own rows.
# The structured families went this way while they were still here, and
# it is what let them leave with their rules attached: the matrix covers
# a family in another package without R/compat.R knowing it exists.
#
# Contributions are APPENDED, and that is the only safe direction. Rules
# of equal specificity are resolved by position, later wins (see
# frmtmb_compat_rules_tbl()), so a contributed rule may override a core
# default and a core default can never silently override a contributed
# one.
#
# The container is created here and filled by the contributors. Every
# contributor is now an outside package, which registers in its own
# .onLoad(): by then every namespace is sealed, so the collation-order
# question a top-level call inside this package would raise does not
# arise.

frmtmb_compat_contrib <- new.env(parent = emptyenv())
frmtmb_compat_contrib$features <- list()
frmtmb_compat_contrib$rules <- list()

# The vocabulary is a hundred-odd data.frame rows glued together, and
# building it costs about 16 ms. It is read once per frm_compat() call
# and once per registration, and an extension that registers four
# addition terms used to pay four builds inside one .onLoad().
#
# The cache is validated against the contributed features it was built
# from rather than against a dirty flag, because a caller that restores
# `frmtmb_compat_contrib$features` directly - which the register tests
# do, to undo themselves - would leave a flag saying clean over a table
# that is not. A registration EXTENDS the cache with the rows it adds
# instead of dropping it: a registration reads the vocabulary before it
# writes to it, so dropping would give back the build it just saved.
frmtmb_compat_cache <- new.env(parent = emptyenv())
frmtmb_compat_cache$features <- NULL
frmtmb_compat_cache$tbl <- NULL

#' Keep a freshly built vocabulary, and return it.
#'
#' @noRd
compat_cache_store <- function(tbl) {
  frmtmb_compat_cache$features <- frmtmb_compat_contrib$features
  frmtmb_compat_cache$tbl <- tbl
  tbl
}

#' Carry the cache across a registration that has just added `add` to
#' `frmtmb_compat_contrib$features`, which stood at `before`.
#'
#' Contributed rows go last and duplicate display names are dropped
#' keeping the first, which is exactly what a rebuild would do with the
#' same rows, so the extended table is the table a rebuild returns.
#'
#' @noRd
compat_cache_extend <- function(add, before) {
  if (is.null(frmtmb_compat_cache$tbl) ||
        !identical(frmtmb_compat_cache$features, before)) {
    # the cache did not describe the vocabulary this registration read,
    # so there is nothing to carry forward and it is dropped rather
    # than extended with rows from another state
    frmtmb_compat_cache$features <- NULL
    frmtmb_compat_cache$tbl <- NULL
    return(invisible(NULL))
  }
  rows <- do.call(rbind, lapply(seq_along(add), function(i) {
    compat_feature_row(names(add)[[i]], unname(add[[i]]))
  }))
  out <- rbind(frmtmb_compat_cache$tbl, rows)
  out <- out[!duplicated(out$name), , drop = FALSE]
  rownames(out) <- NULL
  compat_cache_store(out)
  invisible(NULL)
}

#' Contribute to the compatibility matrix from another package
#'
#' [frm_compat()] answers what one feature does in the presence of
#' another, and it answers in three states: the pair works, the pair is
#' refused, or the pair is untested. A feature that lives outside
#' frmtmb has to be able to say the same things about itself, or the
#' matrix reports on part of the package and reads as if it reported on
#' all of it.
#'
#' `frmtmb_register_compat()` is that seam. Call it from the
#' contributing package's `.onLoad()`: by then every namespace is
#' sealed, so the collation-order question a top-level call would raise
#' does not arise. `compat_rule_builder()` is the accumulator the core's
#' own rules are written with, exported so that a contributed rule reads
#' the same as a core one.
#'
#' Contributions are APPENDED, which is the only safe direction. Rules
#' of equal specificity resolve later-wins, so a contributed rule may
#' override a core default and a core default can never silently
#' override a contributed one. Between packages, contributions resolve
#' in the order of the packages' names, so the table does not depend
#' on the order in which they were loaded.
#'
#' @section What registration refuses:
#' A rule side names a feature, a whole kind (`"kind:family"`), a named
#' group (`"group:cdf"`), or everything (`"*"`). A side that names none
#' of those matches no pair, and a rule that matches no pair is dropped
#' without a word: the contributing package's table then reads as
#' complete while covering less than it claims, which is the worst thing
#' a compatibility surface can do. So registration refuses it, naming
#' the rule, the spelling, and the nearest entry in the vocabulary when
#' one is close.
#'
#' The check runs against the vocabulary AFTER `features` is added, so a
#' package names its own new features freely in its own rules. It runs
#' at registration, which means `rules` is called once there: keep it a
#' pure builder that reads nothing but its own arguments.
#'
#' An addition term registered with [frmtmb_register_aterm()] is added
#' to the vocabulary for you, as `"<name>()"` of kind `"aterm"`. A
#' registered term the table cannot describe would be a gap by
#' construction, so the registrant is not asked to say it twice; saying
#' it anyway is a no-op. Register the term BEFORE the rules that name
#' it.
#'
#' @section Rows a family has already declared:
#' `compat_aterm_rules()` writes the addition-term refusals out of
#' `frmtmb_family(accepts_aterms =)` instead of asking for them twice. A
#' term outside a family's allow-list is refused BY NAME at frame
#' assembly, so `untested` was never the right answer for that cell:
#' nothing is missing, the guard exists and the reason is the
#' declaration. Feed it the families the package supplies, and hand it
#' the rows written by hand so that it defers to them:
#'
#' ```r
#' hand <- b$rules()
#' rbind(hand,
#'       compat_aterm_rules(list(wiener = c("dec", "vint", "weights")),
#'                          hand))
#' ```
#'
#' A pair `existing` already names on both sides is skipped, note and
#' all, so the derivation adds cells rather than replacing them. What is
#' derived is only the refusal: a family that ACCEPTS a term has said
#' nothing about whether the pair works, and `untested` stays the honest
#' answer there until somebody runs it.
#'
#' @section Status vocabulary:
#' Every rule declares one of three states, and the third is the reason
#' the registry exists: a guard that does not exist looks exactly like a
#' guard that passed, so "no error" was never evidence of support.
#' \describe{
#'   \item{`"works"`}{The pair is supported and exercised by a test.}
#'   \item{`"refused"`}{The pair is rejected with a message. Say in the
#'     note what the user should do instead.}
#'   \item{`"untested"`}{Nothing is known. Neither a promise nor a
#'     refusal.}
#' }
#'
#' @section What a refused row promises:
#' A `refused` row is a statement about what the code DOES, not a note
#' about what a reader should avoid. The exact promise is: **a refused
#' row is enforced wherever the enforcing code can see the feature, and
#' that code says what it can see.** A row that says `refused` while a
#' guard that could have seen the feature lets the pair run is a defect
#' of the same size as a missing guard.
#'
#' The qualification is not a hedge, it is where the two kinds of
#' enforcement differ. Most of core's refusals are hand-written guards
#' that the row describes, raised where the frame is assembled or where
#' the method is called; those see everything, so for them the promise
#' is unqualified. The other kind is enforced by CONSULTING this
#' registry at the point of use: the caller queries the rows naming its
#' own feature, decides whether the model in front of it uses the other
#' side, and raises with the registered note verbatim. Deciding that is
#' the hard half, because what identifies a feature in a model is
#' usually its POSITION in the formula, which the parser owns.
#'
#' `frmtmb.sample::frm_sample()` is the first caller of that kind and is
#' worth reading as the worked example. It queries the rows whose
#' feature is `frm_sample` and whose status is `refused` before it tapes
#' anything, so a package that owns a model the sampler cannot run
#' declares one row and needs no code in the sampler; `frmtmb.ode` does
#' exactly that. It also documents the rows it cannot decide, and warns
#' rather than refusing on those, because a check that fires on a
#' correct model is worse than no check. So a registrant who needs a
#' refusal ENFORCED rather than only reported should read the caller's
#' own documentation and confirm the caller can see the feature; a row
#' the caller cannot see is still true, and is still reported by
#' [frm_compat()], but it will not stop anything.
#'
#' @param features Named character vector mapping a feature's DISPLAY
#'   name to its kind: `c("hmm" = "structure")`, `c("dec()" = "aterm")`.
#'   The display name is how the feature is written in a formula or a
#'   call, parentheses included for a callable one; the kind groups it
#'   in the printed matrix and decides which kind-level rules reach it,
#'   and is one of `"family"`, `"covstruct"`, `"aterm"`, `"special"`,
#'   `"autocor"`, `"mode"`, `"structure"`, `"method"`, `"grammar"`.
#'   A name the registry already carries under the same kind is a no-op,
#'   so a reload is not an error and neither is declaring an addition
#'   term that [frmtmb_register_aterm()] has already declared for you.
#' @param rules A FUNCTION of no arguments returning a rule data frame,
#'   not the data frame itself, so that contributed rules are built on
#'   demand exactly as the core ones are. Build the frame with
#'   `compat_rule_builder()`: it returns a list of two functions, `r(a,
#'   b, status, note, override = FALSE)` to record one rule and
#'   `rules()` to return the accumulated frame. `a` and `b` are display
#'   names, `"*"` matches every feature, and `override = TRUE` says the
#'   rule beats a more specific one rather than losing to it.
#' @param expects Character vector of feature names the rules refer to
#'   but this package does not supply, because another package does.
#'   They are exempt from the check below and are NOT added to the
#'   vocabulary: a rule naming one of them lies dormant until the
#'   package that owns the feature is loaded, which is what makes the
#'   rule true. Use it for that and nothing else. A feature in the table
#'   that nothing implements is the failure the registry exists to
#'   prevent.
#'
#'   A name the vocabulary already holds is refused, because the
#'   declaration then exempts nothing: give it a kind in `features =`,
#'   or drop it. A name still unresolved when [frm_compat()] is called
#'   is reported there, in the `unresolved` attribute the print method
#'   shows, so a rule waiting for a package that never arrives is
#'   visible rather than silent. That is what makes a misspelling
#'   inside `expects` findable: the check here cannot catch one, since
#'   the whole point is that the owner is absent.
#'
#'   The near-miss guess in a refusal is searched over the vocabulary
#'   only, never over `expects`, so a misspelling of an expected name
#'   is refused without a suggestion. Pointing at a feature that is not
#'   in the session would be its own confusion.
#' @param accepts For `compat_aterm_rules()`: a named list mapping a
#'   family's DISPLAY name to what that family accepts. An element is a
#'   family object, a character vector of addition-term names without
#'   parentheses (the vocabulary `frmtmb_family(accepts_aterms =)` is
#'   written in), or `NULL` for a family that declares no allow-list and
#'   so has nothing to derive from.
#' @param existing For `compat_aterm_rules()`: the rules written by hand,
#'   so that the derivation defers to them. A pair named on both sides
#'   there is left alone, note and all. `NULL` defers to nothing.
#' @return `NULL`, invisibly. Called for the registration.
#'   `compat_rule_builder()` returns a list with elements `r` and
#'   `rules`. `compat_aterm_rules()` returns a rule data frame, ready to
#'   `rbind()` with one.
#' @seealso [frm_compat()] for the matrix these fill,
#'   [frmtmb_family()] and [frmtmb_structure()] for the family-side
#'   seams a contributor usually registers alongside these, and
#'   `vignette("compatibility")`
#' @examples
#' # what a contributing package's .onLoad() does
#' contribute <- function() {
#'   b <- compat_rule_builder()
#'   b$r("wiener", "cens()", "refused",
#'       "The family supplies no cdf, so there is no CDF to censor with.")
#'   b$r("wiener", "*", "untested",
#'       "Not exercised outside this package's own suite.")
#'   b$r("wiener", "hmm", "untested",
#'       "Another package's feature, so the rule waits for it.")
#'   frmtmb_register_compat(features = c("wiener" = "family"),
#'                          rules = b$rules, expects = "hmm")
#' }
#' # the accumulator on its own, which is all a rule set is
#' b <- compat_rule_builder()
#' b$r("dec()", "trials()", "refused", "Different response shapes.")
#' b$rules()
#' @export
frmtmb_register_compat <- function(features = NULL, rules = NULL,
                                   expects = character(0)) {
  arg <- "frmtmb_register_compat()"
  who <- compat_registrant(parent.frame())
  owner <- compat_registrant_name(parent.frame())
  # Assembled once and passed down. It costs tens of milliseconds, and
  # every millisecond here is on the load time of the package that
  # registers.
  known <- frmtmb_compat_features_tbl()
  add <- compat_new_features(features, paste0(arg, " features ="), known)
  if (!is.character(expects) || anyNA(expects)) {
    frm_stop("frmtmb_register_compat(expects =) names the features a rule ",
             "refers to but this package does not supply, as a character ",
             "vector, and got ", arg_desc(expects), call. = FALSE)
  }
  # expects = exempts a name from the resolvability check. A name this
  # same call supplies is a contradiction and is refused. A name the
  # session already holds from ANOTHER package is an expectation that
  # was met before this package spoke, which is exactly what happens
  here <- intersect(expects, names(features))
  if (length(here)) {
    frm_stop("frmtmb_register_compat(expects =) names '", here[[1L]],
             "', and this very call supplies that feature, so the ",
             "declaration exempts nothing. expects = is for a feature ",
             "another package supplies, whether or not this session has it. ",
             "Drop it, or give it a kind in features = if this package ",
             "supplies it.", call. = FALSE)
  }
  if (!is.null(rules)) {
    if (!is.function(rules)) {
      frm_stop("frmtmb_register_compat(rules =) takes a FUNCTION of no ",
               "arguments returning a rule data frame, not the frame ",
               "itself, so that a contributed rule is built on demand ",
               "exactly as a core one is. Got ", arg_desc(rules),
               call. = FALSE)
    }
    # rules() is called HERE now, at registration, so a builder that
    # throws takes down the registrant's .onLoad(). It used to run
    # lazily inside frm_compat(). Raw, the error arrives out of
    # loadNamespace() with nothing naming the argument that called it.
    df <- tryCatch(rules(), error = function(e) {
      frm_stop(arg, " called the rules = builder", who,
               " and it failed, which stops the whole registration: the ",
               "builder runs once at registration so that a rule naming ",
               "nothing is refused here rather than dropped later, so it ",
               "must read nothing but its own arguments. It said: ",
               conditionMessage(e), call. = FALSE)
    })
    compat_check_rules(df, unique(c(known$name, names(features))),
                       expects, arg)
  }
  # Nothing is committed until every rule has resolved, so a refused
  # registration leaves the vocabulary as it found it rather than half
  # filled with the features of a rule set that never took.
  if (length(add)) {
    before <- frmtmb_compat_contrib$features
    frmtmb_compat_contrib$features <- c(before, list(add))
    compat_cache_extend(add, before)
  }
  if (!is.null(rules)) {
    # the owner orders the contributions (frmtmb_compat_rules_tbl())
    attr(rules, "frmtmb_package") <- owner %||% ""
    frmtmb_compat_contrib$rules <-
      c(frmtmb_compat_contrib$rules, list(rules))
  }
  invisible(NULL)
}

#' The kinds a feature may carry.
#'
#' A closed set, because the kind is what decides which kind-level rules
#' reach a feature. A novel kind would put its feature outside every one
#' of them and leave it with the bare `* x *` default against the whole
#' package, which is a vocabulary entry that says nothing.
#'
#' @noRd
frmtmb_compat_kinds <- c("family", "covstruct", "aterm", "special",
                         "autocor", "mode", "structure", "method",
                         "grammar")

#' The package a registration came from, as a clause to drop into a
#' message, or "" when the caller is not a package.
#'
#' Registration runs from a contributor's `.onLoad()`, so a failure
#' arrives out of `loadNamespace()` where the user has no call stack to
#' read. Naming the package is the only thing that says whose load it
#' was.
#'
#' @noRd
compat_registrant <- function(env) {
  top <- topenv(env)
  if (!isNamespace(top)) return("")
  nm <- environmentName(top)
  if (!nzchar(nm) || identical(nm, "frmtmb")) return("")
  paste0(" that ", nm, " gave it")
}

#' `a` or `an` before a quoted kind.
#'
#' Two of the nine kinds begin with a vowel, and "as a 'aterm' feature"
#' is the sort of thing a registrant reads once and then mistrusts the
#' rest of the message for.
#'
#' @noRd
compat_kind_article <- function(kind) {
  paste0(if (grepl("^[aeiou]", kind)) "an" else "a", " '", kind, "'")
}

#' Validate a contributed `features` vector and return the entries the
#' vocabulary does not already hold.
#'
#' A name the registry already carries under the SAME kind is a no-op
#' rather than an error: reloading the contributing package does it, and
#' so does a package that declares an addition term
#' `frmtmb_register_aterm()` has already declared on its behalf. Two
#' kinds for one name is an error, because only one of them can be true.
#'
#' @noRd
compat_new_features <- function(features, arg,
                                known = frmtmb_compat_features_tbl()) {
  if (is.null(features) || !length(features)) return(NULL)
  if (!is.character(features) || anyNA(features) ||
      is.null(names(features)) || anyNA(names(features)) ||
      !all(nzchar(names(features))) || !all(nzchar(features))) {
    frm_stop(arg, " maps each feature's DISPLAY name to its kind, as a ",
             "named character vector with no empty entry on either side: ",
             "c(\"wiener\" = \"family\", \"dec()\" = \"aterm\"). Got ",
             arg_desc(features), call. = FALSE)
  }
  bad <- setdiff(unname(features), frmtmb_compat_kinds)
  if (length(bad)) {
    frm_stop(arg, " gives a feature the kind '", bad[[1L]],
             "', and the registry has no such kind. A kind is one of: ",
             paste(frmtmb_compat_kinds, collapse = ", "),
             ". It is what decides which pairs the feature is asked about.",
             call. = FALSE)
  }
  # A name repeated inside ONE call is the cross-call clash below, one
  # scope inward: dropping the second entry accepts a declaration that
  # does nothing and says nothing, which is the defect this whole seam
  # exists to refuse. A repeat under the SAME kind is the harmless half
  # and stays silent, because a rule set may spell a term out that
  # frmtmb_register_aterm() already declared.
  dup <- duplicated(names(features))
  if (any(dup)) {
    first <- match(names(features), names(features))
    bad <- which(dup & unname(features) != unname(features)[first])
    if (length(bad)) {
      i <- bad[[1L]]
      frm_stop(arg, " registers '", names(features)[[i]], "' as ",
               compat_kind_article(unname(features)[[i]]), " feature, and ",
               "the same call already gives that name the kind '",
               unname(features)[[first[[i]]]],
               "'. One display name carries one kind.", call. = FALSE)
    }
    features <- features[!dup]
  }
  hit <- match(names(features), known$name)
  clash <- which(!is.na(hit) & known$kind[hit] != unname(features))
  if (length(clash)) {
    i <- clash[[1L]]
    frm_stop(arg, " registers '", names(features)[[i]], "' as ",
             compat_kind_article(unname(features)[[i]]), " feature, and ",
             "the registry already holds that name under the kind '",
             known$kind[[hit[[i]]]],
             "'. One display name carries one kind.", call. = FALSE)
  }
  out <- features[is.na(hit)]
  if (length(out)) out else NULL
}

#' The vocabulary entry for an addition term registered through
#' `frmtmb_register_aterm()`.
#'
#' A registered term that `frm_compat()` cannot describe is a gap by
#' construction: `frm()` would accept a term the table refuses to answer
#' about. Contributing the entry here is what makes forgetting it
#' impossible.
#'
#' @noRd
compat_new_aterm_feature <- function(name) {
  display <- paste0(name, "()")
  # Built once here and handed down, so the collision check and the
  # feature add share one pass over the vocabulary instead of two.
  known <- frmtmb_compat_features_tbl()
  hit <- match(display, known$name)
  if (!is.na(hit) && !identical(known$kind[[hit]], "aterm")) {
    # The generic "one display name carries one kind" is true but says
    # nothing to a term author. The collision is a grammar fact: s() is
    # a smooth, so `y | s(col) ~ x` would give one spelling two
    # meanings in one formula.
    frm_stop("frmtmb_register_aterm() cannot register '", name,
             "', because '", display, "' already means something else in a ",
             "formula: the compatibility vocabulary holds it as ",
             compat_kind_article(known$kind[[hit]]), " feature. A formula ",
             "writing ", display, " could not say which was meant, so ",
             "nothing has been registered. Choose another name.",
             call. = FALSE)
  }
  add <- compat_new_features(stats::setNames("aterm", display),
                             "frmtmb_register_aterm()", known)
  if (length(add)) {
    before <- frmtmb_compat_contrib$features
    frmtmb_compat_contrib$features <- c(before, list(add))
    compat_cache_extend(add, before)
  }
  invisible(NULL)
}

#' Refuse a contributed rule the registry cannot resolve.
#'
#' A rule side that names nothing matches no pair and is dropped in
#' silence, so the contributing package's table looks complete while
#' covering less than it claims. Refusing at registration is the whole
#' point: the alternative is finding out a release later, which is how
#' two wiener rows were lost for a release.
#'
#' `vocab` is the display names the rules may use: the registry's own
#' plus the features this registration is adding, so a package may name
#' its own. A feature
#' another package supplies is named in `expects` instead, because
#' adding it here would put a feature in the table that nothing
#' implements.
#'
#' @noRd
compat_check_rules <- function(df, vocab, expects, arg) {
  cols <- c("feature_a", "feature_b", "status", "note")
  # The columns are read as patterns and statuses, so a frame carrying
  # factors or numbers is refused here rather than deep inside
  # startsWith() with a message about the wrong thing.
  chr <- function(z) is.character(z) && !anyNA(z)
  if (!is.data.frame(df) || !all(cols %in% names(df)) ||
      !chr(df$feature_a) || !chr(df$feature_b) || !chr(df$status)) {
    frm_stop(arg, " must return a data frame carrying feature_a, ",
             "feature_b, status and note. Build it with ",
             "compat_rule_builder(): its r() records one rule and its ",
             "rules() returns the frame. Got ", arg_desc(df), call. = FALSE)
  }
  if (!nrow(df)) return(invisible(NULL))
  known <- c(vocab, expects)
  for (k in seq_len(nrow(df))) {
    lbl <- paste0("`", df$feature_a[[k]], " x ", df$feature_b[[k]], "`")
    for (pat in c(df$feature_a[[k]], df$feature_b[[k]])) {
      if (identical(pat, "*")) next
      if (startsWith(pat, "kind:")) {
        if (!substring(pat, 6L) %in% frmtmb_compat_kinds) {
          frm_stop(arg, ": the rule ", lbl, " matches on '", pat,
                   "', and there is no such kind of feature. The kinds ",
                   "are: ", paste(frmtmb_compat_kinds, collapse = ", "),
                   ".", call. = FALSE)
        }
      } else if (startsWith(pat, "group:")) {
        if (!substring(pat, 7L) %in% names(frmtmb_compat_groups_lst)) {
          frm_stop(arg, ": the rule ", lbl, " matches on '", pat,
                   "', and the registry has no such feature group. The ",
                   "groups are: ",
                   paste(names(frmtmb_compat_groups_lst), collapse = ", "),
                   ".", call. = FALSE)
        }
      } else if (!pat %in% known) {
        frm_stop(arg, ": the rule ", lbl, " names '", pat, "', and the ",
                 "registry has no such feature, so the rule would match no ",
                 "pair and be dropped without a word.",
                 compat_near_feature(pat, vocab),
                 " Give the feature a kind in features = if this package ",
                 "supplies it, or name it in expects = if another package ",
                 "does. frm_compat_features() lists the vocabulary.",
                 call. = FALSE)
      }
    }
    if (df$feature_a[[k]] == df$feature_b[[k]] &&
          compat_spec(df$feature_a[[k]]) == 3L) {
      frm_stop(arg, ": the rule ", lbl, " names one feature on both sides. ",
               "The resolved table holds unordered pairs of DISTINCT ",
               "features, so this matches no pair either. State it in the ",
               "note of a rule against something the feature really meets.",
               call. = FALSE)
    }
    if (!df$status[[k]] %in% frmtmb_compat_statuses) {
      frm_stop(arg, ": the rule ", lbl, " declares the status '",
               df$status[[k]], "', which is not one of: ",
               paste(frmtmb_compat_statuses, collapse = ", "),
               ". The last of them is the point of the registry: an absent ",
               "guard and a passing guard look the same from outside.",
               call. = FALSE)
    }
  }
  invisible(NULL)
}

#' The vocabulary entry a misspelling was probably aiming at, as a
#' sentence to append to the refusal, or "" when nothing is close.
#'
#' The commonest miss is the parentheses: a display name carries them
#' for a callable feature and not otherwise, so `mixture()` for
#' `mixture` is the shape to expect. Those are matched exactly, and
#' anything else falls to an approximate match kept deliberately tight,
#' because a confident wrong suggestion costs more than none.
#'
#' @noRd
compat_near_feature <- function(bad, known) {
  # The parenthesis test runs BOTH directions. The first two terms
  # catch `bad` carrying parentheses the entry does not; the third
  # catches `bad` missing them, which used to fall through to agrep()
  # and be answered confidently and wrongly: for `se`, agrep ranked
  # `us` (one edit) above `se()` (two), so a misspelled addition term
  # was pointed at an unstructured covariance.
  hit <- known[known == sub("\\(\\)$", "", bad) |
                 paste0(known, "()") == bad |
                 known == paste0(bad, "()")]
  if (!length(hit)) {
    cand <- agrep(bad, known, max.distance = 0.2, value = TRUE,
                  ignore.case = TRUE)
    if (length(cand)) {
      d <- utils::adist(bad, cand, ignore.case = TRUE)[1L, ]
      hit <- cand[d <= 2L][order(d[d <= 2L])]
    }
  }
  if (length(hit)) paste0(" Did you mean '", hit[[1L]], "'?") else ""
}

#' @rdname frmtmb_register_compat
#' @export
compat_rule_builder <- function() {
  acc <- new.env(parent = emptyenv())
  acc$rows <- list()
  list(
    r = function(a, b, status, note, override = FALSE) {
      acc$rows[[length(acc$rows) + 1L]] <- data.frame(
        feature_a = a, feature_b = b, status = status, note = note,
        override = override, stringsAsFactors = FALSE)
      invisible(NULL)
    },
    rules = function() {
      out <- do.call(rbind, acc$rows)
      rownames(out) <- NULL
      out
    }
  )
}

#' @rdname frmtmb_register_compat
#' @export
compat_aterm_rules <- function(accepts, existing = NULL) {
  arg <- "compat_aterm_rules(accepts =)"
  if (!is.list(accepts) || is.object(accepts) || !length(accepts) ||
        is.null(names(accepts)) || anyNA(names(accepts)) ||
        !all(nzchar(names(accepts)))) {
    frm_stop(arg, " maps a family's DISPLAY name to what it accepts: a ",
             "named list whose elements are family objects, character ",
             "vectors of addition-term names without parentheses, or NULL ",
             "for a family that declares no allow-list. Got ",
             arg_desc(accepts), call. = FALSE)
  }
  ft <- frmtmb_compat_features_tbl()
  terms <- ft$name[ft$kind == "aterm"]
  base <- sub("[(][)]$", "", terms)
  cand <- list()
  for (i in seq_along(accepts)) {
    fm <- names(accepts)[[i]]
    ok <- accepts[[i]]
    if (inherits(ok, "frmtmb_family")) ok <- accepted_aterm_names(ok)
    # NULL is a family that accepts every registered term, so it has
    # declared nothing to derive from and keeps whatever rows it has.
    if (is.null(ok)) next
    if (!is.character(ok) || anyNA(ok)) {
      frm_stop(arg, " gave '", fm, "' ", arg_desc(accepts[[i]]),
               ", and an entry is a family object, a character vector of ",
               "term names, or NULL", call. = FALSE)
    }
    # subset() and index() choose rows for every family, so no
    # allow-list names them and none refuses them
    bad <- terms[!(base %in% c(ok, row_aterms))]
    if (length(bad)) {
      cand[[length(cand) + 1L]] <- data.frame(
        feature_a = fm, feature_b = bad, stringsAsFactors = FALSE)
    }
  }
  cand <- do.call(rbind, cand)
  if (is.null(cand)) return(compat_rule_frame(NULL, NULL))
  keep <- !compat_already_refused(cand, existing)
  compat_rule_frame(cand$feature_a[keep], cand$feature_b[keep])
}

#' An empty rule frame, or one of derived refusals.
#'
#' @noRd
compat_rule_frame <- function(a, b) {
  if (!length(a)) {
    return(data.frame(feature_a = character(0), feature_b = character(0),
                      status = character(0), note = character(0),
                      override = logical(0), stringsAsFactors = FALSE))
  }
  data.frame(feature_a = a, feature_b = b, status = "refused",
             note = compat_derived_note(a, b), override = FALSE,
             stringsAsFactors = FALSE)
}

#' Which candidate pairs the registry already refuses, hand-written
#' rules and `existing` together.
#'
#' The derivation adds cells; it does not restate them. A pair that is
#' refused already has a note somebody wrote about that pair. Such a
#' note usually says more than "the family did not list it": `cens()`
#' names the missing log-CDF, `se()` names the residual variance. A
#' derived row would replace it, because a name x name pair outranks the
#' group or kind rule the note is on, and that is the one thing this
#' derivation must not do.
#'
#' `existing` is resolved on top of the core's own hand-written rules,
#' so a contributed package defers to both without having to restate the
#' core's defaults. Contributed rules other than `existing` are not
#' visible here and cannot be: this runs from inside the assembly of the
#' very table that would hold them.
#'
#' @noRd
compat_already_refused <- function(cand, existing = NULL) {
  need <- c("feature_a", "feature_b", "status")
  rules <- compat_hand_rules_tbl()[need]
  if (!is.null(existing) && nrow(existing)) {
    if (!all(need %in% names(existing))) {
      frm_stop("compat_aterm_rules(existing =) takes a rule data frame, the ",
               "kind compat_rule_builder()'s rules() returns, and this one ",
               "has no column called ",
               setdiff(need, names(existing))[[1L]], call. = FALSE)
    }
    rules <- rbind(rules, existing[need])
  }
  ft <- frmtmb_compat_features_tbl()
  kind <- stats::setNames(ft$kind, ft$name)
  # A family this session has not registered yet is one the caller is
  # registering now, and every such feature is a family here.
  pairs <- data.frame(
    feature_a = cand$feature_a,
    kind_a = unname(ifelse(is.na(kind[cand$feature_a]), "family",
                           kind[cand$feature_a])),
    feature_b = cand$feature_b,
    kind_b = unname(kind[cand$feature_b]),
    stringsAsFactors = FALSE)
  res <- compat_resolve(pairs, rules)
  !is.na(res$win) & rules$status[res$win] == "refused"
}

#' The note a derived refusal carries, as a pure function of the pair.
#'
#' Pure on purpose: it is also how a derived row is RECOGNIZED later.
#' `compat_declared_displacements()` has to separate rows this
#' derivation wrote from rows a person wrote, including rows a
#' contributed package derived through the same seam, and a note it can
#' recompute from the two feature names identifies them exactly. A
#' marker column would have been the obvious alternative and is not
#' available: a rule frame has five fixed columns so that a derived
#' block and a hand-written one `rbind()` together.
#'
#' @noRd
compat_derived_note <- function(fm, term) {
  paste0("Refused by declaration: ", fm, " names the addition terms it ",
         "reads in frmtmb_family(accepts_aterms =), ", term,
         " is not among them, and frame assembly refuses it by name, ",
         "listing the terms the family does take. This row is derived ",
         "from that declaration rather than measured, so the table and ",
         "the guard cannot drift apart.")
}

# Constructors that cannot be called bare. The family object built here
# is read for its `accepts_aterms` declaration and nothing else, and no
# family's allow-list depends on an argument, so any legal value serves.
compat_family_ctor_args <- list(multinomial = list(K = 2L),
                                dirichlet_multinomial = list(K = 2L))

# Built once per session: the registry's constructors are static, and
# building all of them costs ~45 ms, which is a quarter of frm_compat().
compat_accepts_cache <- new.env(parent = emptyenv())

#' Each core family's allow-list, keyed by the DISPLAY name the
#' compatibility vocabulary uses.
#'
#' Read off the registry rather than listed, for the reason
#' `deviance_family_names()` gives: a list would drift. Registry names
#' the vocabulary does not carry (the `nbinom2` and `Beta` aliases,
#' `huber`) are dropped, because a rule side naming a feature that does
#' not exist would dangle and be reported as unresolved.
#'
#' @noRd
compat_core_family_accepts <- function() {
  # Keyed on the contributed features, because those decide which
  # registry names the vocabulary carries and so which of them this
  # answers for. Everything else here is static.
  if (!is.null(compat_accepts_cache$acc) &&
        identical(compat_accepts_cache$features,
                  frmtmb_compat_contrib$features)) {
    return(compat_accepts_cache$acc)
  }
  ft <- frmtmb_compat_features_tbl()
  nms <- intersect(names(family_registry), ft$name[ft$kind == "family"])
  acc <- lapply(nms, function(nm) {
    fam <- tryCatch(
      do.call(family_registry[[nm]], compat_family_ctor_args[[nm]] %||% list()),
      error = function(e) NULL)
    ok <- if (!is.null(fam)) accepted_aterm_names(fam)
    # the row-choosing terms every family takes (R/subset.R)
    if (is.null(ok)) NULL else sort(c(ok, row_aterms))
  })
  names(acc) <- nms
  compat_accepts_cache$acc <- acc
  compat_accepts_cache$features <- frmtmb_compat_contrib$features
  acc
}

# ---------------------------------------------------------------- features

#' The feature vocabulary of the registry, one row per feature.
#'
#' `name`: the DISPLAY name, carrying `"()"` for a callable feature.
#'         Usually what a formula writes; see `key` for the exception.
#' `key`:  the PARSER NAME, so tests can look the feature up in
#'         `family_registry`, the covariance-structure registry
#'         (`cs_names()`) and the parser vocabularies, and so a caller
#'         can ask whether a formula could write this feature. The key
#'         never carries `"()"`.
#'         For `mi_pred()`, `gp_pred()` and `cs_pred()` the two
#'         differ, because those specials share a display name with a
#'         covariance structure and the key is what the formula holds.
#'
#' @noRd
frmtmb_compat_features_tbl <- function(extra = NULL) {
  # `extra` asks what the vocabulary WOULD hold with rows the registry
  # does not have, so only the registry's own answer is worth keeping.
  if (!is.null(extra)) return(compat_features_build(extra))
  if (!is.null(frmtmb_compat_cache$tbl) &&
        identical(frmtmb_compat_cache$features,
                  frmtmb_compat_contrib$features)) {
    return(frmtmb_compat_cache$tbl)
  }
  compat_cache_store(compat_features_build(NULL))
}

#' One vocabulary row: the display name, the key the package itself
#' uses, and the kind.
#'
#' @noRd
compat_feature_row <- function(name, kind) {
  key <- sub("\\(\\)$", "", name)
  if (key %in% names(frmtmb_compat_special_keys)) {
    key <- unname(frmtmb_compat_special_keys[[key]])
  }
  data.frame(name = name, key = key, kind = kind,
             stringsAsFactors = FALSE)
}

#' The vocabulary as the registry stands, built from scratch.
#'
#' @noRd
compat_features_build <- function(extra = NULL) {
  contrib <- c(unlist(frmtmb_compat_contrib$features), extra)
  f <- compat_feature_row
  fams <- c("gaussian", "student", "lognormal", "shifted_lognormal",
            "skew_normal", "exgaussian", "asym_laplace", "Gamma",
            "weibull", "exponential", "inverse.gaussian", "beta",
            "tweedie", "poisson", "negbinomial", "negbinomial2", "nbinom1",
            "geometric",
            "com_poisson",
            "compois", "binomial", "bernoulli", "beta_binomial",
            "zero_inflated_beta_binomial",
            "multinomial", "dirichlet_multinomial", "zero_inflated_poisson",
            "zero_inflated_negbinomial", "zero_inflated_binomial",
            "zero_inflated_beta", "zero_one_inflated_beta", "xbeta",
            "ordbeta",
            "hurdle_poisson", "hurdle_negbinomial", "hurdle_gamma",
            "hurdle_lognormal", "cumulative", "hurdle_cumulative",
            "sratio", "cratio", "acat", "categorical", "von_mises",
            "dirichlet", "dirichlet2", "logistic_normal",
            "frechet", "gen_extreme_value", "discrete_weibull",
            "quantile_elf")
  covs <- c("us", "diag", "homdiag", "cs", "ar1", "hetar1", "ou",
            "toep", "homtoep", "homcs", "exp", "gau", "mat", "rr",
            "equalto", "gr_cov", "gr_prec", "smooth", "gp", "hsgp",
            "us_t", "diag_t")
  out <- do.call(rbind, c(
    lapply(fams, f, kind = "family"),
    lapply(covs, f, kind = "covstruct"),
    lapply(c("weights()", "trials()", "cens()", "trunc()", "se()",
             "mi()", "vint()", "vreal()", "thres()", "rate()",
             "subset()", "index()"), f, kind = "aterm"),
    lapply(c("s()", "t2()", "mo()", "mi_pred()", "gp_pred()",
             "cs_pred()", "ps()", "me()"), f, kind = "special"),
    # R-side (within-group residual) correlation terms. They carry no
    # random effect, so they are not a covariance structure, and they
    # contribute no design column, so they are not a predictor special:
    # they replace the response's density. Hence a kind of their own.
    lapply(c("ar()", "ma()", "arma()", "cosy()", "unstr()", "fcor()"), f,
           kind = "autocor"),
    lapply(c("REML", "quadrature", "importance", "profile", "autoscale",
             "sparse_x", "prior", "bounds", "verbose"), f, kind = "mode"),
    # disc and the threshold structures are parts of an ordinal model
    # rather than terms of the formula, so they sit with the structures
    lapply(c("mvbf", "rescor", "|ID|", "nl", "mixture",
             "disc", "equidistant", "sum_to_zero"), f,
           kind = "structure"),
    lapply(c("fitted", "predict", "simulate", "residuals",
             "residuals_osa", "emmeans",
             "confint_profile", "hypothesis_profile",
             "frm_lp_basis", "frm_curve", "frm_curve_contrast",
             "marginaleffects"), f,
           kind = "method"),
    # formula-grammar spellings, which have their own restrictions and
    # belong in the table even though they name no package object
    lapply(c("bar_crossing", "call_group", "double_bar", "mm()",
             "mmc()", "0 + Intercept", "gr_by"), f, kind = "grammar"),
    # contributed last, so that the vocabulary a contributor adds cannot
    # displace a core feature's position in the pair table
    lapply(seq_along(contrib), function(i) {
      f(names(contrib)[[i]], unname(contrib[[i]]))
    })
  ))
  # One row per display name. A registration may repeat a name the
  # registry already holds, and a second row would give the feature a
  # pair with itself and double every pair it has with anything else.
  out <- out[!duplicated(out$name), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The special vocabulary collides with the covariance vocabulary: gp,
# cs and mi name both a bar-term structure and a predictor special.
# Display names disambiguate; these keys map back to the parser.
frmtmb_compat_special_keys <- c(mi_pred = "mi", gp_pred = "gp",
                                cs_pred = "cs")

# ------------------------------------------------------------------ groups

# The discrete families whose CDF came with brms 2.23.0 parity for
# cens() and trunc(). poisson and discrete_weibull have rows of their
# own; these share one pair of rows each, written in a loop, because a
# group rule would tie with group:cdf at the same precedence.
compat_cdf_discrete <- c("binomial", "beta_binomial", "negbinomial",
                         "negbinomial2", "geometric", "com_poisson",
                         "zero_inflated_poisson",
                         "zero_inflated_negbinomial",
                         "zero_inflated_binomial",
                         "zero_inflated_beta_binomial", "hurdle_poisson",
                         "hurdle_negbinomial")

# Named feature sets, so one rule can cover "the families with a CDF"
# instead of thirty near-identical rows.
frmtmb_compat_groups_lst <- list(
  # the families carrying an AD log-CDF, which is what cens() and
  # trunc() need to form their likelihood contributions
  cdf = c("gaussian", "poisson", "lognormal", "exponential", "weibull",
          "inverse.gaussian", "frechet", "gen_extreme_value",
          "discrete_weibull", "student", "skew_normal", "exgaussian",
          "shifted_lognormal", "asym_laplace", "von_mises", "Gamma",
          "beta", "zero_inflated_beta", "hurdle_gamma", "hurdle_lognormal",
          "quantile_elf",
          compat_cdf_discrete),
  # the continuous families with a CDF; the discrete ones, read on the
  # integer lattice as brms reads them, have rows of their own that
  # name the Stan function each matches
  cdf_continuous = c("gaussian", "lognormal", "exponential", "weibull",
                     "inverse.gaussian", "frechet",
                     "gen_extreme_value", "student", "skew_normal",
                     "exgaussian", "shifted_lognormal", "asym_laplace",
                     "von_mises", "Gamma", "beta", "zero_inflated_beta",
                     "hurdle_gamma", "hurdle_lognormal",
                     "quantile_elf"),
  # families whose modelled response is a distribution over categories
  # rather than a number, so fitted() returns an n x K matrix
  categorical_probs = c("cumulative", "hurdle_cumulative", "sratio",
                        "cratio", "acat", "categorical"),
  gaussian_like = c("gaussian", "student"),
  # the families whose response takes mi() on the Laplace route: brms's
  # list but asym_laplace, whose log density has no curvature at its kink
  mi_families = c("gaussian", "student", "skew_normal", "beta", "Gamma",
                  "weibull", "exponential", "frechet", "inverse.gaussian",
                  "lognormal", "exgaussian", "gen_extreme_value",
                  "von_mises",
                  # no brms family; its log density is curved at the mode
                  "quantile_elf"),
  ordinal = c("cumulative", "hurdle_cumulative", "sratio", "cratio",
              "acat"),
  # the families that take cs() with no caveat; cumulative() and
  # hurdle_cumulative() take it with brms's warning, in rows of their own
  ordinal_cs = c("sratio", "cratio", "acat"),
  # what only an ordinal family has, so it can never meet an addition
  # term that no ordinal family declares
  ordinal_only = c("thres()", "disc", "equidistant", "sum_to_zero",
                   "cs_pred()"),
  discrete = c("poisson", "negbinomial", "negbinomial2", "nbinom1",
               "geometric",
               "com_poisson",
               "compois", "binomial", "bernoulli", "beta_binomial",
               "zero_inflated_beta_binomial",
               "zero_inflated_poisson", "zero_inflated_negbinomial",
               "zero_inflated_binomial", "hurdle_poisson",
               "hurdle_negbinomial", "discrete_weibull"),
  # a point mass on an exact response value, which the density reads
  # off y == 0 (and y == 1); osa_point_mass_families in R/predict.R
  point_mass = c("zero_inflated_poisson", "zero_inflated_negbinomial",
                 "zero_inflated_binomial", "zero_inflated_beta_binomial",
                 "zero_inflated_beta", "xbeta",
                 "ordbeta",
                 "zero_one_inflated_beta", "hurdle_poisson",
                 "hurdle_negbinomial", "hurdle_gamma", "hurdle_lognormal",
                 "hurdle_cumulative"),
  matrix_response = c("multinomial", "dirichlet_multinomial",
                      "dirichlet", "dirichlet2",
                      "logistic_normal"),
  # brms's simplex families: a row of proportions over categories
  simplex = c("dirichlet", "dirichlet2", "logistic_normal"),
  trials_families = c("binomial", "beta_binomial",
                      "zero_inflated_binomial",
                      "zero_inflated_beta_binomial", "multinomial",
                      "dirichlet_multinomial"),
  # quadrature marginalizes one scalar random effect at a time
  quadrature_blocks = c("us", "diag", "homdiag"),
  # the importance correction reweights any number of blocks over ONE
  # grouping factor, of any dimension, so it needs each block's density
  # to be gaussian within a level and independent between levels
  importance_blocks = c("us", "diag", "homdiag", "cs", "homcs", "toep",
                        "homtoep", "ar1", "hetar1", "ou", "exp", "gau",
                        "mat"),
  # structures that correlate the LEVELS with each other, so the
  # marginal likelihood does not split into per-group integrals at all
  # car() and spde() are frmtmb.spatial's, which writes their rows by
  # name
  crosslevel_blocks = c("gr_cov", "gr_prec", "equalto"),
  # every remaining covariance structure, refused outright. The
  # Student-t latents factorize over levels but are not gaussian in a
  # level's coefficients, so imp_prior_terms() cannot recover the
  # per-level density from the block one; rr keeps its parameters in a
  # different space from its Z columns; and the smooth, gp and hsgp
  # bases carry no grouping factor at all. Kept exhaustive against
  # the covariance-structure registry by a test, so a structure added
  # later cannot quietly report "untested" here.
  importance_refused_blocks = c("us_t", "diag_t", "rr", "gp", "hsgp",
                                "smooth"),
  # every covariance structure quadrature cannot marginalize
  wide_blocks = c("cs", "ar1", "hetar1", "ou", "toep", "homtoep",
                  "homcs", "exp", "gau", "mat", "rr", "equalto",
                  "gr_cov", "gr_prec", "smooth", "gp", "hsgp"),
  # the R-side residual correlation terms, which share every guard
  autocor = c("ar()", "ma()", "arma()", "cosy()", "unstr()", "fcor()"),
  # the two of them brms also treats as true residual covariance (its
  # "natural residuals" families)
  autocor_families = c("gaussian", "student"),
  # structures over a metric coordinate rather than positional levels
  spatial = c("exp", "gau", "mat"),
  # positional structures: the level order sets the lag, not the value
  positional = c("ar1", "hetar1", "toep", "homtoep"),
  latent_gp = c("gp", "hsgp"),
  known_cov = c("gr_cov", "gr_prec", "equalto"),
  # the Student-t latents, gr(dist = "student"). They are the us/diag
  # blocks with a t density over the levels, so they share the us/diag
  # guards and add the ones the per-level mixing variable imposes
  student_blocks = c("us_t", "diag_t"),
  post_fit = c("fitted", "predict", "simulate", "residuals",
               "residuals_osa", "emmeans")
)

# ------------------------------------------------------------------- rules

# The notes of the rows that refuse a covariance structure under
# importance = and quadrature. The groups below give them to frmtmb's
# own structures and frmtmb_register_covstruct() to each structure it
# registers, so a structure moved to an extension reports what it
# reported in core.
compat_note_crosslevel_importance <- "Refused: these structures correlate the grouping LEVELS with each other through a supplied relationship or neighbor matrix, so the marginal likelihood is one integral over every level at once and does not split into the per-group integrals the correction resamples."
compat_note_scope_importance <- "Refused by name at the scope check: the correction recovers each level's prior density from the block density, which it does for frmtmb's own structures that are gaussian in a level's coefficients and independent between levels, and for no structure another package registers."
compat_note_wide_quadrature <- "Refused: quadrature marginalizes one scalar random intercept at a time. Every block must be a dimension-1 us, diag, or homdiag term."

#' The compatibility rules written by hand, one row per rule.
#'
#' Patterns, from least to most specific, with the specificity each one
#' scores:
#'   `"*"`                any feature                            0
#'   `"kind:<kind>"`      any feature of that kind               1
#'   `"group:<group>"`    any feature in that named group        2
#'   `"<name>"`           exactly that feature                   3
#'
#' PRECEDENCE. A rule's signature is its two sides' specificities sorted
#' descending, and two rules are compared lexicographically on that
#' signature:
#'
#'   `(3,3) > (3,2) > (3,1) > (3,0) > (2,2) > (2,1) > (2,0) > (1,1) > ...`
#'
#' Adding the two sides instead would let unrelated pattern shapes tie -
#' `"<name>" x "*"`, `"group:" x "kind:"` and `"kind:" x "group:"` all
#' sum to 3 - and file order, not specificity, would then decide. The
#' sorted pair keeps the property that matters: a rule that is strictly
#' more specific on one side and no less specific on the other always
#' wins, because sorting preserves that domination.
#'
#' Two rules can therefore tie only when their signatures are identical.
#' The later rule wins those, so an override is appended, never
#' inserted. A tie between rules that DISAGREE about the status is a
#' registry defect, not an override: `frmtmb_compat_validate()`
#' (asserted by test-compat.R) errors on it unless the winning rule is
#' marked `override = TRUE` and says in its note what it is overriding.
#'
#' @noRd
compat_hand_rules_tbl <- function() {
  if (!is.null(compat_hand_cache$tbl)) return(compat_hand_cache$tbl)
  acc <- new.env(parent = emptyenv())
  acc$rows <- list()
  r <- function(a, b, status, note, override = FALSE) {
    acc$rows[[length(acc$rows) + 1L]] <- data.frame(
      feature_a = a, feature_b = b, status = status, note = note,
      override = override, stringsAsFactors = FALSE)
    invisible(NULL)
  }

  ## default: nothing is assumed to work -------------------------------
  r("*", "*", "untested",
    "No rule covers this pair. The combination is not exercised by the test suite; it may work, but nothing checks it.")

  ## kind-level defaults ----------------------------------------------
  r("kind:family", "kind:covstruct", "works",
    "Covariance structures act on the linear predictor, so they are independent of the response distribution.")
  r("kind:family", "kind:special", "works",
    "Predictor specials build design columns before the family sees them.")
  # ps() is the special that does NOT build design columns, so the
  # kind-level sentence above would be false on all 68 of its family
  # rows. The status is the same; the reason is not.
  r("kind:family", "ps()", "works",
    "ps() builds no design column: it evaluates a penalized spline on the tape and hands its VALUE to a nonlinear body, which then computes the linear predictor. The family sees that predictor and nothing about how it was made, so the pair is independent of the response distribution for the same reason every other special is, by a different route.")
  r("kind:family", "kind:mode", "works",
    "Estimation modes reparameterize the outer problem and do not read the family.")
  r("kind:family", "kind:method", "conditional",
    "Depends on which post-fit ingredients the family supplies (CDF, simulator, variance function).")
  # No kind-level default for family x aterm: addition terms are
  # family-sensitive, and every declared aterm states its own family
  # rule below, so such a default could never win a pair. A new aterm
  # added without one falls to the untested default, which is what the
  # rule used to say anyway.
  r("kind:covstruct", "kind:covstruct", "works",
    "Separate bar terms give separate covariance blocks; the blocks do not interact.")
  r("kind:covstruct", "kind:special", "works",
    "Smooths and Gaussian processes enter as their own blocks alongside user bar terms.")
  r("kind:special", "kind:special", "works",
    "Specials are additive terms and compose freely.")
  # The notes say what each KIND of term does, because a term registered
  # by another package is one of two kinds: data that its family's
  # density reads (dec()), or an option that sets an argument of the
  # family and carries no data at all (bhaz()). The generic rows of both
  # come from these three rules and the mvbf one.
  r("kind:aterm", "kind:aterm", "works",
    "Addition terms on one response combine, and each is read on its own. The core acts on its own terms (weights(), cens(), trunc(), ...); a registered data term (frmtmb_register_aterm()) carries a column to the family's density; an option term (frmtmb_register_aterm(option =), such as bhaz()) carries no data and adds nothing to the likelihood: it sets an argument of the family before the frame is built. Whether a family takes a term is that family's own row.")
  r("kind:aterm", "kind:covstruct", "works",
    "Addition terms act on the likelihood, or, for an option term, on the family's arguments; covariance structures change the predictor.")
  r("kind:aterm", "kind:special", "works",
    "Addition terms act on the likelihood or the family, predictor specials on the linear predictor; they are independent.")
  # No kind-level default for mode x mode either: every pair of the
  # eight declared modes is already named below, either by an explicit
  # rule or by the verbose / sparse_x / autoscale sweeps.
  r("kind:mode", "kind:covstruct", "untested",
    "See the quadrature rules; the other modes are structure-agnostic.")
  r("kind:mode", "kind:special", "untested", "See the specific rules.")
  r("kind:mode", "kind:aterm", "untested", "See the specific rules.")
  r("kind:mode", "kind:structure", "untested", "See the specific rules.")
  r("kind:structure", "kind:method", "untested", "See the specific rules.")

  ## blanket feature defaults, weakest first --------------------------
  #
  # A "<name> x *" rule is one feature's default against everything not
  # otherwise named. Two of them meeting have the same signature, so
  # only file order separates them; the order below is the authority
  # order, and every rule that relies on it carries override = TRUE:
  #
  #   permissive defaults (here) < untested defaults (vint, vreal)
  #     < a structure's own condition < an outright refusal
  #
  # so a refusal is never lost to a permissive default, and a condition
  # is never lost to "works".
  r("verbose", "*", "works",
    "verbose only prints progress. It does not change the model or the estimates.")
  r("call_group", "*", "works",
    "Call-valued grouping factors are supported: (1 | factor(x)) and (1 | interaction(a, b)) both build the grouping factor from the model frame.")
  r("double_bar", "*", "works",
    "(x || g) is brms's (x | gr(g, cor = FALSE)): one term coded with the formula's own contrasts, a standard deviation per column and no correlation. (1 + f || g) has the columns Intercept, fb and fc of (1 + f | g), not lme4's column per level of f. (x | gr(g, cor = FALSE)) is the same term, and (x | mm(g1, g2, cor = FALSE)) is the || term over the membership grouping.")
  r("0 + Intercept", "*", "works",
    "brms's reserved Intercept: y ~ 0 + Intercept + x is the model y ~ 1 + x, factors take treatment contrasts, and the intercept is an ordinary class \"b\" coefficient that is not centered. bf(center = FALSE) and lf(center = FALSE) are the same mechanism. The likelihood, the maximum likelihood fit and every post-fit method are those of the model with an intercept, and newdata needs no Intercept column; only the prior classes and brms's coefficient order differ. Intercept must be a term of its own: Intercept:x is refused, and so is brms's deprecated lower-case intercept.")
  r("0 + Intercept", "group:ordinal", "refused",
    "Refused, as brms refuses it: an ordinal family's thresholds take the intercept's place. bf(center = FALSE) is accepted there and puts the thresholds' class \"Intercept\" prior at the thresholds themselves rather than at the means of the predictors, as brms does.")
  r("0 + Intercept", "prior", "works",
    "Verified against brms's generated Stan code: class \"b\" reaches the intercept, coef = \"Intercept\" names it alone, and class \"Intercept\" is refused with that advice, as brms refuses it.")
  # sparse_x and autoscale are claimed only where the model surface is
  # exercised. Structures and post-fit methods keep the untested
  # default until something checks them.
  for (m in c("sparse_x", "autoscale")) {
    note <- if (m == "sparse_x") {
      "sparse_x changes how the fixed-effect design is stored. The fit is numerically the same."
    } else {
      "autoscale rescales the outer parameters for the optimizer and unscales the result."
    }
    for (k in c("family", "covstruct", "special", "aterm", "mode")) {
      r(m, paste0("kind:", k), "works", note)
    }
  }
  r("sparse_x", "mi()", "works",
    "Verified: the na.pass model frame that mi() needs and the sparse design agree. Both fits give the same estimates.")
  r("autoscale", "se()", "works",
    "Verified: known standard errors survive rescaling.")
  r("sparse_x", "s()", "works",
    "Verified: smooth basis columns join the sparse fixed-effect design.")

  ## REML --------------------------------------------------------------
  r("REML", "quadrature", "refused",
    "Refused: quadrature already marginalizes the random effects, so there is no inner problem left for REML to integrate.")
  r("REML", "profile", "refused",
    "Refused: profile = TRUE and REML both remove the fixed effects from the outer problem.")
  r("REML", "bounds", "refused",
    "Refused: under REML the fixed effects leave the outer parameter vector, so bounds naming them are rejected as unknown parameters.")
  r("REML", "prior", "conditional",
    "Priors on fixed effects are accepted under REML while bounds on the same parameters are refused. The two surfaces are inconsistent. Such a prior is inside the integral REML computes over the fixed effects, so logLik() refuses it and logLik_penalized() gives the maximized value. Priors on variance parameters behave as expected, and logLik() subtracts them exactly.")
  r("REML", "hypothesis_profile", "refused",
    "Refused: profile likelihood tests need an ML fit.")
  # Every model structure carries its own REML rule below, so a
  # kind-level REML x structure default could never win a pair.
  r("REML", "mixture", "refused",
    "Refused: a mixture likelihood is invariant to permuting its components, so it is multimodal in the fixed effects REML integrates out. The inner Laplace solve has no single mode to expand about; the fit used to stop with 'NA/NaN gradient evaluation' or report a gradient near 1e9.")
  r("REML", "mvbf", "works", "")
  r("REML", "rescor", "works", "")
  r("REML", "nl", "works", "Verified by a tiny fit.")
  r("REML", "|ID|", "works", "")
  r("REML", "mi()", "conditional",
    "Runs (verified by a tiny fit). A missing response no density reads leaves the objective, so REML is the complete-case one exactly. Where a predictor mi(x) reads the missing values, REML integrates the slope on mi(x) together with the latent values it multiplies, as for me(): the integrand is not gaussian, so even for a gaussian response the criterion is the Laplace-approximated integrated likelihood, not the exact restricted likelihood.")
  r("REML", "mi_pred()", "conditional",
    "Runs (verified by a tiny fit). With nothing missing in x the model is linear and REML is exact. With missing values, REML integrates the slope on mi(x) together with the latent values it multiplies, as for me(), so the criterion is the Laplace-approximated integrated likelihood, not the exact restricted likelihood.")
  r("REML", "cens()", "works", "Verified by a tiny fit.")
  r("REML", "trunc()", "works", "Verified by a tiny fit.")
  r("REML", "se()", "works", "Verified by a tiny fit.")
  r("REML", "gp_pred()", "works", "Verified by a tiny fit.")
  r("REML", "kind:covstruct", "works",
    "REML integrates the fixed effects and leaves the covariance blocks alone.")

  ## importance ------------------------------------------------------
  r("importance", "group:importance_blocks", "conditional",
    "Allowed for any number of such blocks, of any dimension, provided they all sit over ONE grouping factor and carry the same levels. This is the correction for a correlated random slope, which quadrature cannot marginalize at all, and for the several blocks distributional regression writes: (1 | g) in mu together with (1 | g) in sigma is two blocks over g, and a level's coefficients from both are drawn together from one joint proposal. Blocks over DIFFERENT grouping factors, crossed or nested, are refused by name: the marginal likelihood is then one integral over every factor at once and does not split into the per-group integrals the correction resamples. Measured on a correlated slope: 216 fits of six families settle at 64 to 2000 draws, and so does a Poisson slope whose correlation sits at its boundary (10 groups of 20).")
  r("importance", "group:importance_refused_blocks", "refused",
    "Refused by name at the scope check. The Student-t latents (us_t, diag_t) factorize over grouping levels but are not gaussian in a level's coefficients, and the correction recovers each level's prior density from the block density by reading off a precision matrix, which would silently return a gaussian approximation to a t density; measured, that alone moves the corrected log-likelihood by 0.355. rr holds its parameters in a lower-dimensional factor space than its Z columns, so the positions the proposal draws into are not the positions the objective reads. smooth, gp and hsgp are one field over all observations with no grouping factor, so there are no independent groups to give separate proposals to.")
  r("importance", "group:crosslevel_blocks", "refused",
    compat_note_crosslevel_importance)
  r("importance", "group:post_fit", "works",
    "The corrected objective carries no conditional modes, so they are recovered from the inner solve of the Laplace objective at the corrected optimum, exactly as under quadrature. The modes of ranef() and coef(), and fitted(), predict() and residuals(), are NA-free; the Est.Error and quantile columns of ranef() and coef() are NaN where they read a mode, with a warning (frmtmb_modes_no_condsd), because the objective has no conditional covariance of the modes.")
  r("importance", "REML", "refused",
    "Refused: the correction reweights the integral over the random effects, and REML puts the fixed effects into that same integral, where there is no per-group proposal for them.")
  r("importance", "quadrature", "refused",
    "Refused: two different corrections of the same approximation. Gauss-Kronrod marginalizes one scalar random intercept at a time; the importance correction reweights the Laplace Gaussian and takes any block dimension.")
  r("importance", "profile", "refused",
    "Refused: profiling moves the fixed effects into the inner Laplace problem, and the corrected objective has no inner problem left to move them into.")
  r("importance", "mi()", "conditional",
    "A missing value no density reads has left the objective, so the correction reads the observed rows. A value another density reads is refused: it is a latent variable with no grouping factor, so it has no per-group proposal.")
  r("importance", "trunc()", "works",
    "Verified, and it does not merely survive truncation, it is unbothered by it. A left-truncated Poisson in 40 groups of 6 gives a finite objective and a minimum effective sample size of 0.94. Walking the bound up past the response median, so that 64 percent of the rows are discarded and a fifth of what is left sits at the bound, still leaves the worst group holding 0.60 of its draws, more than twice the warning threshold, and every fit converged in two or three rounds without being capped. A gaussian right truncation at the median keeps 61 percent of the rows and reports 0.97. This is where the correction differs from quadrature, which must refuse trunc(): the Gauss-Kronrod nodes map the whole real line, so the normalizer log(F(ub) - F(lb)) underflows out there, while importance draws sit within about four conditional standard deviations of the mode, the region the Laplace approximation itself lives in.")
  r("importance", "cens()", "works",
    "Verified on a right-censored lognormal in 40 groups of 6, 52 of 240 censored: the Laplace negative log-likelihood of 311.1358 becomes 311.0847, the minimum effective sample size is 0.98 and the median 1.00, and the estimates agree with the Laplace fit to three decimals where the correction is small.")
  r("importance", "weights()", "works", "Verified by a tiny fit.")
  r("importance", "double_bar", "works",
    "(1 + x || g) builds two diag blocks over one grouping factor, which the correction takes: a level's coefficients from both blocks are drawn together from one joint proposal. Verified at 1000 draws on 20 groups of 6 gaussian rows, where the Laplace approximation is exact: the correction reproduces it to 6e-05 in two rounds, with every importance weight equal (minimum effective sample size 1.000). The weights are equal at every draw count, but the round loop is not free of the draw count: at 200 draws this design exhausts its five rounds and warns.")
  r("importance", "nl", "refused",
    "Refused: a nonlinear body mixes parameter values with raw data columns, and the corrected objective evaluates the predictor once per draw, where a data column would recycle silently against the longer vector.")
  r("importance", "cs_pred()", "refused",
    "Refused: cs() contributes threshold-specific offsets as a matrix per observation, which the first version does not stack over draws.")
  r("importance", "s()", "refused",
    "Refused: a smooth is one field over all observations, with no grouping factor, so there are no independent groups to give separate proposals to.")
  r("importance", "t2()", "refused",
    "Refused: a smooth basis carries no grouping factor.")
  r("importance", "gp_pred()", "refused",
    "Refused: gp() builds a field over all observations, not a set of independent groups.")
  r("importance", "mm()", "refused",
    "Refused: a multi-membership row belongs to several grouping levels at once, so the marginal likelihood does not factorize over groups. The refusal is measured off the sparsity of Z rather than off the formula, so any term whose rows span levels is caught.")
  r("importance", "mmc()", "refused",
    "Refused: mmc() weights are part of a multi-membership term, whose rows span grouping levels.")
  r("importance", "rescor", "refused",
    "Refused: the responses share one multivariate normal density per row, which is not the rowwise density the correction resamples.")
  r("importance", "mvbf", "refused",
    "Refused in this version: a multivariate model spreads its groups over several likelihood terms, which the first version does not gather.")
  r("importance", "group:autocor", "refused",
    "Refused: the correction resamples a random effect against a PRODUCT of per-row densities. On gaussian and student an R-side residual is one joint density over each group, so no per-row integrand exists; under brms's cov = FALSE the rows are separate densities but each one's mean reads the residuals of the rows before it, which the per-row integrand does not carry either. On any other family the term is a latent chain with no grouping factor to draw one proposal per level of.")
  r("importance", "mixture", "refused",
    "Refused: a mixture supplies its own log-likelihood, which does not factorize over rows, so a group's rows have no separable integrand to resample.")
  r("importance", "bounds", "works", "Verified by a tiny fit.")
  r("importance", "prior", "works",
    "Works: the objective adds the prior, which reads the outer parameters only, so logLik_penalized() is the corrected log-likelihood plus the log prior and logLik() subtracts the log prior exactly. Measured against quadrature = TRUE with the same prior on a binomial (1 | g).")
  r("importance", "autoscale", "works",
    "Verified: the corrected log-likelihood is identical with and without autoscale, including with a predictor scaled by 1e6 so the pre-fit actually engages, and the correction survives it. The autoscale pre-fit itself deliberately runs as a plain Laplace fit: it only derives a scaling, and a corrected pre-fit would pay the whole cost twice for the same answer.")
  r("importance", "sparse_x", "works",
    "Verified: identical corrected log-likelihood and identical effective sample sizes with a sparse fixed-effect design.")
  r("importance", "mo()", "works",
    "Verified by a fit with a monotonic term on the corrected linear predictor; the correction is recorded and the effective sample sizes are unaffected.")
  r("importance", "group:ordinal", "untested", "")
  r("binomial", "importance", "works",
    "Measured on y | trials(10) ~ x + (1 | g), 10 groups of 20: it settles in one round at 200, 512 and 1000 draws, within its Monte Carlo error of quadrature's exact log-likelihood.")

  ## quadrature --------------------------------------------------------
  r("quadrature", "group:wide_blocks", "refused",
    compat_note_wide_quadrature)
  r("quadrature", "group:quadrature_blocks", "conditional",
    "Allowed only when the block is one-dimensional, that is a scalar random intercept or slope. Correlated slopes are refused. A row may read two blocks when one is nested in the other, (1 | ga/gb), on the same predictors: the inner block is integrated inside each outer level by Gauss-Hermite rules (frmtmb_control(quad_nodes = ), default 11 outer and 15 inner nodes) centered and scaled by the Laplace fit, under a memory limit (frmtmb_control(quad_max_gb = )). Verified against an independent reference: 7e-6 in the log-likelihood on 72 weighted Bernoulli rows (Laplace 0.85), falling as the nodes rise. Crossed blocks are refused, because their integral does not factor; so are three or more blocks, and (1 | g) in both mu and sigma, where the rule converges slowly. A by-split gr(g, by = f), whose blocks read rows of their own, and mvbf() with one block per response are integrated by the one-block rule.")
  r("quadrature", "group:post_fit", "works",
    "The marginalized objective carries no conditional modes, so they are recovered from the inner solve of the Laplace objective at the quadrature optimum. Verified: they match glmer(nAGQ = 25)'s modes to 1e-4. The modes of ranef() and coef(), and fitted(), predict() and residuals(), are NA-free; the Est.Error and quantile columns of ranef() and coef() are NaN where they read a mode, with a warning (frmtmb_modes_no_condsd), because the objective has no conditional covariance of the modes.")
  r("quadrature", "mi()", "conditional",
    "A missing value no density reads has left the objective, so the rule reads the observed rows. A value another density reads is refused: it is itself a random effect that quadrature cannot marginalize.")
  r("quadrature", "profile", "refused",
    "Refused: profile = TRUE cannot be combined with quadrature = TRUE.")
  r("quadrature", "s()", "refused",
    "Refused in practice: a smooth is a wide random-effect block, so the scalar-intercept guard rejects it.")
  r("quadrature", "t2()", "refused",
    "Refused in practice: a smooth is a wide random-effect block.")
  r("quadrature", "gp_pred()", "refused",
    "Refused in practice: gp() builds a wide block, so the scalar-intercept guard rejects it.")
  r("quadrature", "trunc()", "refused",
    "Refused: the truncation normalizer is log(F(ub) - F(lb)) over plain CDFs, and the Gauss-Kronrod nodes reach random-effect values where that difference underflows to exactly zero while the density is still representable. The integrand is then +Inf and the marginalized objective is -Inf, at the Laplace optimum as well as at the starting values, so the fit used to report logLik = +Inf as converged. Laplace stays near the mode and is unaffected: use quadrature = FALSE, REML, or profile for truncated responses.")
  r("quadrature", "cens()", "works",
    "Verified: agrees with the REML and ML fits of the same censored model.")
  r("quadrature", "weights()", "works", "Verified by a tiny fit.")
  r("quadrature", "se()", "works", "Verified by a tiny fit.")
  r("quadrature", "bounds", "works", "Verified by a tiny fit.")
  r("quadrature", "prior", "works", "Verified by a tiny fit.")
  r("quadrature", "mo()", "untested", "")
  r("quadrature", "nl", "works",
    "Verified by a tiny fit, with the random effect on one nonlinear parameter.")
  r("quadrature", "group:ordinal", "works", "Verified by a tiny fit.")
  r("quadrature", "mixture", "conditional",
    "Exact when the per-group integrand is univariate (one scalar random intercept, in one class), which is the case the exactness test pins down. A mixture whose fit collapses a mixing weight to about exp(-35) degenerates the rescaled integrand and leaves a gradient near 1e14; the fit is not silent, the large-gradient and non-convergence warnings both fire. Check the gradient before trusting a mixture quadrature fit.")
  r("quadrature", "mvbf", "untested", "")
  r("quadrature", "rescor", "untested", "")

  ## profile -----------------------------------------------------------
  r("profile", "bounds", "refused",
    "Refused: with the fixed effects profiled out they leave the outer parameter vector, so bounds naming them are rejected. This pair was once accepted and the bounds were then applied to the wrong parameters.")
  r("profile", "confint_profile", "refused",
    "Refused: profile and uniroot confidence intervals cannot address the profiled-out fixed effects. The error names the remaining parameters.")
  r("profile", "hypothesis_profile", "refused",
    "Refused: profile likelihood hypothesis tests need a fit without frmtmb_control(profile = TRUE).")
  r("profile", "prior", "conditional",
    "Priors on the profiled fixed effects are accepted, while bounds on the same parameters are refused. Treat priors under profile with care.")
  r("profile", "mixture", "refused",
    "Refused: profiling moves the fixed effects into the inner Laplace problem, and a mixture likelihood is multimodal in them. The fit used to stop with 'NA/NaN gradient evaluation' rather than a clear refusal.")
  r("profile", "mi()", "works", "Verified by a tiny fit.")
  r("profile", "cens()", "works", "Verified by a tiny fit.")
  r("profile", "trunc()", "works",
    "Verified: agrees with the ML and REML fits, unlike quadrature.")
  r("profile", "se()", "works", "Verified by a tiny fit.")
  r("profile", "weights()", "works", "Verified by a tiny fit.")
  r("profile", "kind:covstruct", "untested",
    "Profiling touches the fixed effects only, but the covariance blocks are not separately exercised.")

  ## bounds and priors -------------------------------------------------
  r("bounds", "prior", "works",
    "One surface since 0.49: a bound IS a prior, written as lb/ub on a set_prior() specification that may carry no distribution at all. The lower and upper arguments of frm() and frm_sample() are gone rather than aliased.")
  r("bounds", "kind:aterm", "untested", "")
  r("prior", "kind:aterm", "untested", "")

  ## cens() and trunc() ------------------------------------------------
  r("cens()", "kind:family", "refused",
    "Refused: cens() needs a family with an AD log-CDF.")
  r("trunc()", "kind:family", "refused",
    "Refused: trunc() needs a family with an AD log-CDF.")
  r("trunc()", "group:cdf", "works",
    "Supported through the whole surface: the likelihood, fitted(), predict(), simulate(), and residuals().")
  r("cens()", "group:cdf_continuous", "works",
    "Supported through the whole surface; one-step-ahead residuals cover the uncensored rows only, see the residuals_osa rule.")
  r("cens()", "poisson", "works",
    "brms 2.24.0's reading of the bound: right censoring at k is P(Y > k), poisson_lccdf(k), left censoring P(Y <= k), and an interval P(k < Y <= k2). Verified against brms's log density for all four codes and composed with trunc(lb = ); a censored row under both bounds is frmtmb's composition, not brms's (the cens() x trunc() row). A right-censored row is scored with the log survivor itself, the lower incomplete gamma, exact to the doubles' floor, where log(1 - F) was -Inf from P = 1e-16. A non-integer censoring bound is refused, and residuals(type = \"osa\") reads the uncensored rows inside the window the censoring points leave (the residuals_osa x cens() row).")
  # the discrete families with a CDF beside poisson and discrete_weibull
  for (f in compat_cdf_discrete) {
    stan <- switch(f, negbinomial = , negbinomial2 = ,
                   geometric = "neg_binomial_2",
                   zero_inflated_negbinomial =
                     "zero_inflated_neg_binomial",
                   hurdle_negbinomial = "hurdle_neg_binomial", f)
    r("cens()", f, "works", paste0(
      "brms 2.24.0's",
      " reading of the bound, as for poisson: right censoring at k is P(Y > k), ", stan, "_lccdf(k), left censoring P(Y <= k), and an interval P(k < Y <= k2). ",
      if (f == "com_poisson") {
        "Each tail is the sum of its own masses where it is the small one (the CDF below the median, the survivor above it, with a window of terms and a geometric bound), and the complement of that sum where it is the large one, as brms 2.24.0 sums the smaller tail. The CDF is that of brms 2.24.0's com_poisson(), in its mode parameterization. "
      } else {
        "The log survivor is computed directly, so a right-censored row deep in the upper tail keeps its digits. "
      },
      "A non-integer censoring bound is refused, and residuals(type = \"osa\") reads the uncensored rows inside the window the censoring points leave (the residuals_osa x cens() row)."))
    tmean <- f %in% c("binomial", "negbinomial", "negbinomial2",
                      "geometric")
    r("trunc()", f, "conditional", paste0(
      "As for poisson: trunc(lb = k) is P(Y >= k), brms's ", stan, "_lccdf(lb - 1), and lb <= 0 is no truncation. ",
      if (tmean) {
        "fitted() reports the truncated mean with the same inclusive lower bound; as brms 2.24.0's posterior_epred_trunc_*() does (brms#1923; 2.23.0 summed from lb + 1). brms caps a finite ub above 3 * max(mu) at that value for poisson, negbinomial and geometric, and frmtmb does not."
      } else {
        "fitted() and residuals(type = \"response\") refuse a truncated response, as brms 2.24.0 does: it has no truncated mean for this family. The likelihood and simulate() work."
      }))
  }
  # brms refuses these, and frmtmb with it
  for (f in c("bernoulli", "xbeta", "zero_one_inflated_beta")) {
    for (at in c("cens()", "trunc()")) {
      r(at, f, "refused", paste0(
        "Refused, as brms 2.24.0 refuses it: \"Argument '",
        sub("[(][)]$", "", at), "' is not supported for family '", f,
        "'\". ", if (f == "bernoulli") {
          "Its CDF is read by residuals(type = \"osa\") alone."
        } else if (f == "xbeta") {
          "Its CDF, brms's pxbeta(), is read by a censored mixture() component."
        } else {
          paste0("It has a CDF, brms's p", f, "(), as a slot of the family; ",
                 "mixture() refuses this family, so no model reads it.")
        }))
    }
  }
  for (at in c("cens()", "trunc()")) {
    r(at, "ordbeta", "refused", paste0(
      "Refused, as brms 2.24.0 refuses it: \"Argument '",
      sub("[(][)]$", "", at), "' is not supported for family ",
      "'ordbeta(logit)'\". The family's CDF is read only for cens() ",
      "on a mixture() with an ordbeta() component, which brms 2.24.0 ",
      "accepts and cannot compile; trunc() on a mixture() is refused."))
  }
  # nbinom1() has a CDF, which residuals(type = "osa") reads, and takes
  # weights() alone
  r("cens()", "nbinom1", "refused",
    "Refused by the family's list of addition terms, which holds weights() alone. brms has no nbinom1 family. Its CDF is read by residuals(type = \"osa\") alone.")
  r("trunc()", "nbinom1", "refused",
    "Refused by the family's list of addition terms, which holds weights() alone. brms has no nbinom1 family. Its CDF is read by residuals(type = \"osa\") alone.")
  # compois(), glmmTMB's mean-parameterized COM-Poisson: brms's
  # com_poisson is the mode form, another family, so these rows have no
  # brms reference
  r("cens()", "compois", "works",
    "Works, no brms reference: brms's com_poisson is the mode form, a different family (the com_poisson rows). The bounds are read as for com_poisson: right censoring at k is P(Y > k), left censoring P(Y <= k), and an interval P(k < Y <= k2), from the same summed CDF and upper-tail survivor in the mean parameterization. A non-integer censoring bound is refused.")
  r("trunc()", "compois", "conditional",
    "Works, no brms reference: brms's com_poisson is the mode form, a different family. trunc(lb = k) is P(Y >= k), and lb <= 0 is no truncation, as for com_poisson. fitted() and residuals(type = \"response\") refuse a truncated response: the family has no truncated mean. The likelihood and simulate() work.")
  # continuous families with a CDF and no truncated mean: brms has none
  for (f in c("skew_normal", "exgaussian", "shifted_lognormal",
              "asym_laplace", "von_mises", "beta", "zero_inflated_beta",
              "hurdle_gamma", "hurdle_lognormal",
              "quantile_elf")) {
    r("trunc()", f, "conditional",
      "The likelihood and simulate() work; fitted() and residuals(type = \"response\") refuse a truncated response, as brms 2.24.0 does: it has no truncated mean for this family.")
  }
  r("cens()", "inverse.gaussian", "works",
    "All four censoring codes are brms 2.24.0's likelihood. Through brms 2.23.0 its inv_gaussian_lccdf() added the second term of the survivor where it should subtract it (-0.466 for -0.988 at y = 2, mu = 2, shape = 4); brms 2.24.0 takes log1m_exp() of its lcdf, which is right. frmtmb forms the survivor in logs, so it also keeps its digits far in the upper tail.")
  r("trunc()", "inverse.gaussian", "works",
    "Supported through the whole surface, as for the other families with a CDF, and brms 2.24.0's normalizer, with a lower bound alone too (see the cens() row).")
  r("cens()", "von_mises", "works",
    "Stan's and brms's convention: F(y) = P(-pi <= Y <= y) on the response's own interval, wherever the mean direction is, so a left-censored row at y is the mass from -pi to y and a right-censored one the mass from y to pi.")
  r("trunc()", "poisson", "works",
    "brms 2.23.0's likelihood: trunc(lb = k) is P(Y >= k), poisson_lccdf(k - 1), and trunc(lb, ub) is log_diff_exp(poisson_lcdf(ub), poisson_lcdf(lb - 1)). trunc(lb = 0), or any lb <= 0, is no truncation and is accepted; a bound must be a whole number.")
  r("cens()", "discrete_weibull", "works",
    "brms 2.24.0's reading of the bound, as for poisson: right censoring at k is P(Y > k) = mu^((k + 1)^shape), discrete_weibull_lccdf(k), scored on the log scale. A non-integer censoring bound is refused.")
  r("trunc()", "discrete_weibull", "works",
    "As for poisson: trunc(lb = k) is P(Y >= k), brms's discrete_weibull_lccdf(lb - 1), and lb <= 0 is no truncation.")
  r("cens()", "trunc()", "works",
    "The response is truncated FIRST and censored inside the window: a right-censored row contributes P(y < Y <= ub) / Z and a left-censored one P(lb <= Y <= y) / Z, with Z the window mass, each formed on the log scale from the tail that keeps its digits. On a discrete response the lower edge is lb - 1, as brms reads it. brms 2.24.0 composes the two differently, and wrongly: it divides P(Y > y) or P(Y <= y), the event over the whole line, by Z, so a fit with a right-censored row under an upper bound or a left-censored row under a lower bound differs from brms's (6.16 and 14.85 log-likelihood units on a poisson and a negative binomial in trunc(lb = 2, ub = 9)). Verified against a hand-rolled likelihood for gaussian and for the discrete composed form, and it is the likelihood simulate(censored = TRUE) draws from. Through v0.25 only the normalizer was windowed, which censored the UNtruncated variable and biased the residual sd upward.")
  r("cens()", "weights()", "works",
    "Verified: the case weight multiplies the censored contribution.")
  r("trunc()", "weights()", "works", "")
  r("cens()", "se()", "untested", "")
  r("cens()", "mixture", "works",
    "When every component has a CDF: a censored row is the mixture of the components' tails, as brms 2.24.0 writes it. Equal to its log_prob at the optimum. A group-level mixture(groups = ) refuses it. With an xbeta() or ordbeta() component brms 2.24.0 has no model: its program calls xbeta_lcdf() or ordbeta_lcdf(), which it does not define, so it does not compile; frmtmb fits it from the component's CDF.")
  r("trunc()", "mixture", "refused",
    "Refused: brms 2.24.0 truncates each component and then mixes them, and frmtmb's density has no per-component window, so a CDF of the mixture would be another model.")
  r("cens()", "group:simplex", "refused",
    "Refused: a row of proportions has no scalar CDF, and brms takes only weights(), subset() and index() on these families.")
  r("trunc()", "group:simplex", "refused",
    "Refused for the same reason: no scalar CDF, no truncation window.")
  r("cens()", "categorical", "refused",
    "Refused: a nominal response carries no order, so it has no CDF for a censored row to contribute.")
  r("trunc()", "categorical", "refused",
    "Refused for the same reason: no order, no CDF, no truncation window.")
  r("cens()", "group:ordinal", "refused",
    "Refused: ordinal families carry no AD log-CDF over the response scale.")
  r("trunc()", "group:ordinal", "refused",
    "Refused: ordinal families carry no AD log-CDF over the response scale.")

  ## se() ---------------------------------------------------------------
  r("se()", "kind:family", "refused",
    "Refused unless the family DECLARES that it reads the term, with frmtmb_family(accepts_aterms = c(..., \"se\")) or required_aterms = \"se\". se() is the one core addition term whose whole effect is inside the density, so the core cannot act on it for a family that ignores it. gaussian and student are the built-in families that declare it. A declaring family is refused a SECOND way if it has no dpar named `sigma` and carries another free dpar: se() without sigma = TRUE replaces the residual scale, the core maps out only the dpar the convention names, and the other one would be left free and unread - a flat direction and a NaN standard error. A family whose whole scale IS the known one (no dpar beyond its primaries) is unaffected; the ways out are frmtmb_family(se_dpar =), which names the dpar the known standard error replaces or is NA where it replaces none, naming the scale `sigma`, pinning it in the formula, or se(x, sigma = TRUE). A FORMULA for the replaced dpar is refused too, on any family: it estimates a parameter the density never reads, so only a constant pins it.")
  r("se()", "group:gaussian_like", "works",
    "Supported. se(x, sigma = TRUE) keeps the estimated residual SD alongside the known one.")
  r("se()", "skew_normal", "works",
    "The known standard deviation is sigma, and se(x, sigma = TRUE) adds the two in quadrature, as brms 2.24.0 writes it. Equal to its log_prob at the optimum.")

  ## mi() ----------------------------------------------------------------
  r("mi()", "kind:family", "refused",
    "Refused, as brms 2.24.0 refuses it: \"Argument 'mi' is not supported for family\". A discrete or inflated family has no continuous density for a missing value.")
  r("mi()", "group:mi_families", "works",
    "A missing value no density reads leaves frm()'s objective: it integrates to 1, so the fit is the complete-case one, exactly, and brms 2.23.0's log_prob minus the density at Ymi equals that logLik at any Ymi. A value a density reads (a predictor's mi(), mi(sd)) stays latent, under a Laplace approximation on the chart that holds it in the family's support; its joint density equals brms's log_prob to about 1e-12, and the approximation's error per value is in NEWS. frm_sample() holds every value.")
  r("mi()", "asym_laplace", "conditional",
    "frm() fits the rows no density reads. A value another density reads is refused: its log density is piecewise linear, so there is no curvature at the mode for the Laplace approximation to read. brms 2.24.0 samples that model, and so does frmtmb.sample::frm_sample().")
  r("mi()", "cens()", "conditional",
    "Refused when a value is latent: a missing value's own censoring code has no meaning, and brms 2.24.0's program for this pair takes the density at the data, where a missing value is the placeholder Inf, and never reads the latent one. With nothing missing the term has nothing to conflict with, and both packages fit it.")
  r("mi()", "trunc()", "conditional",
    "Refused when a value is latent: a missing value would need a chart inside the truncation window of its row, which is not built. brms 2.24.0 fits this pair with Ymi bounded by the window. With nothing missing both packages fit it.")
  r("mi()", "se()", "works",
    "The density reads the latent value with the known standard deviation. Equal to brms 2.23.0's log_prob at the optimum.")
  r("mi()", "rescor", "refused",
    "Refused: mi() cannot be combined with rescor = TRUE.")
  r("mi()", "mvbf", "works",
    "Required, in fact: mi() needs a second bf() supplying the imputation model for the variable.")
  r("mi()", "mi_pred()", "conditional",
    "The predictor mi(x) needs a matching response model x | mi() ~ ... in the same mvbf(). A variable may not impute itself.")
  r("mi()", "weights()", "untested", "")

  ## weights() and trials() ---------------------------------------------
  r("weights()", "kind:family", "works",
    "Case weights multiply each observation's log-likelihood contribution, whatever the family.")
  # NO trials() x kind:family rule. It said "meaningful only for the
  # binomial-type families" and was true, but every family now answers
  # for itself: the four that take trials() are named below, and the
  # other 32 refuse it through their own accepts_aterms declaration,
  # which frame assembly enforces by name. A kind-level rule under all
  # of them would have won no pair, which is a claim nobody can read.
  r("trials()", "group:trials_families", "works",
    "The families whose response is a count out of a known number of trials. Every other family refuses trials() by name: it is not on their allow-list, so writing it would change nothing about the fit.")
  r("trials()", "multinomial", "conditional",
    "Required. The row sums of the response matrix must equal the trials.")
  r("trials()", "dirichlet_multinomial", "conditional",
    "Required, as for multinomial(). The row sums of the response matrix must equal the trials; the density reads the row sums, as brms's does.")
  r("trials()", "binomial", "works",
    "Also accepted as the glm spelling cbind(successes, failures), which is rewritten to successes | trials(successes + failures); the two fits are identical. The two spellings cannot be combined.")

  ## thres() -------------------------------------------------------------
  r("thres()", "kind:family", "refused",
    "Refused by name: thres() sets the number of thresholds of an ordinal family, and any other family has none.")
  r("thres()", "group:ordinal", "works",
    "thres(x = K) sets the number of thresholds; thres(gr = g) gives each level of g a threshold vector of its own, merged as brms merges them, with a count per level. The log-likelihood agrees with brms's own densities at a shared parameter point to about 5e-16, relative, for all four families under the logit, probit and cauchit links, and with MASS::polr fitted per group and ordinal::clm(nominal = ~ g) at the optimum to about 3e-12. Thresholds above a level's highest observed category are not identified without a prior on class Intercept, and the fit warns about them.")
  r("thres()", "hurdle_cumulative", "works",
    "thres(x = K) and thres(gr = g) count the thresholds over the ordinal categories above the hurdle, and each group's density keeps the hurdle, as brms's hurdle_cumulative_*_merged_lpmf does. The log density equals brms 2.23.0's compiled program at the optimum and at three perturbed points to at most 1.6 ulp, under the logit and the probit, with hu ~ z, disc ~ 0 + z, equidistant and sum_to_zero thresholds. thres(gr = ) with cs() is refused, as brms refuses it.")
  r("thres()", "weights()", "works",
    "Verified: weights of 2 give the fit of the duplicated data, to the last printed digit.")
  r("thres()", "cs_pred()", "conditional",
    "thres(x = K) takes cs(), with one coefficient per threshold. thres(gr = ) with cs() is refused, as brms refuses it: the threshold positions differ by group.")
  r("thres()", "mo()", "works",
    "Verified by a tiny fit. mo() changes only the latent predictor.")
  r("thres()", "mvbf", "works",
    "Verified: frm() fits it and brms 2.23.0 builds and compiles it. The ordinal response keeps its thresholds, the other response its own model.")
  r("thres()", "mixture", "works",
    "An ordinal mixture: each component has its own thresholds under order = \"none\", the default, and one shared vector under order = \"mu\", as brms has them; thres(x = ) and thres(gr = ) apply to every component. The log density equals brms 2.23.0's compiled program at the optimum and at three perturbed points to at most 2.5 ulp over 20 shapes. A probit component whose latent distance from a threshold passes about 38 has a NaN density where brms's is finite (a three-component probit, sratio and acat mixture, one perturbed point); brms's equidistant mixture does not compile, and frmtmb fits the model its transformed parameters describe. Every component hurdle_cumulative() or none; groups = is refused.")
  r("thres()", "REML", "works",
    "Verified by a tiny fit with a random intercept.")
  r("thres()", "quadrature", "works",
    "Verified by a tiny fit with a random intercept.")
  r("thres()", "importance", "works",
    "Verified by a tiny fit with a random intercept.")
  r("thres()", "profile", "works",
    "Verified: confint(method = \"profile\") on a slope of a grouped-threshold fit.")
  r("thres()", "prior", "works",
    "class = \"Intercept\" reaches every threshold; with group = \"<level>\" it reaches that level's thresholds only, each level a vector of its own: ordered, with the log-Jacobian of the ordered map, for cumulative(), and unconstrained for sratio(), cratio() and acat(), as brms declares them. As in brms, the design is not centered under grouped thresholds, so the prior is on the thresholds themselves.")
  r("thres()", "fitted", "works",
    "An n x (max count + 1) matrix of category probabilities. Under grouped thresholds a column past a row's own categories is 0, as in brms's posterior_epred(). Newdata must hold the grouping variable, with levels the fit has seen; any other level is refused by name.")
  r("thres()", "predict", "works",
    "As fitted(): the columns past a row's own categories are 0, and newdata needs the grouping variable.")
  r("thres()", "simulate", "works",
    "Each row is drawn from its own group's thresholds, in sample and on newdata.")
  r("thres()", "residuals_osa", "conditional",
    "thres(x = K) works. thres(gr = ) is refused: the one-step density selects the category over one shared set, and here the set differs by group. dharma_residuals() is the check to use.")
  r("thres()", "emmeans", "works",
    "The latent-scale means of the ordinal families; the thresholds, grouped or not, do not enter them.")

  ## disc and the threshold structures ----------------------------------
  # brms's discrimination parameter and its threshold = "equidistant"
  # and "sum_to_zero" of the ordinal families
  # An addition term no ordinal family declares meets none of these
  # features: compat_ordinal_only_rules() derives those rows from the
  # declarations, for an extension's terms too
  r("disc", "kind:family", "refused",
    "Refused by name: disc is the discrimination parameter of the ordinal families, and no other family has it.")
  r("disc", "group:ordinal", "works",
    "brms's disc, held at 1 unless the formula models it, as in brms: disc ~ ... on its log link scales the distance between each threshold and the latent predictor. The densities agree with brms's own R-side densities at a shared parameter point for every family, link and threshold structure (test-ordinal-disc-thres.R). An intercept in disc cannot be told apart from the scale of the thresholds, so the fit warns about it; write disc ~ 0 + ..., or give it a prior as brms does.")
  for (st in c("equidistant", "sum_to_zero")) {
    r(st, "kind:family", "refused",
      "Refused: threshold = is an argument of the ordinal family constructors alone, so any other family stops with an unused argument.")
    r(st, "thres()", "works",
      "Each level of thres(gr = ) takes the structure for its own threshold vector, as brms does (test-ordinal-disc-thres.R).")
  }
  r("equidistant", "group:ordinal", "works",
    "brms's threshold = \"equidistant\": the first threshold and the distance delta between neighbors, delta held on the log scale where brms bounds it below by 0 (cumulative() and hurdle_cumulative()). The densities agree with brms's own densities (test-ordinal-disc-thres.R). fixef() reports every threshold, and frmtmb.sample's draws carry brms's delta.")
  r("sum_to_zero", "group:ordinal", "works",
    "brms's threshold = \"sum_to_zero\": thresholds that sum to zero. brms declares all of them and centers, which leaves one direction only its prior places; frmtmb estimates the free directions, so class \"Intercept\" has no parameter here and is refused. The densities agree with brms's own densities (test-ordinal-disc-thres.R).")
  for (st in c("disc", "equidistant", "sum_to_zero")) {
    for (m in c("fitted", "predict", "simulate", "residuals_osa")) {
      r(st, m, "works",
        "Reads the structure and disc, in sample and on newdata; the one-step density is the data density at every row kept (test-ordinal-disc-thres.R).")
    }
    r(st, "emmeans", "works",
      "The latent-scale means of the ordinal families; the thresholds and disc do not enter them.")
    for (m in c("REML", "quadrature", "confint_profile", "mvbf")) {
      r(st, m, "works", "Verified by a tiny fit.")
    }
  }
  # an ordinal mixture: each component carries the
  # structure and its own disc<k>, as brms has them
  r("disc", "mixture", "works",
    "Each component of an ordinal mixture has its own disc<k>, held at 1 unless the formula models it (disc1 ~ 0 + z), as brms has it. The log density equals brms 2.23.0's compiled program.")
  r("equidistant", "mixture", "conditional",
    "Under order = \"none\" each component has its own first threshold and delta (delta_mu1, ...). brms 2.24.0's program for it does not compile (it declares one delta and reads delta_mu<k>), and frmtmb fits the model brms's transformed parameters describe. Under order = \"mu\" it is refused, as brms refuses it: \"Cannot use equidistant and fixed thresholds at the same time\".")
  r("sum_to_zero", "mixture", "works",
    "Under order = \"none\" each component's thresholds sum to zero; under order = \"mu\" a sum-to-zero component centers the shared vector, as brms's Intercept_mu<k>_stz does. The log density equals brms 2.23.0's compiled program.")
  r("disc", "prior", "works",
    "class = \"Intercept\" or \"b\" with dpar = \"disc\" reaches disc's predictor, as in brms.")
  r("equidistant", "prior", "works",
    "class = \"Intercept\" is the first threshold alone, at the mean of the predictors, and class = \"delta\" the distance between thresholds, as brms has them. A per-threshold coef is refused, as brms refuses it.")
  r("sum_to_zero", "prior", "conditional",
    "class = \"Intercept\" is refused: brms's prior there is on thresholds it declares before centering them, a parameter frmtmb does not have, so the sum-to-zero thresholds take no prior.")

  ## rate() --------------------------------------------------------------
  r("rate()", "kind:family", "refused",
    "Refused by name: rate() is an exposure for a count, and brms 2.24.0 takes it for poisson, negbinomial, negbinomial2 and geometric only.")
  r("rate()", "poisson", "works",
    "rate(d) multiplies the mean by d: brms's poisson_log_lpmf(y | eta + log(d)) under the log link and poisson_lpmf(y | mu .* d) under any other. With the log link it is the offset(log(d)) model. fitted() and predict() report the mean times d, frm_linpred() and fitted(dpar = \"mu\") report mu without it, and newdata must hold d. Verified against brms's compiled program at a shared parameter point.")
  r("rate()", "negbinomial", "works",
    "As brms: the mean AND the shape are multiplied by d, so the variance is mu d (1 + mu / shape). Verified against brms's compiled program at a shared parameter point.")
  r("rate()", "negbinomial2", "works",
    "As negbinomial(), whose density this family is: the mean and the shape 1 / sigma are multiplied by d, brms's neg_binomial_2_log_lpmf(y | mu + log_denom, inv(sigma) .* denom).")
  r("rate()", "geometric", "works",
    "As brms: the geometric is the negative binomial at shape 1, and rate(d) multiplies both the mean and that shape by d, so the fitted density is a negative binomial of size d. Verified against brms's compiled program at a shared parameter point.")
  r("rate()", "cens()", "works",
    "A censored row is scored at the rated mean, as brms 2.24.0 scores it: the CDF reads mu * d, and the negative binomial's shape times d. Verified against brms's compiled program at a shared parameter point for poisson (log and sqrt links), negbinomial and geometric with left and right censoring.")
  r("rate()", "trunc()", "works",
    "The truncation window is read at the rated mean, as brms 2.24.0 reads it. Verified against brms's compiled program at a shared parameter point for poisson and negbinomial with trunc(lb = 0, ub = ) and for poisson with trunc(lb = 1).")

  ## subset() and index() ------------------------------------------------
  r("subset()", "kind:family", "works",
    "subset(s) fits a response on the rows where s is TRUE, for every family, as in brms. In a univariate model it is a row filter. In a multivariate model each response has its own rows, its own design, smooth bases and grouping levels, and an NA on a row that every response using the variable leaves out does not drop the row (brms's na_omit()). fitted(), predict() and frm_linpred() need a single resp =, as brms asks, and on newdata they return the rows where the subset is TRUE. nobs() counts the rows of the data, and nobs(resp =) one response's rows, as brms's do. A factor predictor level or an ordinal category that occurs only outside a response's rows is not a column or a threshold of that response; brms keeps both.")
  r("subset()", "rescor", "refused",
    "Refused: the residual correlation pairs the responses row by row.")
  r("subset()", "me()", "refused",
    "Refused, as brms refuses it: a noise-free value is shared by every response on the same row.")
  r("subset()", "|ID|", "conditional",
    "A grouping level takes a parameter only in the responses whose rows carry it; brms keeps every level of the whole data. |ID|-linked terms therefore need the same levels on every linked response's rows, and are refused by name otherwise. A level with no rows adds nothing to the marginal likelihood, so the fit is the same where both run.")
  r("subset()", "mi()", "works",
    "An imputed response fitted on its own rows: its NAs outside the subset are left alone, and those inside become latent values. A predictor mi(x) of another response then needs idx = and x needs index(), as brms asks.")
  r("index()", "kind:family", "works",
    "index(id) names each row of a response by value, for mi(x, idx = ) in another response's predictor; duplicated values are refused, as brms refuses them.")
  r("index()", "mi_pred()", "conditional",
    "mi(x, idx = ref) reads, for each row, the value of x on the row whose index equals ref; a value with no match is refused by name. Required when either response uses subset().")

  ## vint() and vreal() --------------------------------------------------
  # override: "nothing checks this" outranks the permissive blanket
  # defaults (verbose, call_group, double_bar) at the same signature.
  r("vint()", "*", "untested",
    "vint() passes integer covariates to a custom family; only the custom-family path uses them.",
    override = TRUE)
  r("vreal()", "*", "untested",
    "vreal() passes real covariates to a custom family; only the custom-family path uses them.",
    override = TRUE)
  r("vint()", "vreal()", "works", "Both may appear on one response.")
  r("vint()", "mvbf", "untested",
    "Custom-family covariates inside a multivariate model are not exercised.")
  r("vreal()", "mvbf", "untested",
    "Custom-family covariates inside a multivariate model are not exercised.")

  ## rescor ---------------------------------------------------------------
  r("rescor", "kind:family", "refused",
    "Refused: rescor = TRUE requires every response to be gaussian, or every response to be student. A mix of the two is refused as well, as brms refuses it.")
  r("rescor", "gaussian", "works", "")
  r("rescor", "student", "conditional",
    "Every response must be student(). The responses share ONE nu, brms's multi_student_t(nu, Mu, Sigma) with Sigma = D C D, so the row density is a multivariate t and a distributional sigma still works; nu is named nu, with no response, in variables(), summary() and priors (set_prior(class = \"nu\") takes no resp). A formula or a constant for nu is refused, as brms refuses it. Verified against mvtnorm::dmvt at a shared parameter point (relative residual 5e-16) and against a hand-written RTMB objective at the ML optimum. fitted(), predict() (a joint multivariate-t draw), residuals() and the refusal of simulate() are those of the gaussian rescor model.")
  r("rescor", "cens()", "refused",
    "Refused. This pair was once accepted with the censoring silently dropped.")
  r("rescor", "trunc()", "refused",
    "Refused. This pair was once accepted with the truncation silently dropped.")
  r("rescor", "se()", "refused", "Refused.")
  r("rescor", "weights()", "refused", "Refused.")
  r("rescor", "mvbf", "works",
    "rescor = TRUE is only meaningful inside mvbf(); set_rescor() on a single formula is refused.")
  # No rescor x kind:method default: every declared method now has an
  # explicit rescor rule, so such a default could never win a pair.
  r("rescor", "fitted", "works",
    "Verified: fitted() returns brms's n x 4 x nresp array with the responses named, one layer per response. Each layer's Est.Error is that response's own; the residual correlation enters a joint draw, which fitted() does not return.")
  r("rescor", "predict", "works",
    "predict() answers every response in brms's n x 4 x nresp array, drawing the responses of a replicate jointly; resp = narrows it.")
  r("rescor", "simulate", "refused",
    "Refused: simulate() is not supported for multivariate fits yet.")
  r("rescor", "residuals", "works",
    "residuals() returns brms's n x 4 x nresp array with the responses named, one layer per response; resp = narrows it. Each layer is that response's own residual, as fitted() is.")
  r("rescor", "residuals_osa", "refused",
    "Refused: residuals(type = \"osa\") is not supported for multivariate fits yet; the one-step tape steps through a single response's observations.")
  r("rescor", "emmeans", "works",
    "Verified: without resp = the responses stack as the rep.meas factor, and a contrast across responses carries the cross-response covariance of the coefficients. The residual correlation does not enter a marginal mean.")
  # confint() and hypothesis() work on the outer parameter vector,
  # which a multivariate fit has like any other: verified on a
  # two-response gaussian fit, rescor = TRUE included.
  r("rescor", "confint_profile", "works",
    "Verified: the profiled and uniroot intervals for a per-response coefficient agree with the Wald interval on a two-response fit.")
  r("rescor", "hypothesis_profile", "works",
    "Verified: profile likelihood tests address the per-response coefficients by their vcov() names (y1_x and so on).")

  ## mvbf ------------------------------------------------------------------
  r("mvbf", "kind:method", "refused",
    "Refused: the post-fit methods below are univariate-only for now.")
  # residuals_osa x kind:structure claims "untested" at the same
  # signature as the univariate-only refusal above, so the pair is
  # named outright: residuals(type = "osa") refuses a multivariate fit.
  r("mvbf", "residuals", "works",
    "residuals() returns brms's n x 4 x nresp array with the responses named, one layer per response; resp = narrows it, and one response is an n x 4 matrix. A matrix-valued response does not stack with the others and is refused there, naming resp =.")
  r("mvbf", "residuals_osa", "refused",
    "Refused: residuals(type = \"osa\") is not supported for multivariate fits yet; the one-step tape steps through a single response's observations.")
  r("mvbf", "emmeans", "works",
    "Verified against univariate fits: resp = selects one response, and without it the responses stack as brms's rep.meas factor. Without resp = the responses must share a link, as in brms; epred = TRUE has no such need.")
  r("mvbf", "fitted", "works",
    "Verified: fitted() returns brms's n x 4 x nresp array with the responses named, one layer per response; resp = narrows it, and one response is an n x 4 matrix. A category-valued response does not stack with the others and is refused there, naming resp =.")
  r("mvbf", "predict", "works",
    "predict() answers every response in brms's n x 4 x nresp array; resp = narrows it.")
  # The inference surface reads the outer parameter vector rather than
  # a single response, so the univariate-only refusal above does not
  # reach it. Verified on a two-response gaussian fit.
  r("mvbf", "confint_profile", "works",
    "Verified: the profiled and uniroot intervals for a per-response coefficient agree with the Wald interval on a two-response fit.")
  r("mvbf", "hypothesis_profile", "works",
    "Verified: profile likelihood tests address the per-response coefficients by their vcov() names (y1_x and so on).")
  r("mvbf", "kind:family", "works",
    "Each response carries its own family unless rescor = TRUE.")
  r("mvbf", "group:ordinal", "works",
    "Each ordinal response has its own thresholds, stored under a name that carries the response (o_tau_raw) and reported as brms names them, b_o_Intercept[k]; set_prior(class = \"Intercept\", resp = \"o\") addresses them. |ID| correlates an ordinal response's group effects with another response's. Verified: with no shared random effect the log-likelihood is the sum of the univariate fits' (an identity: residual 0 at a shared parameter point), and with a shared |ID| effect it agrees with a hand-written RTMB objective at a shared point and at the ML optimum. fitted() stacks the category probabilities as P(Y = k) layers, as brms does; predict() answers one ordinal response at a time.")
  r("mvbf", "group:simplex", "works",
    "A dirichlet(), dirichlet2 or logistic_normal() response sits in a multivariate model. A logistic_normal() response's correlations are a block of that response, reported as lncor_<resp>__b__c and set with set_prior(class = \"lncor\", resp = ); brms 2.24.0 generates Stan code for that model that does not compile (its generated quantities read Llncor without the suffix), and its model block, repaired there, agrees at frmtmb's estimates (test-refcat-brms.R). Without a shared effect the log-likelihood is the sum of the univariate fits' (test-simplex-mvbf.R).")
  r("mvbf", "kind:aterm", "works",
    "Addition terms are per response; an option term (frmtmb_register_aterm(option =)) sets the family of its own response only.")
  r("mvbf", "|ID|", "works",
    "|ID| is the reason mvbf() exists in this grammar: it keys correlated random effects across responses.")

  ## |ID| -------------------------------------------------------------------
  r("|ID|", "kind:covstruct", "refused",
    "Refused: |ID| correlation is only supported for default (us) random-effect terms.")
  r("|ID|", "us", "works", "")
  r("|ID|", "rr", "refused",
    "Refused: rr() terms cannot share an |ID| key.")
  r("|ID|", "gr_cov", "conditional",
    "Works when every term sharing the key is gr(cov = ) over the SAME grouping factor and the SAME matrix: the linked terms merge into one Kronecker block whose covariance is A (x) Sigma, with Sigma unstructured across the merged coefficients. That is the same joint density as the long format, bf(value ~ 0 + trait + (0 + trait | gr(id, cov = A)), sigma ~ 0 + trait), so the two spellings agree to optimizer tolerance. Refused when the key mixes structures (us with gr_cov, cov with prec), spans different grouping specifications, or resolves cov = to different matrices in different formula environments. Put the matrix in data2 so every formula resolves the same object.")
  r("|ID|", "gr_prec", "conditional",
    "Works when every term sharing the key is gr(prec = ) over the SAME grouping factor and the SAME matrix: the merged block precision is Q (x) Sigma^-1, assembled sparsely exactly as for a single correlated-slopes gr(prec = ) term. Refused when the key mixes structures (us with gr_prec, cov with prec), spans different grouping specifications, or resolves prec = to different matrices in different formula environments. Put the matrix in data2 so every formula resolves the same object.")

  ## Student-t latents, gr(dist = "student") --------------------------------
  r("|ID|", "group:student_blocks", "refused",
    "Refused: a merged |ID| block is assembled as a gaussian one. Write the merged coefficients as a single term instead: (x1 + x2 | gr(g, dist = \"student\")) is the same multivariate-t block, since the t's mixing variable is per level and already shared across the level's coefficients.")
  r("mm()", "group:student_blocks", "refused",
    "Refused: an mm() row loads several levels at once, and the t's mixing variable is one per level, so the row has no single value of it. brms accepts mm(..., dist = \"student\") as a hierarchical construction it samples; there is no closed-form marginal density here to hand the Laplace machinery.")
  r("group:student_blocks", "gr_cov", "refused",
    "Refused: gr(g, cov = A, dist = \"student\") correlates the LEVELS through A while the t's mixing variable is per level, so the joint density over the field is not a multivariate t. brms writes dfm .* (sd * (Lcov * z)) for this and samples it; it has no closed form to marginalize.")
  r("group:student_blocks", "gr_prec", "refused",
    "Refused for the same reason as gr(cov = ): a precision matrix over the levels and a per-level mixing variable do not compose into a density the Laplace approximation can be taken over.")
  r("group:student_blocks", "group:post_fit", "works",
    "Verified: the Laplace machinery is distribution-agnostic, so ranef(), its conditional variances and sdreport() standard errors need no change. simulate() and frm_simulate() draw a multivariate t with one chi-square per level, shared by the Student-t terms of one grouping factor as brms shares its dfm; simulate(re_formula = ) that keeps some of those terms and drops others is refused. predict(allow_new_levels = TRUE) inflates the unseen level's variance by nu/(nu-2); the interval is still built as a gaussian one, so it carries the right variance but not the right far-tail quantile.")
  r("quadrature", "group:student_blocks", "conditional",
    "Allowed for one-dimensional blocks, and RECOMMENDED there: the Gauss-Kronrod rule marginalizes a scalar t latent EXACTLY, where the Laplace default is approximate. Verified against adaptive Gauss-Hermite quadrature to 1e-6 in the log-likelihood and in every estimate. Correlated slopes are refused, as they are for a gaussian block, and so are two Student-t terms of one grouping factor, whose shared latent scale makes a level's effects dependent while the rule integrates one at a time.")
  r("REML", "group:student_blocks", "works",
    "Verified against a two-stage exact quadrature: REML stacks one more Laplace dimension on the t latent, and the objective error roughly doubles while staying small (0.11 against 0.05 at nu = 3 over 15 groups). The variance component moves in the direction REML exists to move it.")

  ## nl ----------------------------------------------------------------------
  # A family outside the rows below (an extension's) has not been measured
  # and reads "untested", the table's default. frm() refuses a body the
  # family's density does not read (nl_check_body_read()), and nl = TRUE on
  # a family with several locations and no brms reference.
  nl_same <- "The body's maximum equals the linear predictor's, and brms builds the same spelling (test-nl-family.R)."
  nl_ord <- "The body is the latent predictor and the thresholds stay, as in brms: log density identical to brms 2.23.0's Stan program at three points, with and without thres() and disc (test-nl-brms.R). A body constant across the rows at the start, b1 * exp(b2 * x) at 0, is restarted from moved coefficients and a higher point is kept; if none is found, a warning names the body and the thresholds-only model. A body with a constant term of its own, b0 + b1 * x, has a flat direction against the thresholds, as in brms, and the fit says so."
  nl_multi <- "brms writes the one body into every location predictor, with one set of nonlinear parameters, and so does frm(): log density identical to brms 2.23.0's Stan program at three points (test-nl-brms.R)."
  nl_start <- "The default link cannot evaluate a body at 0, so frm() moves one intercept to where the body equals the response mean, and says so. Log density identical to brms 2.23.0's Stan program at three points (test-nl-brms.R)."
  r("nl", "gaussian", "works", "")
  r("nl", "student", "works", nl_same)
  r("nl", "lognormal", "works", nl_same)
  r("nl", "shifted_lognormal", "works", nl_same)
  r("nl", "skew_normal", "works", nl_same)
  r("nl", "exgaussian", "works", nl_same)
  r("nl", "asym_laplace", "conditional",
    "The density has a kink at mu, and the optimizer can stop at a kink on the body and on the linear spelling alike, so their maxima can differ a little: log likelihood -451.487 against -451.489 on one data set. A fit from the default start that reports a flat direction is restarted (-446.15 on another, where it first stopped at -446.98). Try other starts. The log density is identical to brms 2.23.0's Stan program.")
  r("nl", "Gamma", "works", nl_start)
  r("nl", "weibull", "works", nl_same)
  r("nl", "exponential", "works", nl_same)
  r("nl", "inverse.gaussian", "works", nl_start)
  r("nl", "beta", "works", nl_same)
  r("nl", "tweedie", "works",
    "Works, no brms reference: brms has no tweedie family. The body's maximum equals the linear predictor's (test-nl-family.R).")
  r("nl", "poisson", "works", nl_same)
  r("nl", "negbinomial", "works", nl_same)
  r("nl", "negbinomial2", "works", nl_same)
  r("nl", "nbinom1", "works",
    "Works, no brms reference: brms has no nbinom1 family. The body's maximum equals the linear predictor's (test-nl-family.R).")
  r("nl", "geometric", "works", nl_same)
  r("nl", "com_poisson", "works", nl_same)
  r("nl", "compois", "works",
    "Works, no brms reference: brms's com_poisson is the mode form, a different family. The body's maximum equals the linear predictor's (test-nl-family.R).")
  r("nl", "binomial", "works", nl_same)
  r("nl", "bernoulli", "works", nl_same)
  r("nl", "beta_binomial", "works", nl_same)
  r("nl", "zero_inflated_beta_binomial", "works", nl_same)
  r("nl", "zero_inflated_poisson", "works", nl_same)
  r("nl", "zero_inflated_negbinomial", "works", nl_same)
  r("nl", "zero_inflated_binomial", "works", nl_same)
  r("nl", "zero_inflated_beta", "works", nl_same)
  r("nl", "zero_one_inflated_beta", "works", nl_same)
  r("nl", "xbeta", "works", nl_same)
  r("nl", "ordbeta", "works", nl_same)
  r("nl", "hurdle_poisson", "works", nl_same)
  r("nl", "hurdle_negbinomial", "works", nl_same)
  r("nl", "hurdle_gamma", "works", nl_same)
  r("nl", "hurdle_lognormal", "works", nl_same)
  r("nl", "cumulative", "works", nl_ord)
  r("nl", "hurdle_cumulative", "works",
    "As for cumulative(): the body is the latent predictor, and a body constant at the start is restarted, and a warning names it if no restart leaves it. Log density identical to brms 2.23.0's Stan program at three points without disc. With disc, brms through 2.23.0 stopped on every top-category row (it tested y == nthres + 2, and the top is nthres + 1); with that test patched the log density was identical. brms 2.24.0 tests y == nthres + 1 (#1952).")
  r("nl", "sratio", "works", nl_ord)
  r("nl", "cratio", "works", nl_ord)
  r("nl", "acat", "works", nl_ord)
  r("nl", "categorical", "works", nl_multi)
  r("nl", "multinomial", "works", nl_multi)
  r("nl", "dirichlet_multinomial", "works", nl_multi)
  r("nl", "dirichlet", "works", nl_multi)
  r("nl", "dirichlet2", "works", nl_multi)
  r("nl", "logistic_normal", "works", nl_multi)
  r("nl", "von_mises", "works", nl_same)
  r("nl", "frechet", "works", nl_same)
  r("nl", "gen_extreme_value", "works", nl_same)
  r("nl", "discrete_weibull", "works", nl_same)
  r("nl", "quantile_elf", "works",
    "The body is the location mu, as for asym_laplace(). brms has no such family to compare with. A two-parameter exponential body fits at code 0 with no warning.")
  r("thres()", "nl", "works", nl_ord)
  r("nl", "disc", "works", nl_ord)
  r("nl", "equidistant", "works", nl_ord)
  r("nl", "sum_to_zero", "works", nl_ord)
  r("nl", "mixture", "works", nl_multi)
  r("nl", "mvbf", "works",
    "Each response keeps its own body and parameters. Log density identical to brms 2.23.0's Stan program at three points (test-nl-brms.R).")
  r("cs_pred()", "nl", "refused",
    "Refused, as brms does: in an nlpar's formula in brms's words, in the body because brms writes cs() into the Stan program as a call to a function that does not exist, and its compile fails.")
  r("nl", "kind:method", "untested", "")
  r("nl", "fitted", "works", "")
  r("nl", "predict", "works",
    "Point predictions and se.fit work: the delta method through the body's taped Jacobian, which fitted()'s Est.Error and conditional_effects() read too. A me() value or a gp() kriging variance that a nonlinear parameter reads enters at first order. Under allow_new_levels = TRUE, se.fit at a new level that a body reads is refused by class (frmtmb_nl_new_level); fitted() integrates over that level's effects.")
  r("nl", "cens()", "works", "Verified by a tiny fit.")
  r("nl", "ps()", "works",
    "The reason ps() exists: a penalized block whose VALUE the body consumes, so that a population curve can be warped per subject rather than added to a predictor. Verified against a plain-R port of the likelihood of D'Alessandro, Thoresen and Sorensen (2026) on brokenstick::smocc_200: the joint negative log density agrees to 9.4e-11 absolute (2.6e-14 relative) at the optimum and to 6.0e-10 at a perturbed parameter vector.")
  r("ps()", "predict", "works",
    "The knots are frozen on the frame, so newdata is evaluated on the fitted basis; the body is re-evaluated at the new data exactly as any nonlinear body is. Verified: a grid over a sub-range gives the same curve as the full grid.")
  r("ps()", "simulate", "works",
    "The block's coefficients are drawn like any other random-effect block and the body is evaluated at the draw.")
  r("ps()", "frm_lp_basis", "works",
    "The route to a standard error on a warped curve. A is the Jacobian of the body with respect to the block's coefficients, taped rather than perturbed, and it agrees with a central difference of predict() to 1e-5 on the package's own test model.")
  r("ps()", "REML", "refused",
    "REML integrates the fixed coefficients out, and a ps() block puts its own null space among them inside a body that is nonlinear in it. Refused by name.")
  r("ps()", "quadrature", "refused",
    "Marginalizing the block by Gauss-Kronrod means integrating over a whole curve, and the rule takes one scalar random effect at a time. Refused by name.")
  r("ps()", "profile", "refused",
    "Profiling assumes the objective is quadratic in the fixed coefficients, which a nonlinear body makes it not. Refused by name.")
  r("ps()", "importance", "refused",
    "Inherited: the importance correction refuses EVERY nonlinear predictor, because a body mixes parameter values with raw data columns and the corrected objective evaluates it once per draw. Not a restriction of ps().")
  r("ps()", "mvbf", "refused",
    "The block reaches the body through the per-call evaluation frame, and which response's frame that is has not been measured. Refused by name rather than guessed at.")
  r("ps()", "kind:aterm", "untested",
    "Nothing about an addition term meets a ps() block: the block contributes to a linear predictor's VALUE and an addition term reshapes the response's density. Not exercised.")

  ## frm_lp_basis(): the same rows frm_curve() has, because they are the
  ## same rows. The two that are worth naming are rr and gp.
  r("frm_lp_basis", "s()", "works",
    "The case the seam exists for: a penalized smooth's wiggly part is a random-effect block, so A spans b and V is the joint covariance. Verified against frm_linpred(se.fit = TRUE) at 2.8e-17 relative on a s(x, k = 8) + (1 | g) fit at both re_formula = NA and re_formula = NULL.")
  r("frm_lp_basis", "smooth", "works",
    "The same thing named as a covariance structure rather than as a formula term.")
  r("frm_lp_basis", "nl", "works",
    "A is a JACOBIAN rather than a design, taped from the body against the coefficients it reaches through. frm_linpred(se.fit = TRUE) stays refused for a nonlinear predictor and this is the route. Verified against a central difference of predict() at 4.5e-10, which is the finite difference's own error.")
  r("frm_lp_basis", "rr", "works",
    "A reduced-rank block's loadings live in theta, so a design over (beta, b) alone is incomplete. A carries the loading columns through rr_jacobians() and coef_pos names their theta rows, so a caller gets the whole delta method rather than discovering a piece is absent.")
  r("frm_lp_basis", "gp", "works",
    "An exact gp() at an unseen position contributes a kriging variance that is not coefficient uncertainty at all. It is returned in extra_var, separately, rather than folded into A V A', and with extra_cov = TRUE as its full covariance across the rows, which every unseen row of one field shares; a difference between two grids reads the cross block of one call on the stacked grid.")
  r("frm_lp_basis", "predict", "works",
    "frm_linpred(se.fit = TRUE) is written as a consumer of it, which is the test that the shape is right: var(eta) is rowSums((A %*% V) * A) + extra_var.")

  ## frm_curve() and its difference curve, which read frm_lp_basis()
  r("frm_curve", "s()", "works",
    "The case frm_curve() is for. The penalized smooth's wiggly part is a random-effect block, so the curve covariance needs the joint covariance of the fixed and random coefficients; frm_curve() assembles it and checks it against frm_linpred(se.fit = TRUE) on every call.")
  r("frm_curve", "smooth", "works",
    "Same thing named as a covariance structure rather than as a formula term.")
  r("frm_curve", "t2()", "works",
    "A t2() tensor smooth is several random-effect blocks rather than one, and the assembly is per COEFFICIENT rather than per block, so nothing changes. Verified on a two-dimensional t2() fit.")
  r("frm_curve", "gp", "works",
    "An exact gp() at an unseen position contributes a kriging residual that is not coefficient uncertainty at all. frm_lp_basis(extra_cov = TRUE) returns its covariance across the grid, which every unseen row of one field shares, and the band, the derivative and the feature read it beside A V A'. Until it did, the simultaneous band drew from A V A' and divided by a standard error that carried the residual: on y ~ fac + gp(x), 60 points on [0, 6], a grid on [7, 12] got a critical value of 2.022 where the draw standardized by its own scale gives 2.330 and the whole covariance 2.431. The nugget, 1e-6 of the sd^2 on the correlation, is white noise with no derivative, and the derivative and the feature leave it out.")
  r("frm_curve", "rr", "works",
    "Both re_formula settings, since frm_curve() reads frm_lp_basis() instead of rebuilding the design. A reduced-rank block's loadings live in theta, so a design over (beta, b) alone is INCOMPLETE; the unit-perturbation rebuild frm_curve() used could not see the derivative with respect to the loadings and its standard errors came out 27 percent away from frm_linpred(se.fit = TRUE)'s at re_formula = NULL, which the covariance check refused. frm_lp_basis() carries the loading columns through rr_jacobians(). Measured on a 5-trait rr(d = 2) fit over 60 groups: agreement 0.0e+00 at re_formula = NA (5 columns) and at re_formula = NULL (134 columns, 9 of them theta).")
  r("frm_curve", "predict", "works",
    "The design A, the joint covariance V at A's columns and the extra covariance come from ONE frmtmb::frm_lp_basis() call on the grid, and the pointwise standard error is checked against frm_linpred(se.fit = TRUE) on every call, with the same re_formula and allow_new_levels. Agreement is at machine precision: 2.2e-16 relative on the curve-inference vignette's model.")
  r("frm_curve", "autoscale", "works",
    "Measured, and it is a consequence of reading core's cached covariance rather than recomputing one. An autoscaled fit carries par_units and its covariance comes from autoscale_sdreport(), which reparameterizes; a fresh RTMB::sdreport() would not, and frm_curve() used to call one. On y ~ s(x, k = 10) + z with z at scale 1e6, par_units spans 9.7e-07 to 1 and frm_curve() agrees with frm_linpred(se.fit = TRUE) to 3.7e-16 absolute, cov_rel_error 6.7e-15.")
  r("frm_curve", "REML", "untested",
    "Under REML the fixed effects are integrated out and beta joins the joint precision as a random block. The assembly reads the joint precision by row name and should follow it there, and the built-in check would catch it if it did not. Not exercised.")
  r("frm_curve", "mvbf", "untested",
    "A multivariate fit reaches the right linear predictor through resp =, which is passed through to predict(). Not exercised.")
  r("frm_curve", "nl", "works",
    "A nonlinear body is not linear in its coefficients, so the linearity probe frm_curve() used to run refused it; frm_lp_basis() tapes the body instead and returns d eta / d coef as a Jacobian. frm_linpred(se.fit = TRUE) is still refused for a nonlinear predictor, so there is NO second route to check against: cov_rel_error comes back NA and print() says the check did not run. Measured on the warped-growth model of D'Alessandro, Thoresen and Sorensen (2026) fitted to brokenstick::smocc_200, and on a smaller ps() fit whose Jacobian agrees with a central difference of predict() to 1e-5.")
  r("frm_curve_contrast", "s()", "works",
    "The case it is for. On y ~ fac + s(x, by = fac, k = 8) at n = 400 the difference agrees with gratia::difference_smooths(group_means = TRUE) on the same mgcv ML fit to 1.95e-08, which is 1.5 times the gap between the two packages' own fitted curves (1.29e-08) and so is the fit difference rather than a method difference. The attribution is provable rather than argued: the difference's disagreement with gratia equals the difference of the two curves' own disagreements to 5.55e-16. The standard errors agree to 1.56 percent, which sits BETWEEN curve A's 1.49 and curve B's 3.11 rather than below both, and does the same under unconditional = TRUE (1.32 between 1.15 and 1.58). mgcv's Vp is conditional on the smoothing parameter and the joint precision frm_curve() inverts is not; nothing measurable cancels, and the difference tracks the better curve. Simultaneous-band coverage of the true difference over the whole grid is 0.970 over 200 seeds (binomial mcse 0.0154) against a pointwise band's 0.685.")
  r("frm_curve_contrast", "smooth", "works",
    "Same thing named as a covariance structure. The two designs must sit at the same rows of the joint covariance for the subtraction to mean anything; coef_pos is compared on every call and a mismatch refuses rather than pairing the wrong columns.")
  r("frm_curve_contrast", "nl", "works",
    "Measured on a two-ps() nonlinear body, y ~ lev + ps(t) + b1 w + b2 w t + ps(z), differencing across w. frm_lp_basis() tapes the body and returns a Jacobian per grid, and the difference of two Jacobians is the Jacobian of the difference because the subtraction is linear. frm_linpred(se.fit = TRUE) is refused for a nonlinear predictor, so cov_rel_error is NA here for the same reason it is NA for one curve, and print() says so.")
  r("frm_curve_contrast", "ps()", "works",
    "Both grids are checked against the frozen knot span, and each message says which grid raised it. frm_curve_feature()'s second span gate asks whether a column other than the search variable varies DOWN each grid; it does NOT ask whether the two grids differ from one another, which they always do. Measured on the fixture above: a clean difference curve is accepted with no warning, and an out-of-span row in row 10 of either grid refuses by name.")
  r("frm_curve_contrast", "predict", "works",
    "Two calls rather than one, one per grid, and both are the covariance check. What frm_linpred(se.fit = TRUE) cannot supply is the covariance BETWEEN the grids, which is the whole content of a difference, so the check licenses the two designs and not the difference's own standard error.")
  r("frm_curve_contrast", "gp", "works",
    "One frm_lp_basis(extra_cov = TRUE) call on the stacked grid rbind(newdata, contrast) returns the kriging covariance between the two grids, so a difference carries var(r1) + var(r2) - 2 cov(r1, r2): two grids at the same gp() position cancel it exactly, and two at different positions carry what is left. Matches the closed form built from the fitted kernel to 1e-6 relative on y ~ fac + gp(x), also on a mirrored grid, where the two kriging variances agree to 1.11e-16 and the residuals are different draws. Before, sp_same_latent() decided on the design whether the residual cancelled and refused everything else, including y ~ fac + s(x, by = fac) + gp(x) contrasted across fac, whose gp() columns are bit-identical. A new grouping level works the same way: the same unseen level in both grids is one draw and cancels, two different ones add.")
  r("frm_curve_contrast", "frm_lp_basis", "works",
    "The whole implementation is two reads of that seam and one subtraction. Where core has a second route to the answer, the two agree bit for bit: on y ~ fac * x with no random effect the difference standard error is identical() to the one formed from vcov() and the same contrast matrix.")
  r("frm_curve_contrast", "t2()", "untested",
    "Nothing about a tensor smooth argues against it, since the assembly is per coefficient rather than per block, but no difference was taken across one.")
  r("frm_curve_contrast", "rr", "untested",
    "A reduced-rank block's loading columns reach A through rr_jacobians() and would subtract like any other column. Not exercised.")
  r("frm_curve_contrast", "mvbf", "untested",
    "resp = is passed to both grids alike. Not exercised.")
  r("nl", "kind:covstruct", "works",
    "A nonlinear parameter may carry its own random effects.")

  ## mixture -----------------------------------------------------------------
  r("mixture", "mvbf", "untested", "")
  r("mixture", "rescor", "refused",
    "Refused: rescor = TRUE requires gaussian responses, and a mixture is not one.")
  r("mixture", "mi()", "conditional",
    "frm() fits the rows no density reads. A value another density reads is refused: it has one mode per component, so the Laplace approximation has no single mode to expand about, as under REML. brms 2.24.0 samples that model, and so does frmtmb.sample::frm_sample(), on the components' chart when they share one.")
  r("mixture", "se()", "refused",
    "Refused: a mixture does not declare se() even when its components do. Reading the term is only half of what se() means; the other half is that the residual scale it replaces is mapped out, and that step names the dpar `sigma`, which sigma1 and sigma2 are not. Measured before the refusal was made explicit: mixture(gaussian, gaussian) with se() fitted with both component sigmas at their starting value and every standard error NaN.")
  r("mixture", "weights()", "works", "Verified by a tiny fit.")
  r("mixture", "quantile_elf", "works",
    "A mixture of two quantile_elf() components with each quantile held fits at code 0 with no warning, and each location lands on its component. brms has no such family.")
  r("mixture", "simulate", "conditional",
    "Works only when every component family has a simulator.")
  r("mixture", "kind:covstruct", "untested", "")

  ## specials ------------------------------------------------------------------
  r("mo()", "kind:family", "conditional",
    "The monotonic variable must be an ordered factor or an integer, coded from its minimum as brms codes it: two categories are a linear term in the code (brms's Jmo = 1), and one category is 0 on every row with a coefficient the data do not determine (Jmo = 0, which brms and frm_sample() cannot sample); new data must be whole numbers in the fitted range. An interaction (mo(x):z, mo(x) * f, mo(x) * z * w) codes the columns brms's special-term model matrix codes, each with its own simplex and coefficient; a factor multiplier gives one column per contrast, or per level without the main term. Through brms 2.23.0 the Stan code for a factor multiplier was wrong, and a factor of three or more levels stopped (brms#1828); brms 2.24.0 writes one term per column. A group-level term, (mo(x) | g), varies a population-level mo() column, which it requires; quadrature = TRUE and importance are refused with one.")
  # A rule may not name the same feature twice: the resolved table
  # holds unordered pairs of DISTINCT features, so a self-pair row
  # could never match. mo() x mo() lives in the note below instead.
  r("mo()", "mi_pred()", "refused",
    "Refused: mo() cannot interact with another mo() or mi() term. Two mo() terms may appear in one formula, but not crossed with each other.")
  # override: the sparse_x / autoscale sweeps claim "works" for every
  # special at the same signature. Nothing checks mo(), s() or gp()
  # under those modes, so the untested claim governs.
  r("mo()", "kind:mode", "untested", "", override = TRUE)
  r("mo()", "REML", "works", "Verified by a tiny fit.")
  r("mo()", "profile", "works", "Verified by a tiny fit.")
  r("mo()", "predict", "conditional",
    "New data must stay inside the fitted category range; unknown categories are refused.")
  ## me() ----------------------------------------------------------------
  # brms's noise-free predictor, me(x, sdx, gr = ): latent values
  # integrated by the Laplace approximation, one set per distinct call,
  # shared across dpars and responses (R/me.R, test-me.R).
  r("me()", "kind:family", "works",
    "Verified: the latent values enter the linear predictor, so the family only sees the predictor. For a gaussian response with linear me() terms the Laplace approximation is exact and logLik() equals the closed-form multivariate-normal likelihood; an interaction of me() terms or another family makes it approximate. The noisy variable and its SD must be numeric and the SD positive (brms's messages), and an interaction multiplier must be one numeric column.")
  r("me()", "mo()", "conditional",
    "Both may appear in one formula as separate terms. One interaction cannot hold both: mo(x):me(z, sz) is refused by name.")
  r("me()", "mi_pred()", "conditional",
    "Both may appear in one formula as separate terms, and their latent values share one inner vector (verified by a fit). One interaction cannot hold both: mi(x):me(z, sz) is refused by name.")
  r("me()", "mi()", "works",
    "Verified: a model may carry an mi() response and me() terms; the latent values of both are integrated together.")
  r("me()", "kind:covstruct", "conditional",
    "Random-effect terms sit beside me() terms and are integrated together (verified with (1 | g)). me() inside a group-level term, (me(x, sx) | g), is refused by name: a varying slope on a latent predictor has no implementation.")
  r("me()", "kind:mode", "untested", "", override = TRUE)
  r("me()", "REML", "conditional",
    "Runs (verified by a tiny fit), but REML integrates a mu me() coefficient together with the latent values it multiplies, so the integrand is not gaussian and even for a gaussian response the criterion is the Laplace-approximated integrated likelihood, not the exact restricted likelihood.")
  r("me()", "profile", "works",
    "Verified: control profile = TRUE gives the same logLik as the default fit to optimizer tolerance.")
  r("me()", "autoscale", "works",
    "Verified: the fit is identical with and without autoscale; the placeholder columns of the me() terms carry no scale.")
  r("me()", "sparse_x", "works",
    "Verified: the sparse design gives the same estimates.")
  r("me()", "quadrature", "refused",
    "Refused: the latent values are one integral each, not the one scalar random effect the rule marginalizes.")
  r("me()", "importance", "refused",
    "Refused: the latent values have no grouping factor to give them a per-group proposal.")
  r("me()", "prior", "works",
    "Verified: the me() coefficients are class \"b\" coefficients, e.g. coef = \"mexsx\", and brms's classes meanme, sdme and corme put brms's densities on the latent mean, the latent sd and the correlation of the terms that share a gr =; get_prior() lists brms's rows, and a brms table's rows apply as written.")
  r("me()", "mvbf", "works",
    "Verified: one set of latent values per distinct me() call is shared by every response that uses it, as in brms. set_mecor() is one setting for the whole model.")
  r("me()", "rescor", "works", "Verified by a tiny fit.")
  r("me()", "nl", "conditional",
    "me() belongs in a nonlinear parameter's linear formula, a ~ me(x, sx). In the nonlinear body it is refused by name.")
  r("me()", "mixture", "untested",
    "A mixture fit with a me() term runs; nothing checks its estimates.")
  r("me()", "fitted", "works",
    "In-sample, fitted() uses the latent modes (brms with save_pars(latent = TRUE)). On new data the estimate is the mean of the expected response over the N(x, sdx) draw brms makes there, by Gauss-Hermite on the response scale; Est.Error carries that draw's variance and the Q columns its quantiles. Beside a latent residual or a new level's effects the mean is over every draw at once, each moving the predictors that read it. A lognormal whose sigma reads the draw has an infinite exact mean: Estimate and Est.Error are NA there, with a warning of class frmtmb_mean_not_finite. New data must hold sdx, as brms requires. A row with no noisy value or SD reads NA with a warning, where brms reads NaN and warns.")
  r("me()", "predict", "works",
    "In-sample, the latent modes. On new data each replicate draws the latent value from N(x, sdx), per row or per me(gr = ) level, as brms 2.24.0 does, under propagate_error = FALSE too. Two responses or two dpars read one latent value, a stated divergence: brms draws one per predictor against its own Stan program. New data must hold sdx. A row with no noisy value or SD reads NA with a warning, where brms reads NaN and warns.")
  r("me()", "marginaleffects", "conditional",
    "The default vcov gives the warning of class frmtmb_interop_se_part. The standard error of a level holds no variance of a new row's latent value, which is in no coefficient: every row reads as new, and get_vcov() gets no rows. A test of a coefficient is right, and so is a slope or contrast on an identity link. frm_linpred(se.fit = TRUE) and fitted() carry the variance; vcov = FALSE gives the estimates alone. A response-scale call on a row whose mean is infinite (a lognormal whose sigma reads the draw) is refused with class frmtmb_interop_mean_na.")
  r("kind:covstruct", "marginaleffects", "works",
    "Verified against fitted(): get_coef() holds the group-level effects at their modes, and get_vcov() their joint covariance with the coefficients and the variance parameters, so the standard error of a level is fitted()'s Est.Error (crossed, nested, ||, mm(), |ID| across dpars, a zero-inflation dpar, mvbf, cumulative()), and an average, slope or contrast holds the same uncertainty. Under re_formula = NA they leave get_coef(), and hypotheses() on the fit itself, joint = TRUE among them, tests the coefficients alone. A grouping level the fit did not see, from predictions(), slopes() and comparisons() alike, and a fit with quadrature = TRUE or importance =, warn with class frmtmb_interop_se_part: no parameter holds that variance. A cluster sandwich (~ g) makes the outer part of the effects' variance robust; HC0 and HC1 are refused on a mixed fit.")
  r("s()", "marginaleffects", "works",
    "Verified against fitted(): get_coef() holds the smooth's coefficients at every re_formula, so the standard error of a level is fitted()'s Est.Error.")
  r("t2()", "marginaleffects", "works",
    "Verified against fitted(), as for s(): get_coef() holds the smooth's coefficients.")
  r("gp_pred()", "marginaleffects", "conditional",
    "get_coef() holds the field's coefficients, and for an exact gp() its sdgp and lscale, which the field sdgp L z reads, so the standard error of a level at or between the data is fitted()'s Est.Error. At a position the fit did not see, an exact gp() has a kriging variance that no parameter holds: get_predict() warns with class frmtmb_interop_se_part and counts the rows where it is more than 1e-4 of the field's variance. The delta method is far from brms there: an average slope on a gaussian field reads 0.031, where brms's posterior SD is 0.154.")
  r("me()", "simulate", "works",
    "Simulates the response at the latent modes, as for a random effect's conditional modes; the noisy variable itself is data and is not simulated. On new data each replicate draws the latent value from N(x, sdx), as predict() does.")
  r("me()", "residuals", "works",
    "Residuals are taken against the fitted values at the latent modes.")
  r("me()", "residuals_osa", "works",
    "Verified by a tiny fit: the latent values are inner parameters of the one-step-ahead predictions like any random effect.")
  r("me()", "emmeans", "works",
    "The reference grid predicts on new data, so the noisy variable enters at its grid value and the standard error carries the N(x, sdx) draw that brms's draws carry, also in a contrast, as brms's does. The grid holds sdx at its mean, as brms's does.")
  r("me()", "confint_profile", "works",
    "Verified: profile intervals for a me() coefficient.")
  r("me()", "hypothesis_profile", "untested", "")

  r("cs_pred()", "kind:family", "refused",
    "Refused, in brms's words: \"Category specific effects are not supported for this family.\" cs() needs an ordinal family.")
  r("cs_pred()", "group:ordinal_cs", "works",
    "A cs() term is expanded by model.matrix() as brms expands its Xcs, so a factor or character predictor gives treatment-contrast dummies with one coefficient per dummy per threshold (bcs_fb[k]), and new data are recoded against the fit's levels. A column written on both sides (y ~ x + cs(x)) is refused: it is not identified, and brms fits it. A group-level term takes cs() alone on the left of its bar, (cs(x) | g): one coefficient per threshold for each level, r_g[1,x[k]] in brms's name, with one covariance over all of them (|| for none). It is refused with mm() and gr(by = ).")
  r("cs_pred()", "cumulative", "works",
    "As brms 2.24.0 fits it, with brms's warning that the effects are experimental: row i reads the thresholds tau_k - cs_ik, brms's Intercept - transpose(mucs[n]). The log density equals brms 2.23.0's compiled program to at most 0.9 ulp at the optimum and at three perturbed points on six shapes: the logit and the probit, a predictor beside cs(), two cs() terms, a factor in cs(), disc ~ 0 + z, equidistant thresholds and a mixture with sratio(); at the 6 of 24 points whose offsets cross two thresholds on some row both are NaN. Rows whose offsets make two thresholds cross have a negative category probability: their density is NaN, as brms's is, their fitted() probabilities are NaN where brms returns the negative difference, and simulate() gives NA there; predict() gives NA proportions for a row that crosses at the estimates, and for a row that crosses only in some of its simulated parameter draws the proportions over the others, with a warning that counts the draws dropped. With thres(gr = ) it is refused, as in brms.")
  r("cs_pred()", "hurdle_cumulative", "works",
    "As brms fits it, with brms's warning that the effects are experimental: the offsets come off each row's thresholds, and the log density equals brms 2.23.0's compiled probit program to at most 0.8 ulp, with and without disc and hu predictors (brms's logit program reads the top category out of range, upstream brms-1). Rows whose offsets make two thresholds cross have a negative category probability: their density is NaN, as brms's is, their fitted() probabilities are NaN where brms returns the negative difference, and simulate() gives NA there; predict() gives NA proportions for a row that crosses at the estimates, and for a row that crosses only in some of its simulated parameter draws the proportions over the others, with a warning that counts the draws dropped. With thres(gr = ) it is refused, as in brms.")
  r("cs_pred()", "frm_curve", "works",
    "One curve per threshold, eta + cs_k, in a column .eta, as brms's posterior_linpred() has one layer per threshold; dpar = \"mu\" is the shared part. The band and frm_curve_deriv() read the term's coefficients, and frm_curve_feature() searches each curve.")
  r("cs_pred()", "mixture", "works",
    "An ordinal mixture takes cs() in the formula of each component, each with coefficients of its own (bcs_mu1_x[k]); a cumulative() or hurdle_cumulative() component warns as brms warns, once per component. Verified against brms 2.23.0's compiled program.")
  r("gp_pred()", "kind:mode", "untested", "", override = TRUE)
  # gp()'s own arity limits used to sit on a gp_pred() x gp_pred()
  # self-pair row, which the resolved table cannot hold; every gp()
  # model has a family, so they are stated here instead.
  r("gp_pred()", "kind:family", "works",
    "gp() takes 1 to 3 variables and brms's arguments by, k, iso, gr, cmc, scale and c, evaluated in the formula environment; c may be a vector with one entry per dimension, and iso defaults to TRUE as in brms. A factor by fits one GP per level (cmc = TRUE) or contrast GPs (cmc = FALSE), each scaled over its own rows with its own sdgp and lscale under brms's names; a numeric by multiplies one GP; a by-level the fit never saw is refused, as brms refuses it. cov = takes brms's four kernels, \"exp_quad\", \"matern52\", \"matern32\" and \"exponential\" (also \"matern12\"), exact and approximate, with brms's kernels and spectral densities. Several gp() terms may appear in one formula.")
  r("s()", "kind:mode", "untested", "", override = TRUE)
  r("s()", "kind:family", "works", "")
  r("t2()", "kind:family", "works", "")
  r("s()", "prior", "works",
    "brms's class \"sds\", coef the term as written. Class \"sd\" does not reach a smooth. Equal to brms 2.23.0's log_prob at three points up to one offset, gradient 1.6e-13.")
  r("t2()", "prior", "works",
    "brms's class \"sds\", coef the term as written: one density per penalty.")

  ## covariance structures -------------------------------------------------------
  #
  # Each structure states its own condition against everything. The
  # condition is a property of the structure, not of what it is paired
  # with, so these carry override = TRUE: at the blanket signature they
  # must outrank the permissive and untested defaults above, and a
  # structure that needs num_factor() coordinates or a level order must
  # not be reported as unconditionally working. They are written one
  # name per rule rather than by group, so that every structure's
  # condition carries the same authority.
  r("group:positional", "kind:special", "conditional",
    "Positional structures take the lag from the level order, not from the level value.")
  r("ar1", "*", "conditional",
    "ar1() reads the level order. Over gapped integer levels it keeps positional semantics and warns. Use ou() over num_factor() for irregular spacing.",
    override = TRUE)
  r("hetar1", "*", "conditional",
    "hetar1() reads the level order. Over gapped integer levels it keeps positional semantics and warns.",
    override = TRUE)
  r("ou", "*", "conditional",
    "ou() is the irregular-spacing structure. Build the levels with num_factor() so the metric distance is recoverable.",
    override = TRUE)
  for (cs in frmtmb_compat_groups_lst$spatial) {
    r(cs, "*", "conditional",
      "Spatial structures need coordinates built with num_factor(x, y).",
      override = TRUE)
  }
  r("gr_prec", "*", "conditional",
    "gr(prec = Q) takes correlated slopes; the block precision is the Kronecker product of Q and the inverse term covariance, so it stays as sparse as Q. Q needs dimnames covering every grouping level, and belongs in data2 = list(Q = Q). Terms sharing an |ID| key over the same factor and the same Q merge into one such block. An uncorrelated term, (0 + f || gr(g, prec = Q)), is one block per column of its design, a factor's columns too, as brms fits it.",
    override = TRUE)
  # car() and spde(), the sparse Gaussian Markov random fields, are
  # frmtmb.spatial's, which contributes their rows
  r("gr_cov", "*", "conditional",
    "gr(cov = A) accepts correlated slopes; the block covariance is the Kronecker product of A and the term covariance. A needs dimnames covering every grouping level, and belongs in data2 = list(A = A). Terms sharing an |ID| key over the same factor and the same A merge into one such block, which is the same model as writing the traits long with a single gr() term. An uncorrelated term, (0 + f || gr(g, cov = A)) or (0 + f | gr(g, cov = A, cor = FALSE)), is one block per column of its design, a factor's columns too, with its own sd over A, as brms fits it (r_1_k = sd_1[k] * (Lcov_1 * z_1[k])).",
    override = TRUE)
  r("equalto", "*", "conditional",
    "equalto(x + 0 | g, V) fixes the term covariance to V, which must be square and match the term dimension, and belongs in data2 = list(V = V).",
    override = TRUE)
  r("rr", "*", "conditional",
    "rr() gives a reduced-rank block; the rank d must not exceed the term dimension.",
    override = TRUE)
  r("rr", "sparse_x", "works",
    "Verified: identical estimates with and without a sparse fixed-effect design.")
  r("rr", "REML", "works", "Verified by a tiny fit.")
  r("smooth", "*", "conditional",
    "smooth is the internal structure behind s() and t2(); it is not written directly in a formula.",
    override = TRUE)
  for (cs in frmtmb_compat_groups_lst$latent_gp) {
    r(cs, "*", "conditional",
      "gp() and hsgp() are predictor specials, not bar terms. Write gp(x), not (gp(x) | g).",
      override = TRUE)
  }

  ## post-fit methods --------------------------------------------------------------
  r("simulate", "kind:family", "works",
    "The family supplies a simulator.")
  # No group of simulator-less families: test-simulate-density.R reads
  # that gap off the family registry and finds none: cox(), which
  # has no simulator, is in frmtmb.survival and brings its own rule. The
  # group this replaces also listed tweedie, compois and hurdle_poisson,
  # whose simulators work.
  r("simulate", "group:ordinal", "works",
    "Draws come back as an ordered factor carrying the response's own levels, not as 1..K codes.")
  r("simulate", "multinomial", "works",
    "Draws come back as an n x K count matrix carrying the response's column names; needs trials().")
  r("simulate", "dirichlet_multinomial", "works",
    "Draws come back as an n x K count matrix carrying the response's column names; needs trials(). Each row's probabilities are a Dirichlet draw with mean softmax(mu) and precision phi, then the counts are multinomial, as brms's posterior_predict() draws them.")
  r("simulate", "categorical", "works",
    "Draws come back as an UNORDERED factor carrying the response's own levels: the categories have no order, so restoring them as an ordered factor would claim one the model never used.")
  r("simulate", "group:simplex", "works",
    "Draws come back as an n x K matrix of proportions, rows on the simplex, columns named by the response's categories: Dirichlet draws by gamma normalization, logistic-normal draws by a multivariate normal draw on the log-ratio scale, as brms's posterior_predict() draws them.")
  r("residuals", "group:simplex", "refused",
    "Refused for every type, as brms refuses predictive errors for every polytomous family: a row of proportions has no scalar residual. Compare predict(fit) with the observed proportions.")
  r("residuals_osa", "group:simplex", "refused",
    "Refused with residuals() as a whole: a one-step-ahead residual is a scalar CDF value, and a composition has none.")
  r("fitted", "group:simplex", "conditional",
    "dirichlet() and brmsfamily(\"dirichlet2\") return brms's n x 4 x K array of category means, layers named P(Y = k), with delta-method standard errors. logistic_normal() is refused in brms's words: its mean has no closed form.")
  r("predict", "group:simplex", "conditional",
    "Returns brms's n x 4 x K summary of simulated compositions, layers named by category. type = \"response\" in frm_linpred() is the category means of fitted(), and refused for logistic_normal(); frm_linpred(dpar = \"mu<k>\") gives one category's predictor.")
  r("simulate", "von_mises", "works",
    "Best and Fisher's rejection sampler, vectorized over per-row mu and kappa, so a distributional kappa simulates. RTMBdist::rvm() takes scalar parameters only and is not used.")
  r("residuals_osa", "kind:family", "conditional",
    "A core family with a CDF takes osa_method = \"cdf\", except an untruncated, uncensored, unweighted gaussian(), which takes fullGaussian: each row is read against its own fitted CDF, so with no group-level term the residual is the randomized quantile residual of the fit. With one, TMB integrates each row by the Laplace approximation, whose error is largest on the first row of each group: up to 0.15 under (1 | g) against the exact one-step predictive. A family without a CDF needs its observation registered through OBS() and a density that takes the osa object, and a discrete one without a CDF needs discreteSupport.")
  r("residuals_osa", "group:point_mass", "refused",
    "Refused by name: the density branches on y == 0 for its point mass, and oneStepPredict() hands it an observation object with no comparison operator. Through 0.63.0 each of these failed there with base R's own message. Use residuals(type = \"pearson\") or dharma_residuals().")
  r("residuals_osa", "zero_inflated_poisson", "works",
    "osa_method = \"cdf\" reads the count as data, point mass included, and randomizes over its own step of the fitted CDF.")
  r("residuals_osa", "zero_inflated_negbinomial", "works",
    "osa_method = \"cdf\" reads the count as data, point mass included, and randomizes over its own step of the fitted CDF.")
  r("residuals_osa", "zero_inflated_binomial", "works",
    "osa_method = \"cdf\" reads the count as data, point mass included, and randomizes over its own step of the fitted CDF.")
  r("residuals_osa", "zero_inflated_beta_binomial", "works",
    "osa_method = \"cdf\" reads the count as data, point mass included, and randomizes over its own step of the fitted CDF.")
  r("residuals_osa", "hurdle_poisson", "works",
    "osa_method = \"cdf\" reads the count as data, point mass included, and randomizes over its own step of the fitted CDF.")
  r("residuals_osa", "hurdle_negbinomial", "works",
    "osa_method = \"cdf\" reads the count as data, point mass included, and randomizes over its own step of the fitted CDF.")
  r("residuals_osa", "tweedie", "refused",
    "Refused by name: the mass at zero is invisible to the one-step integral of a density, and through 0.79.1 the generic route read NaN on 71 of 150 rows with no warning. Use dharma_residuals().")
  r("residuals_osa", "categorical", "refused",
    "Refused with residuals() as a whole: a one-step-ahead residual is a CDF value, and a nominal response has no CDF.")
  r("residuals", "categorical", "refused",
    "Refused: the categories carry no order, so no residual has a scale to live on. Compare fitted(fit), the n x K category probabilities, against the observed categories instead.")
  r("residuals_osa", "von_mises", "works",
    "osa_method = \"cdf\" reads the von Mises CDF on (-pi, pi]; it matches qnorm(F(y)) of the fitted distribution to 5e-14. Through 0.79.1 the generic route ran and was up to 4.45 off.")
  r("residuals_osa", "group:ordinal", "works",
    "oneStepGeneric over the discrete support 1..K; the result is a randomized quantile residual and matches the analytic one to 1e-13.")
  r("residuals_osa", "hurdle_cumulative", "refused",
    "Refused by name, as for the other point-mass families: the density branches on y == 0 for the hurdle. Use dharma_residuals().")
  r("residuals_osa", "cens()", "conditional",
    "Censored rows return NA: what is observed there is an event, not a value, so it carries no one-step CDF. The uncensored rows get residuals conditional on the censoring events, which needs one censoring point per side (type-I censoring). Row-varying censoring points and interval censoring are refused. An uncensored row is read inside the window (lo, hi] the censoring points leave, renormalized on F(hi) - F(lo). A count left-censored at lo is Y <= lo, so an uncensored count lies in lo + 1, ..., hi and is randomized over its own step; a core family with a CDF takes osa_method = \"cdf\" there.")
  r("residuals_osa", "trunc()", "conditional",
    "Each row is read inside its own window under the default osa_method = \"cdf\", so row-varying bounds work. Under oneStepGeneric (a family with no CDF) the bounds must be the same for every row, because TMB integrates over one domain.")
  r("residuals_osa", "weights()", "conditional",
    "A weight is a frequency, as in the fitted likelihood: the residual of a row of weight w is that of the last of w copies of it, given the other w - 1, and later rows are conditioned on all w. A row of weight 0 is NA. A weight between 0 and 1 gives the residual of a fresh copy of the row on a continuous response read off its CDF, and NA with a warning on a count, whose row mass TMB reads from the weighted density. Under osa_method = \"fullGaussian\", which a weighted gaussian() no longer takes by default, a weight is a precision, (y - mu) sqrt(w) / sigma.")
  r("residuals_osa", "kind:structure", "untested", "")
  r("emmeans", "kind:family", "conditional",
    "Takes brms's dpar =, nlpar =, resp =, epred = and re_formula = (see ?frmtmb-emmeans). A family with no mu needs dpar =. epred = TRUE needs one mean per row, so it is refused for the ordinal and categorical families.")
  r("emmeans", "asym_laplace", "conditional",
    "The means are the quantile regression's. Without random effects their standard errors are NaN, with a warning, because the family has no Hessian standard error: its log density is linear in mu on each side of its mode. For intervals see ?frmtmb-families, \"Quantile regression inference\".")
  r("emmeans", "nl", "works",
    "Verified: nlpar = gives that parameter's own linear predictor, and the whole mu goes through the taped Jacobian of the body, the delta method. The covariance agrees with a numerical Jacobian to 1.3e-7 relative, and the standard error over a parametric bootstrap of 1500 refits is 0.97 to 1.03 times the bootstrap one, on two models.")
  r("emmeans", "s()", "works",
    "The smooth's value at the grid is part of the means. The design basis used to leave it out.")
  r("emmeans", "t2()", "works",
    "The smooth's value at the grid is part of the means, as for s().")
  r("emmeans", "mo()", "works",
    "The monotonic variable joins the reference grid, and its contribution is part of the means. The design basis used to leave it out.")
  r("emmeans", "mi_pred()", "untested",
    "Takes the grid route through frm_lp_basis(), which needs the variable complete in the grid. Not exercised.")
  r("emmeans", "gp_pred()", "works",
    "Works. An exact gp() at a position the fit did not see adds its kriging covariance across the grid to V, through frm_lp_basis(extra_cov = TRUE), so a contrast between two rows at one position cancels it and a mean at an unseen position carries it, as brms's draws of the field do.")
  r("emmeans", "group:ordinal", "conditional",
    "Works on the LATENT linear predictor, emmeans's mode = \"latent\" convention for clm-like models: the intercept is dropped there (the K-1 thresholds take its place), so contrasts are on the latent scale and absolute means carry no threshold offset. For category probabilities use frm_linpred(fit, type = \"response\") or conditional_effects(), which are on a different scale from these means.")
  r("confint_profile", "kind:mode", "untested", "")
  r("hypothesis_profile", "kind:mode", "untested", "")
  r("predict", "kind:family", "conditional",
    "Rank-deficient designs drop aliased columns at fit time. New data that is not estimable from the retained columns predicts NA and warns.")
  r("predict", "group:ordinal", "conditional",
    "type = \"response\" returns an n x K matrix of category probabilities (rows summing to 1, columns named by the response's own levels), not a vector: an ordinal response has no mean. It equals fitted(). cs() terms are honored and re-evaluated on newdata. type = \"link\" gives the latent predictor, which is where se.fit is available; se.fit is refused on the response scale.")
  r("predict", "categorical", "conditional",
    "type = \"response\" returns an n x K matrix of category probabilities, columns named by the response's own levels and rows summing to 1, exactly as for the ordinal families; it equals fitted(). se.fit is refused there. Each category's latent predictor is frm_linpred(type = \"link\", dpar = \"mu<Level>\"), which is where se.fit works.")
  r("fitted", "kind:family", "conditional",
    "Needs a family with a mean function.")
  r("fitted", "categorical", "conditional",
    "Returns the n x K matrix of category probabilities, not a vector: a nominal response has no mean, so the modelled response is the category distribution. The frm_linpred(type = \"response\") == fitted() identity holds.")
  r("fitted", "multinomial", "works",
    "Returns brms's n x 4 x K array of expected counts, probability times the row's trials, layers named P(Y = <category>) as brms names them, with delta-method standard errors through the softmax; the Wald bounds are held between 0 and the trials. newdata needs its trials() column, as in brms. Through 0.71.0 it was refused.")
  r("fitted", "dirichlet_multinomial", "works",
    "As multinomial(): brms's n x 4 x K array of expected counts, probability times the row's trials, layers named P(Y = <category>). phi does not enter the mean. newdata needs its trials() column.")
  r("fitted", "von_mises", "conditional",
    "Returns the mean DIRECTION in radians on (-pi, pi], which is what brms's posterior_epred() reports for this family; a circular response has no arithmetic mean.")
  r("fitted", "group:ordinal", "conditional",
    "Returns the same n x K matrix of category probabilities frm_linpred(type = \"response\") returns, not a vector: an ordinal response has no mean, so the modelled response is the category distribution. The frm_linpred(type = \"response\") == fitted() identity holds. The latent linear predictor is frm_linpred(fit, type = \"link\"), which is also what emmeans and insight see.")
  r("residuals", "group:ordinal", "conditional",
    "\"response\" (\"ordinary\") and \"pearson\" are refused, as brms refuses predictive errors for every ordinal family: a category has no scale for y - E[Y] to be read on. \"osa\" gives randomized quantile residuals that use only the order, and dharma_residuals() is the simulation-based check. \"deviance\" is refused, as for every family without a standard unit deviance.")

  ## R-side residual correlation -----------------------------------------------
  # Everything refused here is refused for one reason: the likelihood
  # is a joint density over each group, so it no longer factorizes into
  # per-row contributions. brms refuses the same core set. brms's
  # default cov = FALSE for ar(), ma() and arma() keeps per-row
  # densities, so the rows naming those three after this block say
  # where its answer differs.
  r("group:autocor", "kind:family", "conditional",
    "brms's latent residual: a family with no residual y - mu gets one latent per row added to mu's linear predictor, with SD sderr. ar(), ma() and arma() are of order one under cov = TRUE, and cov = FALSE has the AR part of any order, as moving-average weights on independent latents; brms refuses the rest in the words frm() gives ('Covariance formulation of ARMA structures is only possible for effects of maximal order one', 'Please set cov = TRUE when modeling MA structures for this family'). The joint at the conditional modes is an identity with brms's log_prob on count, binary, binomial, positive continuous, bounded and ordinal families; the latents are integrated by Laplace, on a sparse chain. Lags count rows of a group, as in brms. The condition: frm() warns (class frmtmb_latres_laplace) on ordinal rows, and where a first-order Laplace correction moves log sderr or ar[1] by more than 0.15 or cannot be read. Above 3000 rows it reads the rows' share of the latent. sderr reads 0.39 against an exact 1.10 on bernoulli and 0.26 against 0.65 on beta_binomial(); poisson is fine down to a mean of 1, and lognormal is exact. frm() refuses cov = FALSE after the inverse link before the fit, because 54 of 120 benign fits read true and no number from the fit says which. frm() refuses every latent residual on skew_normal(). On a link that does not hold the mean, under cov = TRUE, frm() refuses after the fit at a margin below 2 marginal sds of the latent from the link's edge, where 14 of 150 fits read true; above it, it fits. frm_sample() fits them all, and its draws agree with brms. ?frmtmb-autocor has the tables.")
  r("group:autocor", "asym_laplace", "refused",
    "Refused, where brms builds it: the density has a kink in its mean, so the inner Hessian of a latent per row is zero or undefined and the Laplace approximation has no maximum. frm_sample() samples the model.")
  r("group:autocor", "skew_normal", "refused",
    "Refused, where brms builds it: the Laplace approximation misreads the skewness beside a latent value per row. Its log-likelihood was above the exact maximum by 4 to 7 in the median of simulated fits with ar(), ma() and cosy(), and by at most 34. frm_sample() samples the model. ?frmtmb-autocor has the table.")
  # check_ald_laplace(): the structures whose gaussian block covariance
  # a free scale multiplies, and the specials that build such a block
  ald_note <- "frm() refuses it under the Laplace approximation when the term's random effects enter mu through the identity link, with no cens(), trunc() or mi(), no me() value read anywhere but through a fixed slope of that mu, no random effect in sigma, quantile or zi, no Student-t block or other package's block in the same mu, and no prior on the term's scale: the log density is linear in mu on each side of its mode, so the data give the effects no curvature, and the approximation never falls as their standard deviation grows. frmtmb.sample::frm_sample() samples the model, and quadrature = TRUE integrates one grouping factor exactly. Otherwise it fits, with the convergence warnings that the kink gives."
  for (cv in c(ald_scaled_covstructs, "s()", "t2()")) {
    r(cv, "asym_laplace", "conditional", ald_note)
  }
  r("gp_pred()", "asym_laplace", "conditional",
    paste("An exact gp() and an approximate gp(k = ) are refused under the Laplace approximation as the structures are:", ald_note, "An exact gp() holds its field as standard normal factors that sdgp multiplies, so the proof is the same; TMB's own objective can fall at a large sdgp, where its inner search misses the mode, which is no evidence against the proof."))
  # quantile_elf(): a group-level term fits, but at a small smoothing
  # its Laplace objective can have local maxima (?quantile_elf)
  elf_note <- "It fits. Unless the call sets quadrature, frm() integrates the term by quadrature where the rule can (scalar terms of one grouping factor or two nested ones), and otherwise, or with quadrature = FALSE, fits it under the Laplace approximation, which the log density's curvature in mu allows. At a small smoothing that approximation is poor: its profile in the term's scale can have several local maxima, and a fit can stop on one with code 0 and no warning. See ?quantile_elf, section \"Group-level terms\": on the Laplace approximation use smoothing = 1."
  for (cv in c("us", "diag", "homdiag", "cs", "toep", "homtoep", "homcs",
               "us_t", "diag_t", "s()", "t2()")) {
    r(cv, "quantile_elf", "conditional", elf_note)
  }
  r("gp_pred()", "quantile_elf", "conditional",
    "Use smoothing = 1. At the default smoothing = 0.25, ys ~ gp(x) + x2 at the median warned that the Laplace approximation is not reliable for the exact gp() term (first-order correction 1.79 at 40 rows) and took 129 s at 40 rows, 501 s at 80 and more than 19 minutes at 150; at smoothing = 1 it took 0.6 s at 40 rows and 3.1 s at 80. The time is in TMB's inner Newton search. See ?quantile_elf, section \"Group-level terms\".")
  r("fcor()", "kind:aterm", "refused",
    "Refused: the density of the rows is joint, so there is no per-row contribution for a frequency weight to repeat, a censoring indicator to replace with a tail probability, or a truncation bound to renormalize. brms refuses weights(), cens() and trunc() here too.")
  r("fcor()", "mi()", "conditional",
    "mi() on the response makes each missing value a coordinate of the joint draw, brms's Yl. A missing value no other density reads leaves frm()'s fit, which takes the exact margin of the observed rows (the fit over the observed rows with M cut to them), on gaussian() and student(), with random effects or REML beside them too; a value another density reads stays latent under the Laplace approximation. frm_sample() samples them, as brms does. log_lik() is refused, as it is for every mi() model.")
  r("fcor()", "kind:family", "refused",
    "Refused as brms refuses it ('FCOR terms are not implemented for this family'): the term is a residual covariance over all rows, which brms gives only the families with a residual y - mu.")
  r("group:autocor", "categorical", "refused",
    "Refused as brms refuses it ('Explicit covariance terms can only be specified on 'mu''): the term would sit on mu1, mu2, ...")
  r("group:autocor", "multinomial", "refused",
    "Refused as brms refuses it ('Explicit covariance terms can only be specified on 'mu''): the term would sit on mu1, mu2, ...")
  r("group:autocor", "dirichlet_multinomial", "refused",
    "Refused as brms refuses it ('Explicit covariance terms can only be specified on 'mu''): the term would sit on mu1, mu2, ...")
  r("group:autocor", "dirichlet", "refused",
    "Refused as brms refuses it ('Explicit covariance terms can only be specified on 'mu''): the term would sit on mu1, mu2, ...")
  r("group:autocor", "dirichlet2", "refused",
    "Refused as brms refuses it ('Explicit covariance terms can only be specified on 'mu''): the term would sit on mu1, mu2, ...")
  r("group:autocor", "logistic_normal", "refused",
    "Refused as brms refuses it ('Explicit covariance terms can only be specified on 'mu''): the term would sit on mu1, mu2, ...")
  r("group:autocor", "group:autocor_families", "works",
    "Written as a formula term - ar(week, subj, cov = TRUE), cosy(gr = subj), unstr(week, subj) - it makes the residuals of one group a single correlated draw, y_g ~ N(mu_g, D R D) with D the diagonal of that group's sigma values; student() gets the multivariate-t analog. These are exactly the two families brms treats this way. The lag is the distance between the rows' positions in the GLOBAL set of time levels, so a group missing a time point gets the wider lag (nlme's reading, not brms's). Validated against nlme::gls (corAR1, corARMA, corCompSymm, corSymm) under ML and REML: log-likelihoods agree to 1e-9 or better and the correlation parameters to 1e-5 or better. ar(), ma() and arma() WITHOUT cov = TRUE are brms's default residual-regression form (see their own rows): mu gains ma * err[t - i] + ar * err[t - i] with err = y - mu - MA, the family density stays per row, lag i first reaches within-group position i + 1 so only a group's FIRST row gets no lagged term, and the lag is counted in ROWS of the (gr, time) order as brms counts it. Validated against brms 2.23.0's model block on its own make_standata() data to 1e-15 relative, and against stats::arima(method = \"CSS\") on one series.")
  r("group:autocor", "student", "conditional",
    "The multivariate-t has one shape parameter per group, so nu must be constant; a predicted nu ~ ... is refused. The density is brms's multi_student_t with scale matrix D R D, verified against mvtnorm::dmvt exactly.")
  r("group:autocor", "kind:aterm", "conditional",
    "On a family with no residual y - mu (brms's latent residual) the density stays per row and weights(), cens() and trunc() act on their rows, as in brms; se() is taken by skew_normal() alone, on which frm() refuses a latent residual: under cov = TRUE frm_sample() samples the two together (log density identical to brms 2.23.0's program at three points for ar() and cosy()), and under cov = FALSE they are refused, as brms refuses them ('Please set cov = TRUE in ARMA structures when including known standard errors'); every other such family refuses se() itself; and mi() on the response is refused where another density reads its missing values, because no measurement reads a latent response beside a latent residual; a missing value no density reads leaves the objective, and the fit is then exact on lognormal. On gaussian and student, weights(), cens() and trunc() are refused: the group's density is joint, so there is no per-row contribution for a frequency weight to repeat, a censoring indicator to replace with a tail probability, or a truncation bound to renormalize. brms refuses them here with 'Invalid addition arguments for this model'. se(s, sigma = TRUE) adds s^2 to the diagonal of each group's covariance, as brms's normal_time_hom_se_lpdf() does, and se() without sigma = TRUE is refused in brms's words. mi() makes a missing value a coordinate of its group's draw, brms's Yl: one that no other density reads integrates out exactly, as the margin of the joint density over the time points the group keeps; one another density reads stays latent under the Laplace approximation, exact on gaussian. Both are identities with brms 2.23.0's program.")
  r("group:autocor", "rescor", "refused",
    "Refused: both describe the residual covariance - one across time, one across responses - and the joint structure is their Kronecker product, which is not implemented. brms refuses the same pair.")
  r("group:autocor", "mixture", "refused",
    "Refused as brms refuses it ('Explicit covariance terms can only be specified on 'mu''): the term sits on mu1 rather than mu.")
  r("group:autocor", "nl", "conditional",
    "A nonlinear shape or zi beside a linear mu keeps its latent residual, as brms builds it. Written as brms writes it, bf(..., nl = TRUE, autocor = ~ term) or + acformula(~ term), since a body is evaluated rather than read as terms and a term in the body is refused. On gaussian and student: log density identical to brms 2.23.0's Stan program at three points for ar, ma and arma with cov TRUE and FALSE, cosy, unstr and fcor (test-nl-brms.R); fitted() and simulate() read the term as they do for a linear mu, which under cov = FALSE is not brms's posterior_epred() (see ?frmtmb-autocor). A family whose term would be a latent residual stays refused.")
  r("group:autocor", "quadrature", "refused",
    "Refused: the Gauss-Kronrod rule integrates one random effect per group against per-observation densities. On gaussian and student this residual is a joint density over each group. On any other family it is one latent per row, in a chain within the group, which no one-dimensional rule integrates.")
  r("group:autocor", "REML", "works",
    "The correlation parameters are covariance parameters and stay in the outer problem, exactly as theta does. Verified against gls(method = \"REML\") and lme(method = \"REML\") to 1e-10 in the log-likelihood.")
  r("group:autocor", "profile", "works",
    "Verified: the same log-likelihood as the plain ML fit.")
  r("group:autocor", "sparse_x", "works", "Verified by a tiny fit.")
  r("group:autocor", "autoscale", "works", "Verified by a tiny fit.")
  r("group:autocor", "bounds", "works",
    "A bound is written as a prior. set_prior(class = \"ar\"/\"ma\"/\"cosy\", lb =, ub =) bounds the natural coefficient of a first-order structure. A higher-order cov = TRUE ar/ma coefficient takes no lb/ub, because it is a function of several internal parameters at once and no box in internal space is the box asked for; the parameterization already keeps the process stationary and invertible, and brms's cov = TRUE form is of order one only. Under brms's cov = FALSE the coefficients are unconstrained and ARE the internal parameters, as in brms, so lb/ub apply at any order. The internal spelling (class = \"thetacov\", coef = \"thetaac_1\") is refused for a parameter these classes reach: one parameter has one prior slot, as in brms.")
  r("group:autocor", "prior", "works",
    "Priors on the fixed effects and on random-effect covariance parameters work as usual, and since 0.49 the residual-correlation parameters have brms's own classes: \"ar\", \"ma\" and \"cosy\" carry a density on the natural coefficient with the transform's Jacobian, and \"cortime\" takes lkj() on an unstr() time correlation. frm_sample()'s defaults are brms's: flat on the natural coefficient (on (-1, 1) for a cov = TRUE ar or ma, on brms's [0, 1] for cosy), and lkj(1) on cortime.")
  r("group:autocor", "kind:covstruct", "works",
    "Random effects alongside a correlated residual are the point of the feature: the marginal likelihood is a Laplace approximation over the modes with the multivariate residual density inside. Verified against nlme::lme(random = ~ 1 | subj, correlation = corAR1()) under ML and REML.")
  r("group:autocor", "mvbf", "works",
    "One residual correlation term per response, each with its own parameters. Only with rescor = FALSE.")
  r("group:autocor", "|ID|", "untested", "")
  r("group:autocor", "simulate", "works",
    "simulate() draws one correlated residual per group (a Cholesky factor of that group's correlation submatrix applied to standard normal, or scaled-t, innovations), so the draws carry the fitted autocorrelation. dharma_residuals() therefore works too. Since v0.36 the residual draw is part of the simulator contract rather than a branch inside simulate(), so posterior_predict() and frm_simulate() draw it as well; frm_simulate() needs thetaac in the internal newparams spelling.")
  r("group:autocor", "residuals_osa", "conditional",
    "A latent residual's rows keep their own density, so \"osa\" answers on a family with no residual y - mu, bernoulli included, through TMB's Laplace approximation of each one-step integral: against the exact predictive of a latent ar() the median error is 0.006 to 0.016 on poisson and the zero-inflated and hurdle counts, below 0.002 on the others, and the largest 0.13. On gaussian and student it is refused: one-step-ahead residuals need the taped density of one observation given the previous ones, and the tape holds a joint density per group. Use type = \"pearson\", which divides by the marginal residual SD, or dharma_residuals().")
  r("fcor()", "residuals_osa", "refused",
    "Refused: fcor() has no latent residual on any family, so its one density is joint over all rows, and the tape holds no density of one observation given the previous ones. Use type = \"pearson\" or dharma_residuals().")
  r("group:autocor", "kind:method", "untested", "")
  r("group:autocor", "fitted", "conditional",
    "On gaussian and student the mean structure is untouched: the term changes the residual density, not the linear predictor. On any other family fitted() carries the latent residual's conditional mode at each fitted row, under re_formula = NA too, as brms carries err. On new rows it is the mean over the latent at each row's marginal sd, as brms's posterior_epred() is, and frm_linpred() stays at a latent of 0. A me() value on another predictor is a second, independent draw, and the mean is over both. Above 3000 fitted rows, with newdata = NULL, the standard error of a row is NA, with a message, because it would solve the joint precision densely: options(frmtmb.latres_se_rows = ) moves the limit. Rows in newdata keep theirs.")
  r("group:autocor", "predict", "works",
    "Unchanged, newdata and se.fit included: se.fit is the uncertainty of the MEAN, which the residual correlation does not enter.")
  r("group:autocor", "residuals", "conditional",
    "\"response\" is y - mu, and \"pearson\" divides it by the marginal residual SD of the row: sigma under cosy() and unstr(), and sigma times the ratio of the process sd to the innovation sd under ar(), ma() and arma(), whose sigma is the innovation sd, as in brms. They do NOT decorrelate the residuals, so a plot of them against time still shows the fitted autocorrelation; that is the intended reading.")
  r("group:autocor", "confint_profile", "works",
    "tmbprofile() addresses the residual-correlation parameters under their thetaac_* names.")
  r("group:autocor", "kind:special", "untested", "")
  r("group:autocor", "kind:autocor", "refused",
    "Refused: a response has one residual covariance, so it carries one such term. brms refuses the same with 'Can only model one time-series term'.")

  ## brms's cov = FALSE ARMA ---------------------------------------------
  # One spelling, two likelihoods: cov = TRUE is the joint residual the
  # group:autocor rows describe, and brms's default cov = FALSE is a
  # regression of mu on the group's earlier residuals, with the
  # family's own per-row density. These rows name the three terms, so
  # they outrank the group rows exactly where the two answers differ.
  for (nm in c("ar()", "ma()", "arma()")) {
    r(nm, "kind:aterm", "conditional",
      "On gaussian and student, under cov = FALSE, weights(), cens(), trunc() and mi() work: the term shifts mu and the density stays per row, so each addition term acts on its row as it does without the term, and under mi() the residual is taken against the observed-or-imputed response (brms's Yl). brms 2.23.0 generates the same Stan code for each; verified against its model block to 1e-15. Under cov = TRUE weights(), cens() and trunc() are refused, because the group's density is joint, while se(s, sigma = TRUE) and mi() keep it, as the group:autocor row says. On any other family, the term is a latent residual under both forms: weights(), trials(), rate(), thres(), subset(), cens() and trunc() act on their rows, with cens() and trunc() making cov = FALSE the post-link form that frm_sample() alone fits; se() is taken by skew_normal() alone, on which frm() refuses a latent residual: under cov = TRUE frm_sample() samples the two together (log density identical to brms 2.23.0's program at three points for ar() and cosy()), and under cov = FALSE they are refused, as brms refuses them ('Please set cov = TRUE in ARMA structures when including known standard errors'); every other such family refuses se() itself; mi() on the response is refused where another density reads its missing values, since no measurement reads a latent response beside a latent residual; a missing value no density reads leaves the objective.")
    r(nm, "se()", "conditional",
      "Works under cov = TRUE with se(s, sigma = TRUE) on gaussian and student: s^2 is added to the diagonal of each group's covariance, as brms 2.24.0's normal_time_hom_se_lpdf() and its relatives add it, and sigma stays the innovation sd. Refused without sigma = TRUE, in brms's words ('Please set argument 'sigma' of function 'se' to TRUE when modeling time-series covariance matrices'), and refused under cov = FALSE, as brms refuses it ('Please set cov = TRUE in ARMA structures when including known standard errors'). On a family with no residual y - mu (brms's latent residual), se() is taken by skew_normal() alone, on which frm() refuses a latent residual: under cov = TRUE frm_sample() samples the two together (log density identical to brms 2.23.0's program at three points for ar() and cosy()), and under cov = FALSE they are refused, as brms refuses them ('Please set cov = TRUE in ARMA structures when including known standard errors'); every other such family refuses se() itself.")
    r(nm, "student", "conditional",
      "Under cov = TRUE the multivariate-t has one shape per group, so nu must be constant. Under cov = FALSE the density is brms's rowwise student_t at the shifted mu, and a predicted nu ~ ... works.")
    r(nm, "rescor", "conditional",
      "Works under cov = FALSE: each response's mu is shifted by its own term and the rows keep their multivariate normal density across responses, which is brms's Stan code; verified against it to 1e-15. Refused under cov = TRUE, where the joint structure would be a Kronecker product.")
    r(nm, "fitted", "conditional",
      "On a family with no residual y - mu see the group:autocor row. On gaussian and student, under cov = TRUE the mean structure is untouched. Under cov = FALSE fitted(), frm_linpred() and predict(type = \"response\") report brms's one-step mean: mu plus the ARMA term of the OBSERVED earlier residuals of the row's group. On newdata the recursion reads newdata's own response, whose rows are read as their own groups in their own time order, as brms reads new data; a response that is NA, or absent, is filled with its expected value. That diverges from brms on purpose: brms fills it with a draw per posterior draw, so its fitted() carries the fill's spread, and a maximum likelihood fit has no draws to propagate the fill through. frmtmb.sample's posterior_epred() fills with draws, as brms does. The standard error is a finite-difference delta method over the parameters and the group effects, because the mean reads the residuals of other rows. conditional_effects() and emmeans() drop the term, as brms's do (incl_autocor = FALSE).")
    r(nm, "predict", "conditional",
      "On a family with no residual y - mu, predict() reads the latent's conditional mode on fitted rows and draws new latents on new rows under cov = TRUE. On gaussian and student, under cov = TRUE predict() draws one multivariate residual per group, and on newdata it builds the term on the groups and times of newdata, as simulate(newdata = ) does. Under cov = FALSE predict() draws each row around its one-step mean, conditional on the observed earlier residuals, which is brms's posterior_predict(). On newdata a response that is NA, or absent, is filled with a draw at its one-step mean before the later rows read its residual, as brms's .predictor_arma() fills it.")
    r(nm, "simulate", "works",
      "Under cov = FALSE simulate() runs brms's recursion over its own draws, one within-group position at a time, so a replicate has the fitted serial dependence and a group's first row has no lagged term. Rows are drawn by the family's rowwise simulator, so trunc() works. newdata starts every group from an empty past and needs no response, which makes it the forecasting route. Under cov = TRUE see the group:autocor row.")
    r(nm, "residuals", "conditional",
      "On a family with no residual y - mu they read the latent's conditional mode, and \"osa\" answers, as the group:autocor row says. On gaussian and student, under cov = FALSE, \"response\" and \"pearson\" are against the one-step mean, so for a well-specified model they are the innovations, uncorrelated in time. Under cov = TRUE they are against mu and keep the fitted autocorrelation. \"osa\" is refused under both.")
  }

  ## brms's fcor() --------------------------------------------------------
  # One fixed matrix M over all the observations, not a structure over
  # time within groups, so the rows where its answer differs from the
  # group:autocor rows name it.
  r("fcor()", "group:autocor_families", "works",
    "fcor(M) makes the residuals of the response one draw with covariance sigma^2 M, or D M D with D = diag(sigma) under a predicted sigma ~ ..., as brms 2.24.0's normal_fcor_hom/het_lpdf; student() gets the multivariate-t analog. M is fixed data over every row of the data (a vector is its diagonal), symmetric and positive definite, and the rows the model drops are dropped from it, as brms drops them. sigma is brms's sigma: M may be a covariance, and then sigma scales it.")
  r("fcor()", "student", "conditional",
    "The multivariate t has one shape for the whole response, so nu must be constant; a predicted nu ~ ... is refused. A predicted sigma ~ ... works, as under gaussian().")
  r("fcor()", "fitted", "conditional",
    "The mean is mu, unchanged. newdata with one row per row of the term's matrix (the rows of the data, the ones the fit dropped for missing values among them) is read in their order, as brms reads it, so a counterfactual (x + 1 everywhere) works and a row with a missing predictor gives NA; other newdata is refused, as brms refuses it without a matrix over the new rows (its newdata2). frm_linpred() gives mu on any newdata.")
  r("fcor()", "predict", "conditional",
    "Draws are one draw of the whole response with covariance sigma^2 M. newdata with one row per row of the term's matrix (the rows of the data, the ones the fit dropped for missing values among them) is read in their order, as brms reads it, so a counterfactual (x + 1 everywhere) works and a row with a missing predictor gives NA; other newdata is refused, as brms refuses it without a matrix over the new rows (its newdata2).")
  r("fcor()", "simulate", "conditional",
    "simulate() draws the whole response with covariance sigma^2 M, or D M D under a predicted sigma, and the student() draw scales it by one chi-square. newdata with one row per row of the term's matrix (the rows of the data, the ones the fit dropped for missing values among them) is read in their order, as brms reads it, so a counterfactual (x + 1 everywhere) works and a row with a missing predictor gives NA; other newdata is refused, as brms refuses it without a matrix over the new rows (its newdata2).")
  r("fcor()", "residuals", "conditional",
    "\"response\" is y - mu. \"pearson\" divides by the marginal sd, sigma * sqrt(diag(M)), so a covariance M does not inflate it. They are not decorrelated. \"osa\" is refused.")

  ## formula grammar --------------------------------------------------------------
  # The two permissive grammar defaults are declared with the other
  # weak blanket rules near the top of the table; only the refusals
  # belong here, at the authoritative end of the order.
  r("bar_crossing", "*", "refused",
    "Refused: a bar term crossed with * or : (as in x * (1 | g)) is not a random-effect specification (lme4#196). Write the crossing inside the bar: (x | g). This spelling was once accepted with the crossing silently dropped.",
    override = TRUE)
  r("double_bar", "diag", "works",
    "diag is the structure every (x || g) term resolves to.")
  r("bar_crossing", "kind:covstruct", "refused",
    "Refused for every covariance structure. The crossing must go inside the bar.")
  # The other two grammar rows are "*" rules of the same shape as the
  # bar_crossing one, so without this the crossing refusal and the
  # call_group / double_bar support rules would tie and file order
  # would decide. The parser refuses the crossing before it ever looks
  # at how the group or the bar is spelled: verified for
  # x * (1 | factor(g)) and x * (1 + x || g), both of which stop with
  # "A random-effect term cannot be crossed with '*'".
  r("bar_crossing", "kind:grammar", "refused",
    "Refused whatever the bar contains: the crossing is rejected before the grouping factor or the double bar is read. Write the crossing inside the bar.")

  ## multi-membership ------------------------------------------------------
  # mm() changes the Z MATRIX and nothing else: the block is an
  # ordinary us/diag block over the pooled level set, so the family,
  # the addition terms and every post-fit method meet the same object
  # they meet for (1 | g). What mm() cannot do is share a block with
  # anything that indexes ONE level per observation row.
  r("mm()", "kind:family", "works",
    "The membership design is built before the family sees it, exactly as an ordinary grouping factor's is.")
  r("mm()", "kind:aterm", "works",
    "Addition terms change the likelihood; the membership design changes the predictor.")
  r("mm()", "kind:special", "works",
    "Smooths, Gaussian processes and monotonic terms are separate additive terms and separate blocks.")
  r("mm()", "group:post_fit", "works",
    "Verified: an mm block is an ordinary block, so ranef(), VarCorr(), ngrps(), fitted(), simulate() and residuals() read it with no multi-membership branch. predict() on newdata rebuilds the weighted rows; a membership level that is new needs allow_new_levels = TRUE, and the row's remaining members still contribute their fitted effects.")
  r("mm()", "kind:covstruct", "refused",
    "Refused: mm() supports the default (us) and diag structures and cov = only. Every other structure describes a covariance over the block's levels, and the pooled membership levels have no ordering and no coordinates for one to be defined on.")
  r("mm()", "gr_cov", "works",
    "(x | mm(g1, g2, cov = A)): a known covariance over the pooled levels, A %x% Sigma, with each row the weighted sum over its members. (x || mm(g1, g2, cov = A)) is one block per column. A must be symmetric and positive definite, as in brms. Equal to brms 2.23.0's log_prob to 6e-14 at the optimum (pair gr_cov x mmc()).")
  r("mm()", "us", "works",
    "The default: one unstructured covariance over the term's coefficients, shared by every pooled membership level.")
  r("mm()", "diag", "works",
    "diag(x | mm(g1, g2)), (x || mm(g1, g2)) and brms's (x | mm(g1, g2, cor = FALSE)) are the same block.")
  r("mm()", "|ID|", "works",
    "(x | p | mm(g1, g2)), or mm(g1, g2, id = \"p\"): terms with the key over the same members merge into one block over the pooled levels, in any predictor or response. They take one set of weights: brms reads the first term's for every term, and different weights are refused. Equal to brms 2.23.0's log_prob to 4e-9 at the optimum (pair |ID| x mmc()).")
  r("mm()", "REML", "works",
    "Verified: REML integrates the fixed effects and leaves the block alone.")
  r("mm()", "quadrature", "untested",
    "An (1 | mm(g1, g2)) block passes the scalar-intercept guard, but nothing checks that the Gauss-Kronrod rule marginalizes a design whose rows load several levels at once. Use the Laplace default.")
  r("mm()", "mvbf", "works",
    "Each response builds its own membership design; the blocks do not interact.")
  r("mm()", "mmc()", "works",
    "mmc(x1, x2) is ONE random-slope coefficient of the mm block whose covariate value is member specific: member k takes argument k. Verified against brms's Z_..._k arrays.")
  r("mmc()", "*", "conditional",
    "mmc() only means something on the left of a multi-membership bar, where it supplies one covariate value per member. Anywhere else it is refused, including over a single-membership grouping factor. Inside an mm() term it composes like any other random-slope column.",
    override = TRUE)

  r("|ID|", "mmc()", "works",
    "An mmc() column is one column of the merged block: mu:mmc(x1, x2) in the block of (1 + mmc(x1, x2) | p | mm(g1, g2)). Equal to brms 2.23.0's log_prob to 4e-9 at the optimum.")
  r("gr_cov", "mmc()", "works",
    "(1 + mmc(x1, x2) | mm(g1, g2, cov = A)): the column is one coefficient of the Kronecker block. Equal to brms 2.23.0's log_prob to 6e-14 at the optimum.")

  ## by-split terms, gr(g, by = f) and mm(g1, g2, by = ) --------------------
  # A by-split term is one ordinary block per by-level over the levels of
  # g in that by-level (R/gr-by.R), so whatever reads a block reads it
  # unchanged; what is refused is a structure that is not a product over
  # the grouping levels.
  r("gr_by", "kind:family", "works",
    "The by-split changes the covariance of the group-level effects only; the family sees an ordinary linear predictor. Verified on gaussian (against lme4 and brms's density), poisson (against glmmTMB), bernoulli (quadrature against integrate()) and brms's own brmsfit_example5 mixture formula.")
  r("gr_by", "kind:aterm", "works",
    "Addition terms change the likelihood; the by-split changes the covariance of the group-level effects.")
  r("gr_by", "kind:special", "works",
    "Smooths, Gaussian processes and monotonic terms are separate additive terms and separate blocks.")
  r("gr_by", "kind:covstruct", "refused",
    "Refused by name: a by-split term is one block per by-level with its own parameters, which covers the structures whose density is a product over the grouping levels. rr() shares its loadings across the whole factor, equalto() has no parameters to split, and car(), spde(), gp() and smooths are not bar terms.")
  for (cs in c("us", "diag", "homdiag", "cs", "homcs", "ar1", "hetar1",
               "toep", "homtoep", "ou", "exp", "gau", "mat")) {
    r("gr_by", cs, "works",
      "One block of this structure per by-level. Verified: us, diag, ar1, cs, homcs, toep and hetar1 against glmmTMB writing one term per by-level with indicator columns; homdiag, homtoep, ou, exp, gau and mat by the by-split objective equalling the sum of the by-levels' subset fits at their estimates.")
  }
  r("gr_by", "group:student_blocks", "works",
    "gr(g, by = f, dist = \"student\"): one multivariate-t block per by-level with the same fixed nu. The by-levels hold different levels of g, so alone they share no latent scale: verified by the by-split objective equalling the sum of the by-levels' subset fits, and by the 0.71.0 logLik (test-student-share.R). Beside a plain Student-t term on g, each level of g shares one latent scale with the by-level block that holds it, as brms writes dfm_1 into both terms; verified against a closed-form bivariate t at the mode and at perturbed points of the tape.")
  r("gr_by", "gr_cov", "refused",
    "Refused by name: brms scales each level's effects by its by-level's covariance and then correlates the levels through the Cholesky factor of A, so levels in different by-levels stay correlated. That covariance is neither block-diagonal over the by-levels nor a Kronecker product, and splitting A into its by-level blocks would fit a different model.")
  r("gr_by", "gr_prec", "refused",
    "Refused by name, for the reason gr(cov = ) with by = is.")
  r("gr_by", "mm()", "works",
    "mm(g1, g2, by = cbind(f1, f2)): brms's by-matrix, one column per member, maps each POOLED level to one by-level, and the pooled levels split into one mm block per by-level. Verified against brms's density written from its Stan data (J_1_k, W_1_k, Jby_1). A new membership level on newdata takes the covariance of the by-level its own member column names.")
  r("gr_by", "|ID|", "conditional",
    "Works when every term sharing the key writes the same gr(g, by = f): the linked terms merge into one block per by-level, under brms's names (cor_g__Intercept:fa__sigma_Intercept:fa). Refused when the key mixes gr(g, by = f) with g, or two by-variables, since that is two grouping specifications.")
  r("gr_by", "REML", "works",
    "Verified against lme4's REML fit of one term per by-level: the log-likelihoods and standard deviations agree.")
  r("gr_by", "quadrature", "works",
    "A scalar by-split term is one scalar block per by-level, each level of g in exactly one of them. Verified on a bernoulli fit against integrate() over each level at the estimates, to 7e-10 in the log-likelihood.")
  r("gr_by", "importance", "refused",
    "Refused by name: the correction draws one level's coefficients from every block over the grouping factor at once, and the by-levels' blocks carry disjoint levels of it.")
  r("gr_by", "group:post_fit", "works",
    "Verified: ranef(), coef() and ngrps() merge the by-levels into one entry over every level of g, as brms keys them; VarCorr(), summary(), confint() and hypothesis() use brms's names (sd_g__Intercept:fa); fitted(), residuals() (OSA included), simulate() and emmeans read the blocks as any others. predict(allow_new_levels = TRUE) draws an unseen level from the covariance of the by-level its new row names, as brms does, and refuses a row whose by-level the fit did not estimate; a level the fit saw keeps its fitted effect whatever by-value the new row carries.")
  r("gr_by", "mvbf", "works",
    "Each response builds its own by-split blocks; an |ID| key across responses merges the linked terms per by-level.")

  # A covariance structure's own conditions (num_factor() coordinates
  # for exp/gau/mat, level order for ar1, a rank for rr) hold whatever
  # the response distribution is, so there is deliberately NO
  # <covstruct> x kind:family rule granting "works" here. Such a rule
  # would outrank each structure's own "<name> x *" condition and
  # replace it with an unconditional claim.

  out <- do.call(rbind, acc$rows)
  rownames(out) <- NULL
  compat_hand_cache$tbl <- out
  out
}

#' The contributed rule sets in the order they resolve: by the name of
#' the package that registered each (a set registered outside a package
#' first), and within one package in registration order.
#'
#' Two contributed rules of one signature tie, and the later wins. In
#' load order that made frm_compat() depend on the order of the
#' library() calls: with frmtmb.spatial loaded before frmtmb.sample, two
#' pairs showed the other package's note. Ordered by package, the
#' answer is a property of the packages installed, not of the session.
#'
#' @noRd
compat_contrib_rules_ordered <- function() {
  rl <- frmtmb_compat_contrib$rules
  if (length(rl) < 2L) return(rl)
  pk <- vapply(rl, function(f) {
    attr(f, "frmtmb_package", exact = TRUE) %||% ""
  }, "")
  rl[order(pk, seq_along(pk))]
}

# The hand-written rules do not change within a session: no contributed
# rule reaches them, and building the ~400 one-row frames costs enough
# to be worth doing once, since the derivation resolves against them.
compat_hand_cache <- new.env(parent = emptyenv())

#' Every rule the registry holds: the ones written by hand, the
#' addition-term refusals derived from each core family's own
#' declaration, and the contributed ones.
#'
#' `untested` is the honest answer only where nothing is known, and
#' `frmtmb_family(accepts_aterms =)` knows: a term outside a family's
#' allow-list is refused BY NAME at frame assembly, so the cell is a
#' refusal with a reason rather than an absence of evidence. The derived
#' block fills exactly those cells and no others: a pair the
#' hand-written rules already refuse keeps its own note, which is
#' usually the better sentence. It is appended rather than interleaved,
#' so a contributed rule still wins its own ties.
#'
#' @noRd
frmtmb_compat_rules_tbl <- function() {
  hand <- compat_hand_rules_tbl()
  acc <- compat_core_family_accepts()
  out <- do.call(rbind, c(
    list(hand, compat_aterm_rules(acc), compat_ordinal_only_rules(acc)),
    lapply(compat_contrib_rules_ordered(), function(mk) mk())))
  rownames(out) <- NULL
  out
}

#' Refusals of each addition term no ordinal family declares, against
#' the features only an ordinal family has (group `ordinal_only`).
#'
#' Derived, not listed, because an extension's terms (dec(), bhaz())
#' register after the core table is written: a list kept them at the
#' kind-level "works" and the "untested" default, while frame assembly
#' refuses each by name on every ordinal family. weights(), subset(),
#' index() and thres() are declared, so their rows stay as they are.
#'
#' @noRd
compat_ordinal_only_rules <- function(accepts) {
  acc <- accepts[frmtmb_compat_groups_lst$ordinal]
  # a family with no allow-list takes every term, so nothing is derived
  if (!length(acc) || any(vapply(acc, is.null, NA))) {
    return(compat_rule_frame(NULL, NULL))
  }
  ft <- frmtmb_compat_features_tbl()
  terms <- ft$name[ft$kind == "aterm"]
  bad <- terms[!(sub("[(][)]$", "", terms) %in% unlist(acc))]
  if (!length(bad)) return(compat_rule_frame(NULL, NULL))
  data.frame(feature_a = bad, feature_b = "group:ordinal_only",
             status = "refused",
             note = paste0("Refused: thres(), disc, the equidistant and ",
                           "sum_to_zero thresholds and cs() belong to the ",
                           "ordinal families, and no ordinal family ",
                           "declares this addition term, so frm() refuses ",
                           "it by name. brms 2.24.0 refuses each term it ",
                           "has on these families too."),
             override = FALSE, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------- resolution

frmtmb_compat_statuses <- c("works", "conditional", "refused",
                            "broken", "untested")

#' Specificity of one pattern. Higher beats lower.
#'
#' @noRd
compat_spec <- function(pat) {
  ifelse(pat == "*", 0L,
         ifelse(startsWith(pat, "kind:"), 1L,
                ifelse(startsWith(pat, "group:"), 2L, 3L)))
}

#' A rule's precedence, as one comparable integer: the two sides'
#' specificities sorted descending, then read as a two-digit base-4
#' number. Lexicographic order on the sorted pair is exactly numeric
#' order on the result, so the resolver can compare with `>=`. See the
#' PRECEDENCE note above `frmtmb_compat_rules_tbl()`.
#'
#' @noRd
compat_sig_rank <- function(pa, pb) {
  a <- compat_spec(pa)
  b <- compat_spec(pb)
  4L * pmax(a, b) + pmin(a, b)
}

#' Rule sides no feature in this session answers to.
#'
#' Only a bare name can be one. `"*"`, `kind:` and `group:` sides are
#' checked against closed sets at registration and cannot dangle, and a
#' bare name is checked against the vocabulary there too -- unless the
#' registrant declared it in `frmtmb_register_compat(expects =)`, which
#' says another package supplies it. Whether that package is loaded is
#' a fact about the session and not about the registration, so query
#' time is the only place the answer exists.
#'
#' @noRd
compat_unresolved_sides <- function(rules, vocab) {
  pat <- unique(c(rules$feature_a, rules$feature_b))
  sort(setdiff(pat[compat_spec(pat) == 3L], vocab))
}

#' Does `pat` cover the feature at position i of the feature table?
#'
#' @noRd
compat_match <- function(pat, name, kind) {
  if (pat == "*") return(rep(TRUE, length(name)))
  if (startsWith(pat, "kind:")) return(kind == substring(pat, 6L))
  if (startsWith(pat, "group:")) {
    g <- frmtmb_compat_groups_lst[[substring(pat, 7L)]]
    return(name %in% g)
  }
  name == pat
}

#' A rule is unordered: it may match a pair either way round.
#'
#' @noRd
compat_hit <- function(pa, pb, pairs) {
  (compat_match(pa, pairs$feature_a, pairs$kind_a) &
     compat_match(pb, pairs$feature_b, pairs$kind_b)) |
    (compat_match(pa, pairs$feature_b, pairs$kind_b) &
       compat_match(pb, pairs$feature_a, pairs$kind_a))
}

#' Unordered pairs of distinct features, minus family x family: a model
#' carries exactly one family, so those pairs mean nothing.
#'
#' @noRd
frmtmb_compat_pairs_tbl <- function() {
  ft <- frmtmb_compat_features_tbl()
  ij <- utils::combn(nrow(ft), 2L)
  keep <- !(ft$kind[ij[1, ]] == "family" & ft$kind[ij[2, ]] == "family")
  ij <- ij[, keep, drop = FALSE]
  data.frame(
    feature_a = ft$name[ij[1, ]], kind_a = ft$kind[ij[1, ]],
    feature_b = ft$name[ij[2, ]], kind_b = ft$kind[ij[2, ]],
    stringsAsFactors = FALSE)
}

#' Which rule wins each pair. Resolution always runs over the whole pair
#' table, never over the slice a caller asked for, so a rule's
#' precedence is judged against the registry rather than against the
#' query.
#'
#' @noRd
compat_resolve <- function(pairs, rules) {
  rank <- compat_sig_rank(rules$feature_a, rules$feature_b)
  best <- rep(-1L, nrow(pairs))
  win <- rep(NA_integer_, nrow(pairs))
  for (k in seq_len(nrow(rules))) {
    # >= so a later rule of equal precedence overrides an earlier one
    hit <- compat_hit(rules$feature_a[k], rules$feature_b[k], pairs) &
      rank[k] >= best
    win[hit] <- k
    best[hit] <- rank[k]
  }
  list(win = win, best = best, rank = rank)
}

#' Pairs whose winning precedence is shared by rules that disagree about
#' the status. Such a pair is decided by file order, which is the defect
#' the sorted-pair precedence exists to remove; the registry must have
#' none of them unless the winning rule says it is a deliberate
#' override. Run from test-compat.R rather than at load time: it costs a
#' pass over every rule x pair combination.
#'
#' @noRd
frmtmb_compat_validate <- function() {
  pairs <- frmtmb_compat_pairs_tbl()
  rules <- frmtmb_compat_rules_tbl()
  res <- compat_resolve(pairs, rules)
  ovr <- if (is.null(rules$override)) rep(FALSE, nrow(rules)) else
    rules$override
  seen <- integer(nrow(pairs))       # rule index of the last top hitter
  bad <- integer(0)
  for (k in seq_len(nrow(rules))) {
    hit <- compat_hit(rules$feature_a[k], rules$feature_b[k], pairs) &
      res$rank[k] == res$best
    if (!any(hit)) next
    clash <- which(hit & seen > 0L)
    if (length(clash)) {
      clash <- clash[rules$status[seen[clash]] != rules$status[k]]
      bad <- c(bad, clash)
    }
    seen[hit] <- k
  }
  bad <- unique(bad)
  bad <- bad[!ovr[res$win[bad]]]
  w <- res$win[bad]
  data.frame(
    feature_a = pairs$feature_a[bad], feature_b = pairs$feature_b[bad],
    status = rules$status[w],
    # paste() would recycle a zero-length index up to length one
    rule = if (length(w)) paste(rules$feature_a[w], "x",
                                rules$feature_b[w]) else character(0),
    stringsAsFactors = FALSE)
}

#' Pairs a derived allow-list refusal takes away from a hand-written
#' rule that did not say `refused`.
#'
#' A derived row is a name x name pair and so outranks every group- and
#' kind-level rule it touches. That is the point where a declaration
#' could quietly replace a measurement, and it is the one thing the
#' derivation must never do: a hand-written row is somebody's reading of
#' a fit, and if it disagrees with the declaration then one of the two
#' is wrong and a human has to say which.
#'
#' The comparison is against the SAME registry with the derived block
#' removed, so it reports what the table said before the derivation
#' spoke, whatever precedence the rule that said it had. Same-precedence
#' clashes are `frmtmb_compat_validate()`'s job and are not repeated
#' here. Run from test-compat.R, for its cost.
#'
#' @noRd
compat_declared_displacements <- function() {
  pairs <- frmtmb_compat_pairs_tbl()
  rules <- frmtmb_compat_rules_tbl()
  drv <- rules$status == "refused" & !rules$override &
    rules$note == compat_derived_note(rules$feature_a, rules$feature_b)
  if (!any(drv)) return(compat_displacement_frame(NULL, NULL, NULL))
  plain <- rules[!drv, , drop = FALSE]
  now <- compat_resolve(pairs, rules)
  was <- compat_resolve(pairs, plain)
  # Only a pair the derived block actually wins can have been displaced.
  won <- !is.na(now$win) & drv[now$win]
  prev <- ifelse(is.na(was$win), "untested", plain$status[was$win])
  bad <- which(won & !(prev %in% c("refused", "untested")))
  compat_displacement_frame(pairs$feature_a[bad], pairs$feature_b[bad],
                            prev[bad])
}

#' @noRd
compat_displacement_frame <- function(a, b, was) {
  data.frame(feature_a = a %||% character(0),
             feature_b = b %||% character(0),
             was = was %||% character(0),
             stringsAsFactors = FALSE)
}

#' Feature metadata for the compatibility registry
#'
#' The vocabulary the compatibility registry talks about: every family,
#' addition term, covariance structure, predictor special, estimation
#' mode, model structure, and post-fit method that has a declared
#' compatibility status.
#'
#' `key` is the PARSER NAME: the identifier [frm()] itself matches when
#' it reads a formula, which is what lets the tests check the registry
#' against the real vocabulary. A caller deciding whether a formula
#' could be written with a feature should read `key`, not `name`.
#'
#' `name` is the DISPLAY name, which is what the printed table shows
#' and which carries `"()"` for a callable feature. It is usually also
#' what a formula writes, and for three rows it is not: `mi()`, `gp()`
#' and `cs()` each name both a predictor special and a covariance
#' structure, so the specials carry the display names `mi_pred()`,
#' `gp_pred()` and `cs_pred()` while keeping the keys `mi`, `gp` and
#' `cs` that a formula actually writes. Those three are the only rows
#' where the two columns differ, and `frmtmb.sample`'s pre-flight
#' refusal asserts exactly that set, so a fourth would fail its tests
#' rather than being read as a name no formula writes.
#'
#' @return A data frame with columns `name`, `key`, and `kind`.
#' @seealso [frm_compat()], [frm_compat_rules()]
#' @examples
#' head(frm_compat_features())
#' table(frm_compat_features()$kind)
#' @export
frm_compat_features <- function() {
  frmtmb_compat_features_tbl()
}

#' Compatibility rules, before resolution
#'
#' The registry stores rules, not one row per pair. A rule side is one
#' of four patterns, from least to most specific: `"*"` for any
#' feature (specificity 0), `"kind:<kind>"` for a whole kind (1),
#' `"group:<group>"` for a named feature set (2), or a bare feature
#' name (3).
#'
#' A pair takes the status of the rule with the highest precedence,
#' where precedence is the two sides' specificities sorted descending
#' and compared lexicographically: `(3,3)` beats `(3,2)` beats `(3,1)`
#' beats `(3,0)` beats `(2,2)` beats `(2,1)`, and so on. A rule that is
#' strictly more specific on one side and no less specific on the other
#' therefore always wins. Rules can tie only when their two
#' specificities match exactly; the later rule wins those, so an
#' override is appended rather than inserted, and a tie between rules
#' that disagree about the status is a registry defect the test suite
#' rejects.
#'
#' Use [frm_compat()] to read the resolved answer for a pair. Use this
#' function to see which rule is doing the work.
#'
#' @return A data frame with columns `feature_a`, `feature_b`,
#'   `status`, `note`, and `override`.
#' @seealso [frm_compat()], [frm_compat_features()]
#' @examples
#' rules <- frm_compat_rules()
#' nrow(rules)
#' subset(rules, status == "broken")[, c("feature_a", "feature_b")]
#' @export
frm_compat_rules <- function() {
  frmtmb_compat_rules_tbl()
}

#' Query the feature compatibility registry
#'
#' Gives the declared status of a pair of package features. The status
#' is one of:
#'
#' \describe{
#'   \item{`works`}{The combination is supported and exercised.}
#'   \item{`conditional`}{Supported, but the note states a condition
#'     that the combination must meet.}
#'   \item{`refused`}{[frm()] or the post-fit method stops with an
#'     error. The refusal is deliberate.}
#'   \item{`broken`}{The combination is accepted but the result is
#'     wrong, or it fails with an error that does not explain itself.
#'     Avoid the pair. The note gives the evidence.}
#'   \item{`untested`}{Nothing checks this pair. It may work. Treat a
#'     silent success as unverified, not as support.}
#' }
#'
#' The last status is the point of the registry. A guard that does not
#' exist looks exactly like a guard that passed, so the absence of an
#' error was never evidence of support.
#'
#' @section Rule sides this session cannot resolve:
#' A rule may name a feature another package owns, declared through
#' `frmtmb_register_compat(expects =)`. Until that package is loaded
#' there is no such feature and so no pair, and the rule matches
#' nothing. Such a side cannot honestly be a row here, because a row
#' would put a feature in the table that nothing in this session
#' implements; it is reported instead. The returned table carries the
#' names in an `unresolved` attribute and the print method names them
#' under the rows. Both appear only when the session holds one, so a
#' session with no forward reference gets the plain data frame it
#' always got. Load the package that owns the feature, or read the
#' names as the list of rules that are waiting for one.
#'
#' @param feature_a,feature_b Feature names, as given by
#'   [frm_compat_features()]. Supply both for one pair, one for every
#'   pair involving that feature, or neither for the whole table. Both
#'   accept a vector, which gives every pair in the cross of the two
#'   sides; an empty vector is an error rather than an empty answer.
#' @param status Optional character vector; keep only these statuses.
#' @return A data frame with columns `feature_a`, `kind_a`,
#'   `feature_b`, `kind_b`, `status`, and `note`. Family pairs are
#'   omitted, because a model carries one family. When the session
#'   holds an unresolved rule side, the frame also carries an
#'   `unresolved` attribute and the class `frmtmb_compat`, whose print
#'   method names them; see the section below.
#' @seealso [frm_compat_rules()], [frm_compat_features()]
#' @examples
#' # one pair
#' frm_compat("rescor", "cens()")
#'
#' # everything known about truncation
#' frm_compat("trunc()", status = c("refused", "broken"))
#'
#' # the pairs to avoid
#' frm_compat(status = "broken")[, 1:5]
#' @export
frm_compat <- function(feature_a = NULL, feature_b = NULL,
                       status = NULL) {
  ft <- frmtmb_compat_features_tbl()
  # An empty selector is a caller mistake, not a query for nothing: it
  # used to fall through the recycling below and return an empty table,
  # which reads exactly like "this feature is involved in no pairs".
  check_features <- function(x, arg) {
    if (is.null(x)) return(NULL)
    if (!is.character(x)) {
      frm_stop(arg, " must be a character vector of feature names.",
               call. = FALSE)
    }
    if (!length(x)) {
      frm_stop(arg, " is empty. Supply at least one feature name, or NULL ",
               "for every feature.", call. = FALSE)
    }
    bad <- setdiff(x, ft$name)
    if (length(bad)) {
      frm_stop("Unknown feature: '", bad[1], "'. See frm_compat_features().",
               call. = FALSE)
    }
    x
  }
  feature_a <- check_features(feature_a, "feature_a")
  feature_b <- check_features(feature_b, "feature_b")
  if (!is.null(status)) {
    bad <- setdiff(status, frmtmb_compat_statuses)
    if (length(bad)) {
      frm_stop("Unknown status: ", paste(bad, collapse = ", "),
               ". Statuses are: ",
               paste(frmtmb_compat_statuses, collapse = ", "),
               call. = FALSE)
    }
  }

  # Resolve before subsetting so a rule's precedence is judged against
  # the whole table, never against the slice the caller asked for.
  pairs <- frmtmb_compat_pairs_tbl()
  rules <- frmtmb_compat_rules_tbl()
  win <- compat_resolve(pairs, rules)$win
  pairs$status <- rules$status[win]
  pairs$note <- rules$note[win]

  # Both sides take a vector, and the answer is the full cross: every
  # pair with one member in feature_a and the other in feature_b.
  sel <- rep(TRUE, nrow(pairs))
  if (!is.null(feature_a) && !is.null(feature_b)) {
    sel <- (pairs$feature_a %in% feature_a &
              pairs$feature_b %in% feature_b) |
      (pairs$feature_a %in% feature_b & pairs$feature_b %in% feature_a)
  } else {
    one <- feature_a %||% feature_b
    if (!is.null(one)) {
      sel <- pairs$feature_a %in% one | pairs$feature_b %in% one
    }
  }
  if (!is.null(status)) sel <- sel & pairs$status %in% status
  out <- pairs[sel, , drop = FALSE]

  # read the queried side first, so a one-feature slice reads down a
  # single column
  lead <- feature_a %||% feature_b
  if (!is.null(lead)) {
    flip <- out$feature_b %in% lead & !(out$feature_a %in% lead)
    if (any(flip)) {
      out[flip, c("feature_a", "kind_a", "feature_b", "kind_b")] <-
        out[flip, c("feature_b", "kind_b", "feature_a", "kind_a")]
    }
  }
  rownames(out) <- NULL

  # A side declared through frmtmb_register_compat(expects =) is a
  # forward reference to a feature another package owns. Until that
  # package loads there is no such feature, so there is no pair, so the
  # rule can never be a row here: reporting it as one would put a
  # feature in the table that nothing in the session implements, which
  # is the lie the registry exists to refuse. Reporting it beside the
  # table is what is left, and saying nothing is what the strict
  # registration was built to stop.
  #
  # The attribute and the class are attached only when there IS one, so
  # a session holding no forward reference -- the core alone, and every
  # session before an extension declared one -- gets exactly the plain
  # data frame it got before.
  un <- compat_unresolved_sides(rules, ft$name)
  if (length(un)) {
    attr(out, "unresolved") <- un
    class(out) <- c("frmtmb_compat", class(out))
  }
  out
}

#' @export
print.frmtmb_compat <- function(x, ...) {
  un <- attr(x, "unresolved")
  y <- x
  attr(y, "unresolved") <- NULL
  class(y) <- "data.frame"
  print(y, ...)
  if (length(un)) {
    msg <- paste0(
      "Unresolved rule sides in this session: ",
      paste0("'", un, "'", collapse = ", "),
      ". A registered rule names ", if (length(un) > 1L) "each" else "it",
      ", declared through frmtmb_register_compat(expects =) as a ",
      "feature another package supplies. No feature here answers to ",
      if (length(un) > 1L) "them" else "it",
      ", so ", if (length(un) > 1L) "those rules match" else
        "that rule matches",
      " no pair until the owning package is loaded.")
    cat("\n", paste(strwrap(msg), collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

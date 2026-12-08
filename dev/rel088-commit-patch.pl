#!/usr/bin/perl
# One-off: turns the rel087 body copied into dev/rel088-commit.sh into the
# 0.88.0 form (lanes, reviews, counts, excludes). Run once, then the
# script is edited by hand. Kept as the record of what changed.
#   perl dev/rel088-commit-patch.pl dev/rel088-commit.sh
use strict; use warnings;
my $f = shift; local $/; open my $h, '<', $f or die; my $s = <$h>; close $h;
my $n;
sub rep { my ($re, $to) = @_; my $c = ($s =~ s/$re/$to/); die "no match: $re" unless $c; }
rep(qr/# main's checkout must be clean, with one exception: main's untracked\n# dev\/upstream-triage\.md \(the triage of 2026-12-04, read but not copied\n# by the consolidation\) stays untracked and is not committed\. Any other\n# change stops the script before any write\./,
    "# main's checkout must be clean: any change stops the script before\n# any write.");
rep(qr/# eight wt-r88-<lane> branches/, "# ten wt-r88-<lane> branches");
rep(qr/LANES="trunc compois ordinal ordbeta misc cox gpby ppout"/,
    'LANES="port224 compoisk parity4 aldglobal2 gpjoint slopes2 nlpole2 gpdraw silent3 seremeas"');
rep(qr/      ':\(exclude,glob\)dev\/rel088-kt\/out\/\*\*'\)/,
    "      ':(exclude,glob)dev/rel088-kt/out/**'\n      ':(exclude,glob)dev/release/*-files/**'\n      ':(exclude,glob)dev/release/*-sessions/**')");
rep(qr/OUTDIR='\^\(dev\/\(rel088-kt\/out\/\|/, "OUTDIR='^(dev/(rel088-kt/out/|release/[^/]*-files/|release/[^/]*-sessions/|");
rep(qr/EXCLRE='\^\(dev\/rel088-kt\/out\/\|/, "EXCLRE='^(dev/rel088-kt/out/|dev/release/[^/]*-files/|dev/release/[^/]*-sessions/|");
rep(qr/# main's untracked triage of 2026-12-04 is not part of this release\nmst=\$\(printf '%s\\n' "\$mst" \| \{ grep -vxF 'dev\/upstream-triage\.md' \|\| true; \}\)\n/, "");
rep(qr/declare -A LASTREV=\(\[trunc\][^)]*\)\n/s,
    "declare -A LASTREV=([port224]=2026-12-06-port224.md [compoisk]=2026-12-06-compoisk.md\n  [parity4]=2026-12-06-parity4.md [aldglobal2]=2026-12-06-aldglobal2.md\n  [gpjoint]=2026-12-06-gpjoint.md [slopes2]=2026-12-06-slopes2.md\n  [nlpole2]=2026-12-06-nlpole2.md [gpdraw]=2026-12-06-gpdraw.md\n  [silent3]=2026-12-06-silent3.md [seremeas]=2026-12-06-seremeas.md)\n");
rep(qr/for f in dev\/round-20261205\.md dev\/rel088-merge\.sh dev\/rel088-list\.sh \\\n         dev\/rel088-release-fix\.sh dev\/rel088-backlog\.pl dev\/rel088-log\.md; do/,
    "for f in dev/round-20261205.md dev/rel088-merge.sh dev/rel088-list.sh \\\n         dev/rel088-remerge.sh dev/rel088-msg.sh dev/rel088-log.md; do");
rep(qr/declare -A MERGED=\(\[trunc\][^)]*\)\n/s, "declare -A MERGED=(\@MERGED\@)\n");
rep(qr/^CONS_EDITS="[^"]*"\n/m, "CONS_EDITS=\"\@CONS\@\"\n");
rep(qr/^MULTI_EXEMPT="[^"]*"\n/m, "MULTI_EXEMPT=\"\@MULTI\@\"\n");
rep(qr/^REL_PATHS=722\n/m, "REL_PATHS=\@RELPATHS\@\n");
open $h, '>', $f or die; print $h $s; close $h;
print "patched\n";

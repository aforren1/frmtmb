# Reviewer: compare two corpus result files row by row (id,k).
# worse: right lost, at-max lost, silent gained, quiet-right lost, REF-BEATEN/ERROR gained.
BEGIN{FS="\t"}
FNR==1{for(i=1;i<=NF;i++){if(FILENAME==ARGV[1])h1[$i]=i; else h2[$i]=i}; next}
FILENAME==ARGV[1]{key=$h1["id"] SUBSEP $h1["k"]; o1[key]=$h1["outcome"]; w1[key]=$h1["wcls"]"|"$h1["policy_wcls"]"|"$h1["mcls"]"|"$h1["cert_level"]; next}
{key=$h2["id"] SUBSEP $h2["k"]; if(!(key in o1)) {print "MISSING", key; next}
 a=o1[key]; b=$h2["outcome"]; wb=$h2["wcls"]"|"$h2["policy_wcls"]"|"$h2["mcls"]"|"$h2["cert_level"];
 split(key,kk,SUBSEP); n++
 ra=(a~/^CORRECT-(QUIET|WARNED)$/); rb=(b~/^CORRECT-(QUIET|WARNED)$/)
 ma=(a~/^(CORRECT-(QUIET|WARNED)|SE-WRONG)/); mb=(b~/^(CORRECT-(QUIET|WARNED)|SE-WRONG)/)
 sa=(a~/SILENT$/); sb=(b~/SILENT$/); qa=(a=="CORRECT-QUIET"); qb=(b=="CORRECT-QUIET")
 ea=(a~/REF-BEATEN|ERROR/); eb=(b~/REF-BEATEN|ERROR/)
 if((ra&&!rb)||(ma&&!mb)||(!sa&&sb)||(qa&&!qb)||(!ea&&eb)) {worse++; print "WORSE", kk[1], kk[2], a, "->", b}
 if(a!=b || w1[key]!=wb) {diff++; print "DIFF", kk[1], kk[2], a, "->", b, "|", w1[key], "->", wb}
}
END{print "rows", n, "worse", worse+0, "differ", diff+0}

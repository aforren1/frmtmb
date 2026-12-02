#!/usr/bin/env bash
# Reviewer of lane gp: per-class summary of gp-rv-scope*.R logs.
awk '/^SCOPE/ && !/ERROR/{cl=$2; split($0,p,"|");
 match(p[2],/gap [-0-9.e+]+/); gl=substr(p[2],RSTART+4,RLENGTH-4)+0; match(p[2],/sil [01]/); sl=substr(p[2],RSTART+4,1);
 match(p[3],/gap [-0-9.e+]+/); go=substr(p[3],RSTART+4,RLENGTH-4)+0; match(p[3],/sil [01]/); so=substr(p[3],RSTART+4,1);
 match(p[1],/gate [01]/); g=substr(p[1],RSTART+5,1);
 n[cl]++; gate[cl]+=g; if(gl< -1e-3){sh[cl]++; if(sl==1) {ss[cl]++; mx[cl]=(gl<mx[cl]?gl:mx[cl])}}; if(go< -1e-3){osh[cl]++; if(so==1) oss[cl]++};
 if(gl<go-1e-6) dn[cl]++;
 match($0,/wall lane [0-9.]+/); wl[cl]+=substr($0,RSTART+10,RLENGTH-10); match($0,/off [0-9.]+$/); wo[cl]+=substr($0,RSTART+4,RLENGTH-4)}
 /^SCOPE.*ERROR/{er[$2]++}
 END{for(c in n) printf "SCOPESUM %s rows %d gate %d | lane short %d silent %d (worst %.2f) | off short %d silent %d | lane below off %d | errors %d | wall lane %.1f off %.1f\n", c,n[c],gate[c],sh[c],ss[c],-mx[c],osh[c],oss[c],dn[c],er[c],wl[c],wo[c]}' "$@"

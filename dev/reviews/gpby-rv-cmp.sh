#!/bin/bash
# Review of lane gpby: compare a grid's two arms row by row.
#   bash dev/reviews/gpby-rv-cmp.sh <before.log> <after.log>
awk -F'|' 'FNR==1{arm++} /^GRID .*\|/{split($1,k," "); key=k[2]" "k[3]" "k[4]" "k[5]; split($2,a," "); ll[arm,key]=a[2]; cv[arm,key]=a[4]; w[arm,key]=a[6]; split($3,b," "); wl[arm,key]=b[2]; th[arm,key]=$4; if(arm==1) keys[++nk]=key}
/^GRID .* ERROR/{split($0,k," "); key=k[2]" "k[3]" "k[4]" "k[5]; err[arm,key]=1; if(arm==1) keys[++nk]=key}
END{for(i=1;i<=nk;i++){K=keys[i]; c=K; sub(/ .*/,"",c); nr[c]++; if(err[1,K]||err[2,K]){printf "ERRROW %s before %d after %d\n",K,err[1,K],err[2,K]; continue}
d=ll[2,K]-ll[1,K]; tb[c]+=wl[1,K]; ta[c]+=wl[2,K]; if(d>1e-3)up[c]++; if(d< -1e-3)dn[c]++; if(w[1,K]!=w[2,K]||cv[1,K]!=cv[2,K])wc[c]++;
if(d>1e-3||d< -1e-3||w[1,K]!=w[2,K]||cv[1,K]!=cv[2,K]) printf "DIFF %-22s before %s c%s %s | after %s c%s %s | d %.4f\n",K,ll[1,K],cv[1,K],w[1,K],ll[2,K],cv[2,K],w[2,K],d}
for(c in nr){printf "CLASS %-6s rows %d up %d down %d warn/code changed %d | wall before %.1f after %.1f ratio %.3f\n",c,nr[c],up[c]+0,dn[c]+0,wc[c]+0,tb[c],ta[c],ta[c]/tb[c]; T+=nr[c];U+=up[c];D+=dn[c]}
printf "TOTAL rows %d up %d down %d\n",T,U,D}' "$1" "$2"

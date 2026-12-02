#!/usr/bin/env bash
# Reviewer of lane gp: summary of gp-rv-cost2.R logs.
awk '/^COST2/{
 match($0,/ll real [-0-9.]+ copy [-0-9.]+ early [-0-9.]+ off [-0-9.]+/); split(substr($0,RSTART,RLENGTH),a," ");
 r=a[3]+0; c=a[5]+0; e=a[7]+0; o=a[9]+0;
 match($0,/wall real [0-9.]+ copy [0-9.]+ early [0-9.]+ off [0-9.]+/); split(substr($0,RSTART,RLENGTH),w," ");
 match($0,/copy==real [01]/); cr=substr($0,RSTART+11,1);
 n++; ceq+=cr; mv=(r>o+1e-6); if(r<o-1e-6) dn++;
 if(e<r-1e-6){ebelow++; print "EARLY-BELOW", $2,$3,$4,$5, r, e} if(e>r+1e-6) eabove++;
 k=mv?"moved":"unmoved"; N[k]++; WR[k]+=w[3]; WC[k]+=w[5]; WE[k]+=w[7]; WO[k]+=w[9];
 match($0,/steps .*\| esteps/); s=substr($0,RSTART+6,RLENGTH-15); ns=split(s,st," ");
 for(i=1;i<=ns;i++){ split(st[i],p,":"); split(p[2],q,"/"); it=substr(q[1],3); ev=substr(q[2],3); ab=substr(q[3],3);
   if(p[1]=="u1"||p[1]=="d1"){F[k]++; FI[k]+=it; FE[k]+=ev; if(it+0>FM[k])FM[k]=it+0; if(ab!="NA") print "FIRSTABOVE",$2,$3,$4,$5,p[1],"it",it,"ev",ev,"above at ev",ab}
   else {C[k]++; CE[k]+=ev} } }
 END{printf "COST2SUM rows %d copy==real %d | moved %d down %d | early below real %d above %d\n",n,ceq,N["moved"],dn,ebelow,eabove;
 for(k in N) printf "COST2SUM %s rows %d wall real/off %.2f copy/off %.2f early/off %.2f (real %.1f off %.1f early %.1f) | first steps %d mean it %.1f max it %d mean ev %.1f | capped steps %d mean ev %.1f\n",k,N[k],WR[k]/WO[k],WC[k]/WO[k],WE[k]/WO[k],WR[k],WO[k],WE[k],F[k],FI[k]/F[k],FM[k],FE[k]/F[k],C[k],CE[k]/(C[k]?C[k]:1)}' "$@"

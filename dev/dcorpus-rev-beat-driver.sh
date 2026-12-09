#!/usr/bin/env bash
# Reviewer driver: one R process, the beat script over the chosen cases.
cd /c/Users/adf44/source/r/frmtmb-wt-dcorpus || exit 1
date
IDS=d-gp-hsgp-sigz,d-slope-bnd-prop,d-cs-slope-corlim,d-slope-grbyz,d-slope-yz30,d-alias-slope-cor,d-gp-by-step,d-gp-byiso-step,d-gp-zby-step,d-gp-hbypois,d-nl-pole-reslope,d-nl-hill3-probe-hole19,d-nl-pole-ownside,d-skewn-three-bodies,d-ald-qz-sigz,d-nb-cens-start30,d-prior-start-zero-density,d-nl-linbody-y1e6,d-alias-ri-reml,d-slope-smooth-flat,d-slope-corclamp-short,d-slope-noint,c-ber-rs-b,c-ber-rs-a,c-poi-rs-a,c-mix-glm-a,c-skew-ri-a,c-cum-rs-a,c-ext-lat-lca,c-ext-lat-mvn-vvv,c-ext-eam-rdm3,c-ext-ode-lincmt-re,c-real-inhaler,c-nb-rs-b,c-ext-coup-cw-re-reml,c-ext-surv-rp-frailty,c-ext-learn-rev-re,c-ext-spat-car-pois,c-ordb-glm-a,d-gau1e5-sdzero
bash dev/fitcorpus/rscript.sh dev/dcorpus-rev-beat.R "$IDS" dev/dcorpus-rev-beat.tsv 500 150
date
echo "REV-BEAT DRIVER DONE"

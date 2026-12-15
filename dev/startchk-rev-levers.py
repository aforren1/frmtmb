# Reviewer: recompute three lever rows of the findings from join-m6's per-start ends
# and the lane's replays (lev/<lever>/results.tsv). Independent of startchk-levers2.R.
import csv, sys, math
D = "C:/Users/adf44/source/r/frmtmb-wt-startchk/dev/startchk-out/"
def rd(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))
m6 = rd(D + "join-m6/results.tsv"); m5 = {(r["id"], r["k"]): r for r in rd(D + "join-m5/results.tsv")}
tol = 1e-3
def num(x):
    try: return float(x)
    except: return float("nan")
def runs(s):
    if not s or s == "NA": return None
    out = []
    for p in s.split("|"):
        f = p.split(":")
        out.append(dict(sec=num(f[3]), value=(float("nan") if f[4] == "-" else num(f[4])),
                        adm=(float("nan") if f[5] == "-" else num(f[5]))))
    return out
def check(r, vf, L):
    vs = [(j, x["value"]) for j, x in enumerate(r[:L]) if math.isfinite(x["value"]) and x["adm"] == 1]
    allv = [vf] + [v for _, v in vs]
    fin = [v for v in allv if math.isfinite(v)]
    if not fin: return (False, None, False)
    best = min(fin); reach = sum(1 for v in fin if v <= best + tol)
    moved, jb = False, None
    if vs:
        j, v = min(vs, key=lambda t: t[1])
        if not math.isfinite(vf) or v < vf - tol: moved, jb = True, j
    return (moved, jb, reach >= 2)
def reaches(r, vf):
    return [math.isfinite(x["value"]) and x["adm"] == 1 and x["value"] <= vf + tol for x in r]
levers = {"k-4": lambda r, vf: 4, "k-12": lambda r, vf: 12,
          "stop-after-2-reach": lambda r, vf: ([i + 1 for i, h in enumerate(reaches(r, vf)) if h][1:2] or [len(r)])[0]}
right = lambda o: o in ("CORRECT-QUIET", "CORRECT-WARNED")
atmax = lambda o: right(o) or o in ("SE-WRONG-WARNED", "SE-WRONG-SILENT")
sil = lambda o: o in ("SHORT-SILENT", "SE-WRONG-SILENT")
def worse(b, n):
    return (right(b) and not right(n)) or (atmax(b) and not atmax(n)) or (not sil(b) and sil(n)) or \
        (b == "CORRECT-QUIET" and n != "CORRECT-QUIET") or (b not in ("REF-BEATEN", "ERROR") and n in ("REF-BEATEN", "ERROR"))
for nm, lev in levers.items():
    rep = {(r["id"], r["k"]): r["outcome"] for r in rd(D + "lev/" + nm + "/results.tsv")}
    need = set(); saved = 0.0; total = 0.0
    for r in m6:
        rr = runs(r["starts_runs"]); vf = num(r["starts_vfit"])
        if rr is None or not math.isfinite(vf): continue
        n = len(rr); L = min(lev(rr, vf), n)
        total += sum(x["sec"] for x in rr); saved += sum(x["sec"] for x in rr[L:])
        if L >= n: continue
        full, part = check(rr, vf, n), check(rr, vf, L)
        same = (not full[0] and not part[0]) or (full[0] and part[0] and full[1] == part[1] and full[2] == part[2])
        if not same: need.add((r["id"], r["k"]))
    miss = need - set(rep); extra = set(rep) - need
    R = Q = M = S = W = C = 0
    for r in m6:
        key = (r["id"], r["k"]); o = rep.get(key, r["outcome"]) if key in need else r["outcome"]
        kd = r["kind"]; k = int(r["k"])
        if kd == "DEFECT" and k <= 4:
            R += right(o); M += atmax(o); S += sil(o)
        if kd == "CONTROL" and k == 0:
            C += 1; Q += (o == "CORRECT-QUIET")
        if (kd == "DEFECT" and k <= 4) or (kd in ("CONTROL", "NOREPRO") and k == 0):
            W += worse(m5[key]["outcome"], o)
    print(f"{nm}: replay need {len(need)} (lane replayed {len(rep)}, missing {len(miss)}, extra {len(extra)}) "
          f"right {R} atmax {M} silent {S} controls quiet {Q}/{C} worse-vs-m5 {W} saved {saved:.1f} of {total:.1f}")

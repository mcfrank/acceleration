#!/usr/bin/env python3
"""CDI-word frequency across corpora (register-control go/no-go).
Whitespace-word counts (case-insensitive, punct-stripped) of each single-word CDI word in
CHILDES / BabyLM-non-CHILDES / ClimbMix. Reports per-million rates, coverage, and cross-corpus
log-freq profile correlations (low corr = different composition = divergence plausible)."""
import csv, glob, os, sys, collections, math, statistics
import pyarrow.parquet as pq
CDI="/data2/mcfrank/ladder/standard-model-2/model/scripts/feng_eval/cdi_words.txt"
CHILDES="/data2/mcfrank/ladder/TinyDialogues/data/CHILDES_train_ordered.txt"
BABYLM="/data2/mcfrank/babylm/train_100M"
KEEP=["gutenberg","open_subtitles","simple_wiki","bnc_spoken","switchboard"]  # drop childes
CLIMB=os.path.expanduser("~/.cache/autoresearch/data"); N_CLIMB=3
PUNCT=".,!?;:\"'()[]{}*_-"
cdi=[w.strip().lower() for w in open(CDI) if w.strip()]
cdi=[w for w in cdi if " " not in w]; S=set(cdi)
def cnt(lines):
    c=collections.Counter(); tot=0
    for ln in lines:
        for t in ln.lower().split():
            tot+=1; t=t.strip(PUNCT)
            if t in S: c[t]+=1
    return c,tot
def childes():
    with open(CHILDES,errors="ignore") as f: return cnt(f)
def babylm():
    c=collections.Counter(); tot=0
    for s in KEEP:
        with open(os.path.join(BABYLM,s+".train"),errors="ignore") as f:
            cc,tt=cnt(f); c.update(cc); tot+=tt
    return c,tot
def climb():
    c=collections.Counter(); tot=0
    for f in sorted(glob.glob(os.path.join(CLIMB,"*.parquet")))[:N_CLIMB]:
        for b in pq.ParquetFile(f).iter_batches(columns=["text"],batch_size=2000):
            cc,tt=cnt(b.column("text").to_pylist()); c.update(cc); tot+=tt
    return c,tot
corp={}
for n,fn in [("CHILDES",childes),("BabyLM_nonCHILDES",babylm),("ClimbMix",climb)]:
    corp[n]=fn(); print(f"{n}: {corp[n][1]:,} words",file=sys.stderr)
names=list(corp)
def rate(n,w): c,t=corp[n]; return 1e6*c.get(w,0)/t if t else 0.0
with open("/data2/mcfrank/ladder/cdi_freq_corpora.csv","w",newline="") as o:
    wr=csv.writer(o); wr.writerow(["word"]+[n+"_per_m" for n in names])
    for w in cdi: wr.writerow([w]+[f"{rate(n,w):.3f}" for n in names])
print("\n== coverage: # of %d single-word CDI words with per-M rate >= threshold =="%len(cdi))
print("%-20s %8s %8s %8s %8s"%("corpus","any>0",">=1/M",">=10/M","median"))
for n in names:
    r=[rate(n,w) for w in cdi]
    print("%-20s %8d %8d %8d %8.2f"%(n,sum(x>0 for x in r),sum(x>=1 for x in r),sum(x>=10 for x in r),statistics.median(r)))
def logr(n): return [math.log10(rate(n,w)+0.01) for w in cdi]
def pear(a,b):
    ma,mb=sum(a)/len(a),sum(b)/len(b)
    num=sum((x-ma)*(y-mb) for x,y in zip(a,b))
    da=math.sqrt(sum((x-ma)**2 for x in a)); db=math.sqrt(sum((y-mb)**2 for y in b))
    return num/(da*db) if da*db else float("nan")
print("\n== cross-corpus CDI log-freq profile correlation (low = different composition) ==")
for i in range(len(names)):
    for j in range(i+1,len(names)):
        print("  %-18s vs %-18s r=%.3f"%(names[i],names[j],pear(logr(names[i]),logr(names[j]))))

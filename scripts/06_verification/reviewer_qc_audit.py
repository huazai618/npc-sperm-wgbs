#!/usr/bin/env python3
"""Recompute coverage diagnostics and DMC counts; never modifies original analyses.
Usage: python reviewer_qc_audit.py PROJECT_ROOT OUTPUT_ROOT
Requires numpy, pandas, scipy. Maximum 3 parallel sample readers.
CpG records (strand-specific cytosine positions) and CpG dyads are separate units.
"""
from pathlib import Path
import os,sys,json,csv,gzip,hashlib,shutil,platform
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.special import ndtr

ROOT=Path(sys.argv[1]); OUT=Path(sys.argv[2]); OUT.mkdir(parents=True,exist_ok=True)
CACHE=OUT/'work_reference'; CACHE.mkdir(exist_ok=True)
PRIMARY=['chr'+str(i) for i in range(1,23)]+['chrX','chrY']
REF=ROOT/'reference/hg19_bismark/hg19.fa'

def save_tsv(rows,path):
 pd.DataFrame(rows).to_csv(path,sep='\t',index=False,na_rep='NA')

def reference_index():
 rows=[]; name=None; seq=[]
 def flush(name,seq):
  if name not in PRIMARY:return
  b=np.frombuffer(b''.join(seq).upper(),dtype=np.uint8)
  pos=(np.flatnonzero((b[:-1]==67)&(b[1:]==71))+1).astype(np.int64)
  np.save(CACHE/(name+'.npy'),pos)
  rows.append({'chromosome':name,'length_bp':len(b),'reference_CpG_dyads':len(pos)})
 with open(REF,'rb') as f:
  for line in f:
   if line.startswith(b'>'):
    flush(name,seq);name=line[1:].split()[0].decode();seq=[]
   elif name in PRIMARY:seq.append(line.strip())
 flush(name,seq)
 assert len(rows)==24
 save_tsv(rows,OUT/'reference_CpG_denominators.tsv')
 print('REFERENCE_COMPLETE',sum(x['reference_CpG_dyads'] for x in rows),flush=True)

def coverage_one(f):
 f=Path(f); sample=f.name.split('.R1_')[0]
 idx={c:np.load(CACHE/(c+'.npy'),mmap_mode='r') for c in PRIMARY}
 totals={c:np.zeros(len(v),dtype=np.int32) for c,v in idx.items()}
 rows=reads=met=nonprimary=unrecognized=0
 ge={x:0 for x in [1,3,5,10,20]}; hist={}; covcols=['chr','start','end','methylation','m','u']
 for d in pd.read_csv(f,sep='\t',header=None,names=covcols,usecols=[0,1,4,5],chunksize=500000):
  cov=(d.m+d.u).to_numpy(dtype=np.int64);rows+=len(d);reads+=int(cov.sum());met+=int(d.m.sum())
  for x in ge:ge[x]+=int((cov>=x).sum())
  values,counts=np.unique(cov,return_counts=True)
  for v,n in zip(values,counts):hist[int(v)]=hist.get(int(v),0)+int(n)
  for c,g in d.groupby('chr',sort=False):
   if c not in idx:nonprimary+=len(g);continue
   pos=g.start.to_numpy(dtype=np.int64); ref=idx[c]; at=np.searchsorted(ref,pos,side='right')-1
   safe=np.clip(at,0,len(ref)-1); delta=pos-ref[safe]; valid=(at>=0)&((delta==0)|(delta==1))
   unrecognized+=int((~valid).sum())
   np.add.at(totals[c],safe[valid],(g.m+g.u).to_numpy(dtype=np.int32)[valid])
 row={'sample':sample,'observed_CpG_records_all_contigs':rows,'sum_CpG_read_counts_all_contigs':reads,
      'mean_depth_observed_records':reads/rows,'read_weighted_CpG_methylation_pct':100*met/reads,
      'records_nonprimary_contigs':nonprimary,'primary_records_not_in_reference_CpG_context':unrecognized}
 for x,n in ge.items():row[f'records_ge{x}x']=n;row[f'pct_observed_records_ge{x}x']=100*n/rows
 denom=sum(len(v) for v in totals.values());covered=sum(int((v>0).sum()) for v in totals.values());sr=sum(int(v.sum()) for v in totals.values())
 row.update({'primary_reference_CpG_dyads':denom,'primary_covered_CpG_dyads':covered,
             'mean_depth_all_primary_reference_dyads':sr/denom,'mean_depth_covered_primary_dyads':sr/covered})
 for x in [1,3,5,10,20]:
  n=sum(int((v>=x).sum()) for v in totals.values());row[f'primary_dyads_ge{x}x']=n;row[f'pct_primary_reference_dyads_ge{x}x']=100*n/denom
 save_tsv([row],OUT/(sample+'_coverage.tsv'))
 save_tsv([{'depth':v,'record_count':n} for v,n in sorted(hist.items())],OUT/(sample+'_depth_histogram.tsv'))
 print('COVERAGE_COMPLETE',sample,rows,flush=True)
 return row

def dmc_counts():
 paths=[(c,ROOT/'05_dmr_dss_nondirectional'/(c+'_minCG3')/(c+'_DMLtest.tsv.gz'),'original_group_DSS') for c in ['Control_vs_Before','Before_vs_After','Control_vs_After']]
 motif=ROOT/'05_dmr_dss_nondirectional/minCG5_main_analysis/split_R_results/05_cisplatin_DMC_sequence_preference/01_DSS_from_raw_counts/Before_vs_After_DMLtest_from_raw_counts.tsv.gz'
 paths.append(('Before_vs_After',motif,'motif_DSS_rerun'))
 allrows=[]
 for comp,p,analysis in paths:
  counts={};total=finite=0;outf=OUT/(analysis+'_'+comp+'_DMC_delta0.10.tsv.gz')
  first=True
  with gzip.open(outf,'wt') as dest:
   for d in pd.read_csv(p,sep='\t',chunksize=500000):
    total+=len(d);valid=np.isfinite(d.pval);finite+=int(valid.sum())
    masks={'nominal_p_lt_1e-5':valid&(d.pval<1e-5),'site_FDR_lt_0.05':valid&np.isfinite(d.fdr)&(d.fdr<.05)}
    score=1-(ndtr((d['diff']-.1)/d['diff.se'])+ndtr((-d['diff']-.1)/d['diff.se']))
    masks['callDML_delta0.10_score_lt_0.001_FDR_lt_0.05']=valid&np.isfinite(score)&(score<.001)&(d.fdr<.05)&(abs(d['diff'])>=.1)
    for rule,mask in masks.items():
     cc=counts.setdefault(rule,[0,0,0]);cc[0]+=int(mask.sum());cc[1]+=int((mask&(d['diff']>0)).sum());cc[2]+=int((mask&(d['diff']<0)).sum())
    sel=d.loc[masks['callDML_delta0.10_score_lt_0.001_FDR_lt_0.05'],['chr','pos','mu1','mu2','diff','diff.se','pval','fdr']].copy()
    sel['callDML_score']=score[masks['callDML_delta0.10_score_lt_0.001_FDR_lt_0.05']]
    sel.to_csv(dest,sep='\t',index=False,header=first);first=False
  for rule,cc in counts.items():allrows.append({'comparison':comp,'analysis':analysis,'total_output_rows':total,'finite_pvalue_rows':finite,'selection_rule':rule,'count':cc[0],'higher_in_group1':cc[1],'higher_in_group2':cc[2]})
  print('DMC_COMPLETE',comp,analysis,counts,flush=True)
 save_tsv(allrows,OUT/'DMC_counts_recomputed.tsv')

if __name__=='__main__':
 reference_index()
 files=sorted((ROOT/'03_methylation_nondirectional').glob('*.deduplicated.bismark.cov.gz'))
 assert len(files)==12
 with ProcessPoolExecutor(max_workers=3) as ex: rows=list(ex.map(coverage_one,map(str,files)))
 save_tsv(rows,OUT/'CpG_coverage_recomputed.tsv')
 dmc_counts()
 (OUT/'COMPLETED.txt').write_text('Recomputed from original coverage files and stored DSS output tables.\nNo raw alignment or DSS model refitting performed.\n')

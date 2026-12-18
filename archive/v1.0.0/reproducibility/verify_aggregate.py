#!/usr/bin/env python3
"""Portable aggregate arithmetic verifier; no VEP, scheduler, raw input, or network."""
import csv, hashlib, io, json, math, sys
from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction as F
from scipy.special import log_ndtr

def require(ok, msg):
    if not ok: raise ValueError(msg)

def close(got, expected, label):
    if got is None or expected == '':
        require(got is None and expected == '', label)
    else:
        require(math.isclose(float(got), float(expected), rel_tol=2e-10, abs_tol=2e-10),
                f'{label}: {got} != {expected}')

def sha(b): return hashlib.sha256(b).hexdigest()
def ratio(hist, strata):
    # hist: per stratum (ineligible, minus, zero, plus); direct category moments.
    d=sum(F(N,n)*(n-hist[h][0]) for h,(N,n) in strata.items())
    q=sum(F(N,n)*(hist[h][3]-hist[h][1]) for h,(N,n) in strata.items())
    e=sum(n-hist[h][0] for h,(N,n) in strata.items())
    require(d>0 and e>0, 'empty denominator')
    theta=q/d
    var=F(0)
    for h,(N,n) in strata.items():
        counts=hist[h]
        require(sum(counts)==n and min(counts)>=0, f'invalid counts: {h}')
        if N==n: continue
        z=(F(0),-1-theta,-theta,1-theta)
        center=sum(c*v for c,v in zip(counts,z))/n
        s2=sum(c*(v-center)**2 for c,v in zip(counts,z))/(n-1)
        var+=F(N*(N-n),n)*s2
    se=math.sqrt(float(var/d**2))
    est=float(theta)
    return {'estimate':est,'weighted_eligible':float(d),'eligible':e,
            'unweighted':sum(c[3]-c[1] for c in hist.values())/e,
            'weighted_changed':float(q),'se':se,
            'lower':est-1.95996398454*se if se else None,
            'upper':est+1.95996398454*se if se else None,
            'log10_p':(math.log(2)+float(log_ndtr(-abs(est/se))))/math.log(10) if se else None}


SOURCE_ARCHIVE_SHA='315f078da7aec77196c64f2a4fc6feed91e4802175e7595fa340f492e3bb2c0f'
EXPECTED_MANIFEST_SHA='736cc41b683d67e0ea47503d0c4126d03baa62e1dc59a753c6cb6bad17856b6e'

def main(path):
    root=Path(path).resolve()
    data=(root/'SHA256SUMS').read_bytes()
    digest=sha(data)
    require(digest==EXPECTED_MANIFEST_SHA,'aggregate manifest digest')
    manifest={name:hash_ for hash_,name in (line.split('  ',1) for line in data.decode().splitlines())}
    require(len(manifest)==24,'manifest inventory')
    require({p.relative_to(root).as_posix() for p in root.rglob('*.csv')}==set(manifest),'CSV inventory')
    for name,hash_ in manifest.items():
        p=root/name
        require(p.resolve().is_relative_to(root) and sha(p.read_bytes())==hash_,name)
    def read(name):
        return list(csv.DictReader(io.StringIO((root/(name+'.csv')).read_bytes().decode())))
    s=read('S1_design/sampling_strata')
    strata={r['stratum_id']:(int(r['frame_N']),int(r['sample_n'])) for r in s}
    require(len(strata)==8 and sum(N for N,n in strata.values())==4565901 and sum(n for N,n in strata.values())==100000,'strata')
    for r in s:
        N,n=strata[r['stratum_id']]
        close(F(n,N),r['inclusion_probability'],'probability')
        close(F(N,n),r['design_weight_N_over_n'],'weight')
    hs=defaultdict(dict)
    def key(r): return (r['pair_id'],r['contrast_id'])
    for r in read('S3_primary/paired_stratum_counts'):
        require(r['stratum_id'] not in hs[key(r)],'duplicate paired row')
        hs[key(r)][r['stratum_id']]=tuple(int(r[f]) for f in ('ineligible','minus','zero','plus'))
    results=[]; signatures=defaultdict(list)
    for r in read('S3_primary/hypothesis_contrasts'):
        k=key(r); h=hs.pop(k)
        require(set(h)==set(strata),'stratum keys')
        if r['family']=='H1':
            h={name:(i,p,z,m) for name,(i,m,z,p) in h.items()}
        v=ratio(h,strata)
        for a,b in [('estimate','estimate_fraction_difference'),('weighted_eligible','eligible_weight'),('eligible','eligible_sample'),('unweighted','unweighted_fraction_difference'),('se','se'),('lower','ci95_lower'),('upper','ci95_upper'),('log10_p','log10_p')]:
            close(v[a],r[b],f'{k} {a}')
        require((v['se']>0)==(r['status']=='ESTIMABLE_UNDER_TOKEN_SCOPE'),f'status {k}')
        if v['se']>0: signatures[(k[0],tuple(sorted(h.items())))].append({'contrast_id':r['contrast_id'],'family':r['family'],'terms':json.loads(r['terms_json'])})
        results.append((r,v))
    require(not hs and len(results)==63,'contrast inventory')
    counts=Counter()
    adjusted=[]
    for family in ('H1','H2'):
        grp=sorted(((r,v) for r,v in results if r['family'].startswith(family)),
                   key=lambda rv:rv[1]['log10_p'] if rv[1]['log10_p'] is not None else 0)
        running=-math.inf
        for i,(r,v) in enumerate(grp):
            p=v['log10_p']
            if p is None:
                close(None,r['holm_log10_p'],'nonestimable adjusted')
                counts[r['family']+'_nonestimable']+=1
            else:
                running=max(running,min(0,p+math.log10(len(grp)-i)))
                close(running,r['holm_log10_p'],'Holm')
                require(running<math.log10(.05),'not significant')
                counts[r['family']+'_significant']+=1
                adjusted.append(running)
    require(len(signatures)==18 and all(len(v)==2 for v in signatures.values()),'duplicate profiles')
    duplicate_groups=[{'pair':k[0],'contrasts':v} for k,v in signatures.items()]
    counts_dup=Counter(tuple(sorted(x['family'] for x in v)) for v in signatures.values())
    require(counts_dup=={('H1','H2_between'):9,('H2_within','H2_within'):9},'duplication pattern')
    domain_hist=defaultdict(dict)
    for r in read('S4_robustness/stratum_domains'):
        k=(r['pair_id'],r['domain']); h=r['stratum_id']
        N,n=strata[h]; e=int(r['eligible']); c=int(r['changed'])
        require((int(r['N']), int(r['n']))==(N,n),'stratum N/n')
        require(0<=c<=e<=n and h not in domain_hist[k],'stratum count')
        domain_hist[k][h]=(n-e,0,e-c,c)
        if e:
            close(c/e,r['conditional_change'],'stratum rate')
        else: close(None,r['conditional_change'],'empty stratum')
    domains=read('S3_primary/domain_summaries')
    primary={}
    for r in domains:
        k=(r['pair_id'],r['domain']); hist=domain_hist[k]
        v=ratio(hist,strata)
        for a,b in [('estimate','weighted_change'),('weighted_eligible','weighted_eligible'),('eligible','eligible_sample'),('unweighted','unweighted_change'),('weighted_changed','weighted_changed'),('se','se'),('lower','ci95_lower'),('upper','ci95_upper')]:
            close(v[a],r[b],f'{k} {a}')
        close(v['weighted_eligible']/4565901,r['weighted_eligibility'],'weighted eligibility')
        if k[1] in ('M1','M2','M3'): primary[k]=v
    loos={}
    for r in read('S4_robustness/leave_one_stratum_out'):
        k=(r['pair_id'],r['domain']); h=r['excluded_stratum']
        ss={a:v for a,v in strata.items() if a!=h}
        v=ratio({a:domain_hist[k][a] for a in ss},ss)
        close(v['estimate'],r['conditional_change'],'LOO ratio')
        close(v['weighted_eligible'],r['remaining_weighted_eligible'],'LOO eligible')
        close(sum(N for N,n in ss.values()),r['target_frame'],'LOO frame')
        loos[k+(h,)]=v['estimate']
    require(len(loos)==240,'LOO inventory')
    exceptions=[]; loo_pass=0
    for pair in sorted({p for p,d in primary}):
        require(all(primary[pair,'M1'][metric]<primary[pair,'M3'][metric]<primary[pair,'M2'][metric] for metric in ('estimate','unweighted')),'pooled ordering')
        for h in strata:
            vals={d:domain_hist[pair,d][h][3]/(strata[h][1]-domain_hist[pair,d][h][0]) for d in ('M1','M2','M3')}
            if not vals['M1']<vals['M3']<vals['M2']: exceptions.append({'pair':pair,'stratum':h,'rates':vals})
            loo_pass+=loos[pair,'M1',h]<loos[pair,'M3',h]<loos[pair,'M2',h]
    require(len(exceptions)==5 and loo_pass==48,'robustness ordering')
    runs=read('S2_execution/primary_run_accounting')
    require(len(runs)==8 and len({(r['release'],r['run']) for r in runs})==8,'run inventory')
    require(all(r['state']=='COMPLETED' and r['exit_code']=='0:0' and int(r['annotated_alleles'])==100000 for r in runs),'run status')
    rep=read('S2_execution/repeatability')
    require(len(rep)==4 and all(int(r['discrepancy_count'])==0 and r['file_bytes_equal']=='False' and all(int(r[f])==100000 for f in ('alleles','ordered_equal','multiset_equal','projection_equal')) for r in rep),'repeatability')
    trans=read('S3_primary/transition_state_rates')
    zeros=[r for r in trans if r['domain'] in ('M1','M2','M3') and r['state'] in ('gain','loss')]
    require(len(zeros)==36 and all(int(r['sample_count'])==0 for r in zeros),'complete gain/loss counts')
    out={'status':'AGGREGATE_ARITHMETIC_RECONCILED','source_archive_sha256':SOURCE_ARCHIVE_SHA,'data_manifest_sha256':digest,'manifest_members':len(manifest),'strata':len(strata),
         'frame':4565901,'sample':100000,'contrast_counts':dict(counts),'distinct_estimable_count_profiles':len(signatures),
         'duplicate_groups':duplicate_groups,'largest_adjusted_log10_p':max(adjusted),'domain_summaries_reconciled':len(domains),
         'loo_reconciled':len(loos),'primary_loo_ordering_pass':loo_pass,'primary_individual_ordering_pass':48-len(exceptions),
         'primary_individual_ordering_exceptions':exceptions,
         'primary_90_116':{d:primary['T06',d] for d in ('M1','M2','M3')},
         'primary_runs':len(runs),'allele_environment_evaluations':sum(int(r['annotated_alleles']) for r in runs),
         'raw_CSQ_entries':sum(int(r['raw_CSQ_entries']) for r in runs),'paired_repeatability_comparisons':sum(int(r['alleles']) for r in rep),
         'whole_file_equal_pairs':sum(r['file_bytes_equal']=='True' for r in rep),'zero_complete_gain_loss_cells':len(zeros),
         'scope':'Archived aggregate arithmetic, not independent raw biological or pipeline reconstruction; duplicate count profiles are not independent tests.'}
    require(out['raw_CSQ_entries']==12078874,'raw CSQ accounting')
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    if len(sys.argv)>2:raise SystemExit('Usage: python verify_aggregate.py [aggregate_directory]')
    main(Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parent/'aggregate')

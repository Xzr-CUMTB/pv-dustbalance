"""Exact finite random-order recursion and held-condition seven-policy comparisons."""
from functools import lru_cache
from itertools import combinations
import json
import numpy as np
import pandas as pd
from pathlib import Path
from .resource_api import DATA,POLICIES,catalog,design,history,ordering,assessment,_labels,decide

OUT = Path(__file__).absolute().parents[1] / 'results'

@lru_cache(maxsize=3000)
def arrays(case,goals,cap,precision):
    g,goals,arms,floors,costs=design(case,goals,cap)
    labels=_labels(case)
    def a(col):
        return labels.pivot(index='treatment',columns='endpoint_id',values=col).loc[list(arms),list(goals)].to_numpy()
    y=a('residual')
    return goals,arms,floors,costs,y,(a('lower') if precision=='reading' else y),(a('upper') if precision=='reading' else y)

def quality(y,mode,choices,front,by_goal,w,worst):
    if mode=='pareto':
        truth={i for i in range(len(y)) if not ((y<=y[i]).all(1)&(y<y[i]).any(1)).any()}
        return float(set(front)!=truth)
    if mode=='per_goal':return max(max(y[by_goal[:,k],k])-min(y[:,k]) for k in range(y.shape[1]))
    pick=min(choices,key=lambda i:(np.max(worst[i]),i))
    if mode=='weighted':
        v=y@w;return v[pick]-v.min()
    return (y[pick]-y.min(0)).max()

def replay(case,goals,cap,precision,mode,tol,weights,split,policies,budget=None):
    goals,arms,floors,costs,y,low,high=arrays(case,goals,cap,precision)
    n,e=y.shape;w=np.array(weights if weights else [1]*e,float);w/=w.sum()
    states,ids,dist=history(case,goals,arms,split);last=(1<<n)-1
    @lru_cache(maxsize=None)
    def state(mask):
        ix=np.array([(mask>>j)&1 for j in range(n)],bool)
        seen=np.broadcast_to(ix[:,None],(n,e))
        lo=np.where(seen,low,floors);hi=np.where(seen,high,np.inf)
        ok,choices,front,by_goal,worst=assessment(lo,hi,tol,mode,w)
        loss=quality(y,mode,choices,front,by_goal,w,worst) if ok else 0.
        return lo,hi,seen,ok,loss,len(front)
    def terminal(mask):
        lo,hi,seen,ok,l,sz=state(mask);m=bin(mask).count('1')
        if ok or mask==last or (budget is not None and m+1>=budget):
            return np.array([m+int(m>0),float(ok),l,sz,float(ok and l>(0 if mode=='pareto' else tol)+1e-9)])
        return None
    @lru_cache(maxsize=None)
    def random_path(mask):
        x=terminal(mask)
        if x is not None:return x
        return np.mean([random_path(mask|(1<<j)) for j in range(n) if not mask&(1<<j)],axis=0)
    result=[]
    for policy in policies:
        if policy=='random':
            score=random_path(0)
        else:
            mask=0
            while True:
                score=terminal(mask)
                if score is not None:break
                lo,hi,seen,*_=state(mask)
                order,_=ordering(policy,case,arms,goals,costs,states,dist,lo,hi,seen,mode,tol,w,0)
                mask|=1<<order[0]
        result.append(dict(case_id=case,study=case.split('|')[0],goals=';'.join(goals),cap=cap,
            precision=precision,objective=mode,tolerance=tol,weights=';'.join(f'{v:.4f}' for v in w),split=split,
            policy=policy,active_options=n,full_arms=n+1,historical_cases=len(states),donors=';'.join(ids),
            budget=budget,used_arms=score[0],saved=n+1-score[0],certification=score[1],
            loss_if_certified=score[2]/score[1] if score[1] else np.nan,returned_set_size=score[3],wrong_certification=score[4]))
    return result

def native(case,precision,tol):
    # Original endpoint menu: candidates absent from the appendix are retained in the single-height menu.
    g=catalog();g=g[(g.case_id==case)&g.primary_endpoint]
    arms=tuple(sorted(g.treatment.unique()));n=len(arms)
    goals=tuple(sorted(g.endpoint_id.unique()))
    lbl=_labels(case).set_index(['treatment','endpoint_id'])
    ids=[np.array([i for i,a in enumerate(arms) if (a,e) in lbl.index]) for e in goals]
    intervals=[]
    for e,idx in zip(goals,ids):
        v=lbl.loc[[(arms[i],e) for i in idx]]
        intervals.append((v.lower.to_numpy(),v.upper.to_numpy()) if precision=='reading' else (v.residual.to_numpy(),v.residual.to_numpy()))
    def solve(subgoals,order):
        options=sorted(set(int(i) for j in subgoals for i in ids[j]))
        @lru_cache(maxsize=None)
        def dp(mask):
            picked=[i for i in options if mask&(1<<i)]
            ok=True
            for j in subgoals:
                idx=ids[j];lo,hi=intervals[j];seen=np.isin(idx,picked)
                l=np.where(seen,lo,0);h=np.where(seen,hi,np.inf)
                risk=np.array([max(0.,h[k]-np.delete(l,k).min()) for k in range(len(idx))])
                if not (risk<=tol+1e-12).any():ok=False;break
            if ok or len(picked)==len(options):return np.array([len(picked)+bool(picked),float(ok)])
            av=[i for i in options if i not in picked]
            if order=='coverage':
                cv={i:g[g.treatment==arms[i]].coverage_pct.iloc[0] if 'coverage_pct' in g else g[g.treatment==arms[i]].resource_value.iloc[0] for i in av}
                # The benchmark uses randomized ties and applies the coverage rule only for truly recorded percent cover.
                if g.resource_unit.iloc[0]=='coverage_pct':av=[i for i in av if cv[i]==max(cv.values())]
            return np.mean([dp(mask|(1<<i)) for i in av],axis=0)
        return dp(0)
    out=[]
    for order in ['random','coverage']:
        for run in ['standardized','shared_native']:
            if run=='standardized':
                rs=[solve((j,),order) for j in range(len(goals))];full=sum(len(k)+1 for k in ids)
                spent=sum(a[0] for a in rs);cert=np.mean([a[1] for a in rs])
            else:
                spent,cert=solve(tuple(range(len(goals))),order);full=n+1
            out.append(dict(case_id=case,study=g.study.iloc[0],scope=run,order=order,precision=precision,tolerance=tol,
                full_arms=full,used_arms=spent,saved_arms=full-spent,certification=cert))
    return out

def go():
    bank=[];original=[];separate=[];decisions=[];cert_resource=[]
    for case,g in catalog().groupby('case_id'):
        print(case,flush=True)
        st=g.study.iloc[0];primary=tuple(sorted(g[g.primary_endpoint].endpoint_id.unique()))
        default=(('single',) if len(primary)==1 else ('all','per_goal','weighted','pareto'))
        cap={'Qiu2020':40,'Xu2026':60,'Zhou2024':20,'Liu2020_Minqin':200,'Wang2020_checkerboard':3}[st]
        for precision in ['point','reading']:
            for tol in [.01,.025,.05,.1]:original.extend(native(case,precision,tol))
            for lim in [None,cap]:
                for mode in default:
                    for split in ['wind','project']:
                        bank.extend(replay(case,primary,lim,precision,mode,.05,None,split,POLICIES))
            for e in primary:
                separate.extend(replay(case,(e,),None,precision,'single',.05,None,'wind',POLICIES))
            if len(primary)>1:
                for i in range(len(primary)):
                    w=[.25/(len(primary)-1)]*len(primary);w[i]=.75
                    separate.extend(replay(case,primary,None,precision,'weighted',.05,w,'wind',POLICIES))
            if st=='Zhou2024':
                extended=primary+('E2',)
                for mode in ['all','per_goal','weighted','pareto']:
                    separate.extend(replay(case,extended,None,precision,mode,.05,None,'wind',POLICIES))
        # Fixed total resources compare certification at identical partial budget (one shared CK + at most two active).
        for mode in default:
            separate.extend(replay(case,primary,None,'point',mode,.05,None,'wind',POLICIES,budget=3))
        for goals in ([primary,primary+('E2',)] if st=='Zhou2024' else [primary]):
            for capval in [None,cap]:
                for precision in ['point','reading']:
                    gs,arms,floor,costs,y,l,h=arrays(case,goals,capval,precision)
                    measured={a:{e:[l[i,k],h[i,k]] for k,e in enumerate(gs)} for i,a in enumerate(arms)}
                    modes=[('all',None),('pareto',None),('per_goal',None),('weighted',None)]
                    if len(gs)>1:
                        modes.extend(('weighted',{f:(.75 if f==e else .25/(len(gs)-1)) for f in gs}) for e in gs)
                    for mode,w in modes:
                        answer=decide(case,measured,goals=goals,mode=mode,resource_cap=capval,precision=precision,weights=w)
                        decisions.append(dict(case_id=case,goals=';'.join(gs),cap=capval,precision=precision,
                            objective=mode,weights=json.dumps(answer['weights']),certified=answer['certified'],
                            recommended=answer['recommendation'],possible_pareto_or_weighted=';'.join(answer['candidate_set']),
                            certified_by_goal=json.dumps(answer['certified_by_goal']),reason=answer['reason']))
    a=pd.DataFrame(bank);b=pd.DataFrame(separate);n=pd.DataFrame(original)
    assert a.wrong_certification.max()==0 and b.wrong_certification.max()==0
    a.to_csv(OUT/'policies_by_condition.csv',index=False);b.to_csv(OUT/'goal_weight_budget_sensitivity.csv',index=False)
    n.to_csv(OUT/'native_sharing_replay.csv',index=False)
    pd.DataFrame(decisions).to_csv(OUT/'full_observed_choices.csv',index=False)
    sums=a.groupby(['objective','precision','split','policy',a.cap.notna().rename('capped')]).agg(
        cases=('case_id','size'),physical_full=('full_arms','sum'),test_arms=('used_arms','sum'),saved=('saved','sum'),
        certified_cases=('certification','sum'),wrong=('wrong_certification','sum')).reset_index()
    sums.to_csv(OUT/'policy_summary.csv',index=False)
    n.groupby(['scope','order','precision','tolerance']).agg(full=('full_arms','sum'),spent=('used_arms','sum'),saved=('saved_arms','sum')).reset_index().to_csv(OUT/'sharing_frontier.csv',index=False)

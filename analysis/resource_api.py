"""Budgeted shared-control measurements on the finite catalog. Target labels are never read by decide."""
from functools import lru_cache
from pathlib import Path
import hashlib
import math

import numpy as np
import pandas as pd

DATA=Path(__file__).absolute().parents[1]/'data/resource'
POLICIES=('random','historical_mean','local_experience','coverage','mechanism','scalar_value','joint_value')

@lru_cache(maxsize=1)
def catalog():
    return pd.read_csv(DATA/'catalog.csv')

@lru_cache(maxsize=None)
def _labels(case):
    return pd.read_csv(DATA/'labels'/(case.replace('|','__')+'.csv'))

def native_ratio_interval(treatment,control,*,treated_error=0.,control_error=0.,nonnegative=True):
    vals=[treatment,control,treated_error,control_error]
    if not np.isfinite(vals).all() or treated_error<0 or control_error<0 or control<=control_error:
        raise ValueError('Supply finite measured values, nonnegative reading errors and positive control lower bound.')
    if nonnegative and treatment<0:raise ValueError('Negative measurement for a nonnegative target.')
    possible=[(treatment+delta)/(control+other) for delta in [-treated_error,treated_error] for other in [-control_error,control_error]]
    return [max(0.,min(possible)) if nonnegative else min(possible),max(possible)]

def _tie(case,arm):
    return hashlib.sha256((case+'|'+arm).encode()).hexdigest()

@lru_cache(maxsize=512)
def design(case,goals,cap):
    cat=catalog();g=cat[cat.case_id==case]
    if g.empty:raise KeyError(case)
    if not goals:goals=tuple(sorted(g.loc[g.primary_endpoint,'endpoint_id'].unique()))
    if len(set(goals))!=len(goals) or set(goals)-set(g.endpoint_id):raise ValueError('Unknown or duplicate requested channel.')
    c=g[g.endpoint_id.isin(goals)]
    if cap is not None:
        if not np.isfinite(cap) or cap<0:raise ValueError('Resource cap must be finite and nonnegative.')
        c=c[c.resource_value<=cap]
    arms=tuple(sorted([a for a,k in c.groupby('treatment') if set(k.endpoint_id)==set(goals)],key=lambda x:_tie(case,x)))
    floors=np.array([0. if g.loc[g.endpoint_id==e,'nonnegative'].all() else -np.inf for e in goals])
    costs={a:float(c[c.treatment==a].resource_value.iloc[0]) for a in arms}
    return g,goals,arms,floors,costs

@lru_cache(maxsize=1024)
def history(case,goals,arms,split):
    cat=catalog();meta=cat[cat.case_id==case].iloc[0]
    # Raw-dose identities are matched exactly; wood rods, real maize straw, rock and SCBs are distinct.
    states=[];dist=[];ids=[]
    for other,q in cat.groupby('case_id'):
        m=q.iloc[0]
        if other==case or (split=='project' and m.study==meta.study):continue
        if m.study==meta.study and (not np.isfinite(meta.wind_ms) or m.wind_ms==meta.wind_ms):continue
        # No prediction or rescaling of missing channels or different active comparators.
        eligible=q[q.treatment.isin(arms)&q.endpoint_id.isin(goals)]
        if len(eligible)!=len(arms)*len(goals) or set(eligible.control)!={meta.control}:continue
        v=_labels(other).pivot(index='treatment',columns='endpoint_id',values='residual').loc[list(arms),list(goals)].to_numpy()
        states.append(v);ids.append(other)
        dist.append((int(m.site!=meta.site),int(str(m.supply)!=str(meta.supply)),abs(m.wind_ms-meta.wind_ms) if np.isfinite(m.wind_ms+meta.wind_ms) else 999))
    return np.array(states),tuple(ids),tuple(dist)

def _intervals(arms,goals,floors,observed):
    lo=np.broadcast_to(floors,(len(arms),len(goals))).copy();hi=np.full(lo.shape,np.inf);seen=np.zeros(lo.shape,bool)
    if set(observed)-set(arms):raise ValueError('Observation for infeasible or unknown treatment.')
    for i,a in enumerate(arms):
        for e,v in observed.get(a,{}).items():
            if e not in goals:raise ValueError('Observation for an unrequested channel.')
            j=goals.index(e);v=[v,v] if np.isscalar(v) else v
            if len(v)!=2 or not np.isfinite(v).all() or v[0]>v[1] or v[0]<floors[j]-1e-12:
                raise ValueError('Invalid residual interval.')
            lo[i,j],hi[i,j]=v;seen[i,j]=True
    return lo,hi,seen

def assessment(lo,hi,tol,mode,weights):
    n,e=lo.shape
    # Lower bounds of other arms only. A candidate cannot incur regret against itself.
    competitor=np.vstack([lo[np.arange(n)!=i].min(axis=0) if n>1 else np.full(e,np.inf) for i in range(n)])
    with np.errstate(invalid='ignore'):
        worst=np.maximum(hi-competitor,0.) if n>1 else np.zeros_like(lo)
    by_goal=worst<=tol+1e-12
    if mode=='weighted':
        use=weights>0
        return assessment((lo[:,use]@weights[use])[:,None],(hi[:,use]@weights[use])[:,None],tol,'single',np.ones(1))
    possible=[];sure_front=[]
    for i in range(n):
        other=np.arange(n)!=i
        sure_dominated=((hi[other]<=lo[i]).all(1)&(hi[other]<lo[i]).any(1)).any()
        could_be_dominated=((lo[other]<=hi[i]).all(1)&(lo[other]<hi[i]).any(1)).any()
        if not sure_dominated:possible.append(i)
        if not could_be_dominated:sure_front.append(i)
    eligible=np.flatnonzero(by_goal.all(1)).tolist()
    certified=bool(eligible)
    if mode=='pareto':certified=possible==sure_front
    if mode=='per_goal':certified=bool(by_goal.any(0).all())
    return certified,eligible,possible,by_goal,worst

def _value_scores(z,seen,mode,tol,weights,policy):
    # Expected regret over historical menus: Scalar value bins a scalar readout; joint policy conditions on the full bundle.
    def utility(a):
        if mode=='all' or mode=='per_goal' or mode=='pareto':
            return -(a-a.min(axis=1,keepdims=True)).max(axis=2)
        return -(a@weights)
    u=utility(z)
    if policy=='scalar_value':
        u=-(z@weights)
    prior=u.mean(0).max();val=np.zeros(z.shape[1])
    for i in range(z.shape[1]):
        projected=z[:,i,:]@weights if policy=='scalar_value' else z[:,i,:]
        points=np.atleast_2d(projected).reshape(len(z),-1)
        # Groups are formed from observed donor values only; each group's diameter is <= 0.025 in each channel.
        groups=[]
        for k in sorted(range(len(z)),key=lambda k:tuple(points[k])):
            match=next((b for b in groups if np.all(np.ptp(points[b+[k]],axis=0)<=.025+1e-12)),None)
            if match is None:groups.append([k])
            else:match.append(k)
        val[i]=sum(len(b)/len(z)*u[b].mean(0).max() for b in groups)-prior
    return val

def ordering(policy,case,arms,goals,costs,states,dist,lo,hi,seen,mode,tol,w,seed):
    if policy not in POLICIES:raise ValueError(policy)
    available=np.flatnonzero(~seen.all(1)).tolist()
    if not available:return [],False
    no_support=not len(states)
    # Fallback and all ties depend only on visible candidate identities, never the observed winner.
    ties={j:_tie(case,arms[j]) for j in available}
    score=np.zeros(len(arms));secondary=np.zeros(len(arms))
    if policy=='random':ties={j:_tie(case+'|'+str(seed),arms[j]) for j in available}
    elif policy in ('coverage','mechanism'):
        if 'Liu2020' in case:
            # Continuous or smaller open intervals offer more continuous shelter; no material cost assigned.
            if policy=='mechanism':score=np.array([2 if 'continuous' in a else 1 if 'gap60m' in a else 0 for a in arms])
            else:score=np.array([costs[a] for a in arms])
        elif 'Wang2020' not in case:score=np.array([costs[a] for a in arms])
    elif len(states):
        z=states.copy()
        if policy=='local_experience':
            ds=min(dist);z=z[[j for j,d in enumerate(dist) if d==ds]]
        if policy in ['scalar_value','joint_value'] and seen.any():
            v=z[:,seen]
            diff=np.maximum(np.maximum(lo[seen]-v,v-hi[seen]),0.).max(axis=1)
            keep=diff<=.05
            if not keep.any():keep=diff<=diff.min()+.025
            z=z[keep];z[:,seen]=(lo[seen]+hi[seen])/2.
        score=-(z.mean(0)@w)
        if policy in ['scalar_value','joint_value']:
            secondary=score.copy()
            score=_value_scores(z,seen,mode,tol,w,policy)
            if policy=='joint_value':
                # Among equal information gains, favor an arm with an observed donor record of closing all goals.
                residual=z[:,:,w>0]
                success=(residual<=tol+1e-12).all(axis=2).mean(0)
                secondary=success+1e-5*np.tanh(secondary)
    return sorted(available,key=lambda j:(-round(score[j],10),-round(secondary[j],10),ties[j])),no_support

def decide(case_id,observed=None,*,goals=None,weights=None,tolerance=.05,resource_cap=None,mode='all',
           policy='joint_value',budget=None,precision='point',split='wind',seed=0):
    if not np.isfinite(tolerance) or tolerance<0 or mode not in ('single','all','per_goal','weighted','pareto') or split not in ('wind','project'):
        raise ValueError('Invalid tolerance, objective or holdout.')
    if precision not in ('point','reading'):raise ValueError('precision must be point or reading')
    if budget is not None and (not isinstance(budget,(int,np.integer)) or budget<0):raise ValueError('budget counts integer condition arms including the control')
    observed=observed or {}
    g,goals,arms,floors,costs=design(case_id,tuple(goals or []),resource_cap)
    if mode=='single' and len(goals)!=1:raise ValueError('single requires one goal')
    if weights is not None and (set(weights)!=set(goals)):raise ValueError('Give one finite weight per goal.')
    w=np.array([weights[e] if weights is not None else 1. for e in goals])
    if not np.isfinite(w).all() or (w<0).any() or w.sum()<=0:raise ValueError('Invalid weights.')
    w=w/w.sum()
    out=dict(case_id=case_id,goals=list(goals),feasible=list(arms),excluded=sorted(set(g.treatment)-set(arms)),
        resource_unit=g.resource_unit.iloc[0],weights=dict(zip(goals,w.tolist())),mode=mode,policy=policy,
        precision=precision,evidence_scope='normalized published condition means; common measured candidate subset',
        certified=False,recommendation=None,candidate_set=list(arms),next_measurement=None,history_cases=[])
    if not arms:return {**out,'reason':'no_feasible_candidate_with_all_requested_channels'}
    lo,hi,seen=_intervals(arms,goals,floors,observed)
    spent=int(seen.any(1).sum())+int(seen.any())
    if budget is not None and spent>budget:raise ValueError('Measurements already exceed budget.')
    ok,choices,pareto,by_goal,worst=assessment(lo,hi,tolerance,mode,w)
    out.update(certified=ok,candidate_set=[arms[j] for j in pareto],spent_condition_arms=spent,
        normalized_residual_intervals={a:{e:[float(lo[i,k]) if np.isfinite(lo[i,k]) else None,float(hi[i,k]) if np.isfinite(hi[i,k]) else None] for k,e in enumerate(goals)} for i,a in enumerate(arms)})
    out['effect_reduction_intervals']={
        a:{e:[None if upper is None else 1.-upper,None if lower is None else 1.-lower]
           for e,(lower,upper) in channels.items()} for a,channels in out['normalized_residual_intervals'].items()}
    out['certified_by_goal']={} if mode=='weighted' else {e:[arms[i] for i in np.flatnonzero(by_goal[:,k])] for k,e in enumerate(goals)}
    if ok:
        if choices and mode!='pareto':out['recommendation']=arms[min(choices,key=lambda j:(np.max(worst[j]),_tie(case_id,arms[j])))]
        return {**out,'reason':'certified_on_supplied_intervals'}
    if seen.all():return {**out,'reason':'all_observed_no_common_certificate'}
    states,ids,dist=history(case_id,goals,arms,split)
    order,cold=ordering(policy,case_id,arms,goals,costs,states,dist,lo,hi,seen,mode,tolerance,w,seed)
    out['history_cases']=list(ids)
    for j in order:
        needed=int(not seen[j].any())+int(not seen.any())
        if budget is not None and needed+spent>budget:continue
        next_action=dict(treatment=arms[j],channels=[goals[k] for k in np.flatnonzero(~seen[j])],
            shared_control=g.shared_control_id.iloc[0],need_control=not bool(seen.any()),additional_condition_arms=needed,
            resource=costs[arms[j]],within_condition_channel_cost_unpriced=bool(seen[j].any()))
        return {**out,'next_measurement':next_action,'reason':('cold_start_no_matched_history' if cold and policy in ('joint_value','scalar_value','historical_mean','local_experience') else 'additional_measurement_required')}
    return {**out,'reason':'budget_exhausted'}

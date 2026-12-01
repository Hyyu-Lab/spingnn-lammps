"""Moment-only adapter for independent records with caller-supplied fold learning.

The builder learns on the supplied training indices and returns N, D, absolute
D bounds and coefficient proofs. No population value enters this API.
Every full/deletion fit saves all original columns plus its projected pair.
"""
import time

import numpy as np

from .compatibility import certified_pool, guard
from .inference import covariance_jackknife, fieller, fit_weight, pooled_pair
from .quotient import certify
from .roundoff import shape_depth


def crossfit_pairs(raw,labels,builder,*,capture_base_scale=False):
    nout=[None]*len(raw);dout=[None]*len(raw);uout=[None]*len(raw)
    projected_n=[None]*len(raw);projected_d=[None]*len(raw)
    errors=[None]*len(raw);info=[]
    base_scale=[None]*len(raw)
    for fold in (0,1):
        train=[i for i,l in enumerate(labels) if l!=fold]
        test=[i for i,l in enumerate(labels) if l==fold]
        if len(train)<2 or not test:raise ValueError('INSUFFICIENT_SEEDS')
        rows=builder(raw,train)
        bounds=np.mean([rows[i][2].mean(0) for i in train],axis=0)
        c,fit_info=fit_weight([(rows[i][0],rows[i][1]) for i in train],
            denominator_bounds=bounds,provenance=[rows[i][3] for i in train])
        info.append(fit_info)
        for i in test:
            n,d,u,proof=rows[i]
            _,errors[i]=certify(n,d,proof,return_bounds=True)
            nout[i]=n;dout[i]=d;uout[i]=(u@abs(c))[:,None]
            projected_n[i]=(n@c)[:,None];projected_d[i]=(d@c)[:,None]
            if capture_base_scale:base_scale[i]=u.mean(0)
    # Pool the projected scalar through its unchanged scalar path. A wider
    # NumPy sum can use a different addition order, so it must not replace it.
    point=np.column_stack([pooled_pair(nout,dout),pooled_pair(projected_n,projected_d)])
    capture=time.perf_counter()
    error=certified_pool(nout,dout,errors)
    capture=time.perf_counter()-capture
    full_scale=np.mean(base_scale,axis=0) if capture_base_scale else None
    return point,error,info,uout,capture,full_scale,max(map(len,nout))


def _analyze_pairs_ungated(raw,builder,channel_names=None,terms_per_frame=None):
    started=time.perf_counter();m=len(raw);labels=np.arange(m)%2
    if m<6:raise ValueError('INSUFFICIENT_SEEDS')
    capture=0.
    try:point,err,info,uu,t,scales,frames=crossfit_pairs(raw,labels,builder,capture_base_scale=True)
    except ValueError as exc:
        if str(exc).startswith('G_COMP_BAD_INPUT'):raise
        status='MOMENT_IDENTITY_VIOLATION' if str(exc).startswith('MOMENT_IDENTITY_VIOLATION') else 'RANK_DEFICIENT'
        return dict(channels={'CF_GMM':dict(status=status,reason=str(exc))},
            analysis_wall_s=time.perf_counter()-started,complete_crossfit_calls=1)
    capture+=t;leaves=[];errors=[]
    for drop in range(m):
        use=[i for i in range(m) if i!=drop]
        try:pt,er,_,_,t,_,_=crossfit_pairs([raw[i] for i in use],labels[use],builder)
        except ValueError as exc:
            if str(exc).startswith('G_COMP_BAD_INPUT'):raise
            return dict(channels={'CF_GMM':dict(status='JACKKNIFE_FAILED',reason=str(exc),
                attempted=drop+1,completed=len(leaves))},analysis_wall_s=time.perf_counter()-started,
                complete_crossfit_calls=drop+2,_gcomp_capture_wall_s=capture)
        capture+=t;leaves.append(pt);errors.append(er)
    leafarr=np.asarray(leaves)
    native=fieller(*point[:,-1],covariance_jackknife(leafarr[:,:,-1]),m-1)
    bound=float(np.mean([u.mean() for u in uu]))
    if abs(point[1,-1])<1e-10*max(bound,1e-300):
        native['status']='NUMERICAL_NOISE_UNCERTIFIED';native['confidence_set']=[]
    native.update(weights=info,attempted=m,completed=m)
    p=point.shape[1]-1
    names=channel_names if channel_names is not None else ['moment_'+str(j) for j in range(p)]
    return dict(channels={'CF_GMM':native},complete_crossfit_calls=m+1,
        analysis_wall_s=time.perf_counter()-started,_gcomp_capture_wall_s=capture,
        _gcomp_payload=dict(point=point,leaves=leafarr,point_error=err,
            leaf_errors=np.asarray(errors),channel_names=names,denominator_scale=scales,
            summation_depth=shape_depth(terms_per_frame,frames,m) if terms_per_frame is not None else None))


def analyze_pairs(raw,builder,*,channel_names=None,terms_per_frame=None):
    return guard(_analyze_pairs_ungated(raw,builder,channel_names,terms_per_frame))

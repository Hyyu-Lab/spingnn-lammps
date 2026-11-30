"""Certified unprojected residual score with the published calibration."""
from decimal import Decimal, localcontext
from fractions import Fraction
import math
import time

import numpy as np

from .quotient import gamma, positive_dot
from .roundoff import resolution, score_squared

# G-COMP calibration: 46 compatible cases x 2048 repetitions.
# Artifact SHA256: d97c27d574cef3111ce5923af12e0f9a42afb26c1e7b354b3ddf7ca03a55f71f
# Environment SHA256: b412c9035f2bb8cb2d66355ae9c792e9f813b30527c2d753127ff37f5151417b
# Python 3.10.20, NumPy 1.26.4, SciPy 1.15.3, Linux x86_64; OMP, OpenBLAS and MKL thread counts all set to one.
CRITICAL_SQUARED = Fraction(
    1666634350267561137942466694084013186181413395690027893088023752784648176209613916939264,
    7070503423376737552233642748592424537479747058818622678169979643402356815308320539025,
)


def _fraction(x):
    x=float(x)
    if not math.isfinite(x):raise ValueError('G_COMP_BAD_INPUT: nonfinite')
    return Fraction(x)


def _up(x):
    """Smallest float not below an exact nonnegative rational."""
    if x < 0:raise ValueError('G_COMP_BAD_INPUT: negative bound')
    try:v=float(x)
    except OverflowError:return math.inf
    if math.isinf(v):return v
    return float(np.nextafter(v,math.inf)) if Fraction(v)<x else v


def _down(x):
    if x<=0:return 0.
    v=float(x)
    return float(np.nextafter(v,0.)) if Fraction(v)>x else v


def _display(x,upper=False):
    try:v=_up(x) if upper else float(x)
    except OverflowError:return None
    return v if math.isfinite(v) else None


def _sqrt_up(x):
    """Outward float display only; the gate uses the exact squared bound."""
    with localcontext() as context:
        context.prec=80
        value=float((Decimal(x.numerator)/Decimal(x.denominator)).sqrt())
    if not math.isfinite(value):return None
    while Fraction(value)**2<x:
        value=float(np.nextafter(value,math.inf))
        if not math.isfinite(value):return None
    return value if math.isfinite(value) else None


def certified_pool(nlist,dlist,errors):
    try:return _certified_pool(nlist,dlist,errors)
    except ValueError as error:
        raise ValueError('G_COMP_BAD_INPUT: pooled arithmetic '+str(error)) from error


def _certified_pool(nlist,dlist,errors):
    """Bound existing pooled_pair, treating primitive input floats as exact.

    A summand traverses at most nmax-1 inner additions, m additions (Python
    sum includes its zero start), and one division: nmax+m roundings.
    The larger count nmax+m+1 is also safe for the zero-start representation.
    positive_dot already includes outward and subnormal allowances.
    """
    if not nlist or len(nlist)!=len(dlist) or len(errors)!=len(nlist):
        raise ValueError('G_COMP_BAD_INPUT: pooling records')
    if any(np.asarray(n).ndim!=2 or len(n)==0 for n in nlist+dlist):
        raise ValueError('G_COMP_BAD_INPUT: empty pooling records')
    p=np.asarray(errors[0][0]).shape[1];m=len(nlist);count=sum(len(n) for n in nlist)
    k=max(len(n) for n in nlist)+m+1
    out=[]
    for column,arrays in enumerate([nlist,dlist]):
        abs_sums=[];err_sums=[]
        for i,values in enumerate(arrays):
            a=np.asarray(values,float)[:,:p];e=np.asarray(errors[i][column],float)
            if a.shape!=e.shape or np.any(e<0) or not np.isfinite(e).all() or not np.isfinite(a).all():
                raise ValueError('G_COMP_BAD_INPUT: pooling bounds')
            ones=np.ones((1,len(a)))
            abs_sums.append(positive_dot(ones,abs(a).T)[0])
            err_sums.append(positive_dot(ones,e.T)[0])
        absolute=positive_dot(np.ones((1,m)),np.asarray(abs_sums).T)[0]
        primitive=positive_dot(np.ones((1,m)),np.asarray(err_sums).T)[0]
        # Rational bound arithmetic avoids rounding the bound itself inward.
        result=[]
        for a,e in zip(absolute,primitive):
            bound=(_fraction(gamma(k))*_fraction(a)+_fraction(e)+
                   k*count*_fraction(np.nextafter(0.,1.)))/count
            value=_up(bound)
            if not math.isfinite(value):raise ValueError('G_COMP_BAD_INPUT: pooling overflow')
            result.append(value)
        out.append(np.asarray(result))
    return np.stack(out)


def residual_score(point,leaves,point_error,leaf_errors,channel_names,denominator_scale=None,summation_depth=None):
    """Exact rational lower residual / upper jackknife SE, squared.

    energy_scale is the stored estimator output N_CF/D_CF, rounded once to the same
    float used by the estimator. Primitive moments and these fitted floats
    are exact inputs to this arithmetic certificate. No true temperature is
    accepted. The fitted parameter is re-estimated in every saved leaf.
    """
    start=time.perf_counter()
    point=np.asarray(point,float);leaves=np.asarray(leaves,float)
    point_error=np.asarray(point_error,float);leaf_errors=np.asarray(leaf_errors,float)
    p=len(channel_names);m=len(leaves)
    if (p<1 or m<2 or point.shape!=(2,p+1) or leaves.shape!=(m,2,p+1) or
            point_error.shape!=(2,p) or leaf_errors.shape!=(m,2,p) or
            len(set(channel_names))!=p or np.any(point_error<0) or np.any(leaf_errors<0) or
            not all(np.isfinite(v).all() for v in [point,leaves,point_error,leaf_errors])):
        raise ValueError('G_COMP_BAD_INPUT: score schema')
    denominator_scale=np.asarray(denominator_scale,float)
    if (denominator_scale.shape!=(p,) or not np.isfinite(denominator_scale).all()
            or np.any(denominator_scale<0)):
        raise ValueError('COMPATIBILITY_UNRESOLVED: invalid full-fit scale')
    den=np.r_[point[1,-1],leaves[:,1,-1]]
    if np.any(den==0):raise ValueError('COMPATIBILITY_UNRESOLVED: zero fitted denominator')
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        energy_scale=np.r_[point[0,-1],leaves[:,0,-1]]/den
    if not np.isfinite(energy_scale).all():raise ValueError('COMPATIBILITY_UNRESOLVED: nonfinite fitted ratio')
    points=np.concatenate([point[None,:,:],leaves])
    bounds=np.concatenate([point_error[None,:,:],leaf_errors])
    reports=[];maximum=Fraction(0);infinite=False
    for j,name in enumerate(channel_names):
        rr=[];ee=[]
        for i in range(m+1):
            t=_fraction(energy_scale[i]);a=_fraction(points[i,0,j]);b=_fraction(points[i,1,j])
            rr.append(a-t*b)
            ee.append(_fraction(bounds[i,0,j])+abs(t)*_fraction(bounds[i,1,j]))
        center=sum(rr[1:])/m;center_error=sum(ee[1:])/m
        variance=Fraction(m-1,m)*sum((abs(r-center)+e+center_error)**2 for r,e in zip(rr[1:],ee[1:]))
        numerator=max(Fraction(0),abs(rr[0])-ee[0])
        scale=max(abs(point[1,j]),denominator_scale[j])
        if summation_depth is None:
            raise ValueError('COMPATIBILITY_UNRESOLVED: missing summation shape')
        tau=resolution(point[0,j],scale,energy_scale[0],summation_depth)
        inf=False
        square=score_squared(numerator,variance,tau)
        infinite |= inf
        maximum=max(maximum,square)
        reports.append(dict(channel=name,residual_observed=_display(rr[0]),
            residual_error_upper=_display(ee[0],True),residual_absolute_lower=_down(numerator) if numerator<=Fraction.from_float(np.finfo(float).max) else None,
            variance_upper=_display(variance,True),SE_upper=_sqrt_up(variance),score_infinite=inf,
            tau=_display(tau,True),floor_active=tau*tau>variance,
            tau_numerator=str(tau.numerator),tau_denominator=str(tau.denominator),
            variance_upper_numerator=str(variance.numerator),variance_upper_denominator=str(variance.denominator),
            score_squared_numerator=str(square.numerator),score_squared_denominator=str(square.denominator)))
    return dict(kind='G_COMP_EXACT_BOUND_SCORE_V13',infinite=infinite,summation_depth=summation_depth,
        score_squared_numerator=str(maximum.numerator),score_squared_denominator=str(maximum.denominator),
        channels_included=list(channel_names),channels_removed=[],channel_reports=reports,
        complete_deletions=m,extra_refits=0,arithmetic_wall_s=time.perf_counter()-start)


def decide(score):
    critical=CRITICAL_SQUARED;calibrated=True;kind='REVIEWED_ARTIFACT_BINDING'
    observed=Fraction(int(score['score_squared_numerator']),int(score['score_squared_denominator']))
    rejected=score['infinite'] or observed>critical
    return dict(status='MOMENT_MODEL_MISFIT' if rejected else 'PASS',calibrated=calibrated,
        admission_allowed=bool(calibrated and not rejected),threshold_kind=kind,
        score_infinite=bool(score['infinite']))


def guard(result):
    """Withdraw primary outputs until a valid complete gate permits them."""
    payload=result.pop('_gcomp_payload',None)
    capture_s=result.pop('_gcomp_capture_wall_s',0.)
    channels=result.get('channels',{});primary=channels.get('CF_GMM',{})
    ci=primary.get('confidence_set',[])
    finite=(primary.get('status')=='IDENTIFIED' and len(ci)==1 and len(ci[0])==2 and
            all(v is not None and math.isfinite(v) for v in ci[0]) and ci[0][0]<=ci[0][1])
    if not finite:
        result['compatibility_gate']=dict(status='UPSTREAM_REFUSAL_PRESERVED',calibrated=False,admission_allowed=False,
            capture_wall_s=capture_s,wall_s=capture_s,extra_refits=0,
            calibration_score_sentinel=dict(infinite=False,score_squared_numerator='0',
                score_squared_denominator='1',reason='UPSTREAM_REFUSAL_NO_ADDITIONAL_WITHDRAWAL'))
        _withdraw(result,primary.get('status','COMPATIBILITY_UNRESOLVED'))
        return result
    start=time.perf_counter()
    try:
        if payload is None:raise ValueError('COMPATIBILITY_UNRESOLVED: missing complete pooled records')
        score=residual_score(**payload)
        decision=decide(score)
    except ValueError as error:
        if str(error).startswith('COMPATIBILITY_UNRESOLVED'):
            score=None;decision=dict(status='COMPATIBILITY_UNRESOLVED',reason=str(error),calibrated=False,admission_allowed=False,
                calibration_score_sentinel=dict(infinite=True,score_squared_numerator='0',
                    score_squared_denominator='1',reason='UNRESOLVED_FINITE_UPSTREAM_WITHDRAWAL'))
        else:raise
    score_s=time.perf_counter()-start
    result['analysis_wall_s']=result.get('analysis_wall_s',0.)+score_s
    result['compatibility_gate']=dict(decision,score=score,wall_s=score_s+capture_s,
        capture_wall_s=capture_s,score_and_decision_wall_s=score_s,
        no_denominator_filter=True,no_spectral_truncation=True,extra_refits=0)
    if not decision['admission_allowed']:
        status=decision['status'] if decision['status']!='PASS' else 'UNVALIDATED_COMPATIBILITY_GATE'
        _withdraw(result,status)
    return result


def _withdraw(result,status):
    channels=result.get('channels',{})
    result['ungated_diagnostics']=dict(channels=channels,kind='NOT_AN_IDENTIFIED_PRIMARY_TEMPERATURE')
    result['channels']={}
    for name in channels:
        result['channels'][name]=dict(status=status if name=='CF_GMM' else 'DIAGNOSTIC_ONLY',
            point=None,temperature_K=None,SE=None,SE_K=None,confidence_set=[],confidence_set_K=[],
            reason='G-COMP primary admission required; native output quarantined')

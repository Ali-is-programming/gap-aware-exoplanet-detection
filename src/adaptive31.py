"""Adaptive v3.1 entry point. Durations in days, t in BTJD."""
from .adaptive3 import profile
from .period_guard import guard

def inspect_period(x,p,t,d):
    fit=profile(x,p,t,d) or {}
    check=guard(x,p,t,fit.get("hours3",24*d)/24,fit.get("edge3",0.))
    if not fit:
        check.update(review=True,reason="insufficient profile | "+check['reason'])
    return {**fit,**check}

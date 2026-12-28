"""Export only the supplied observation and explicitly linked trials."""
from pathlib import Path
from datetime import datetime
from html import escape
import base64,zipfile
import pandas as pd
import numpy as np
from matplotlib.figure import Figure
from .processing import phase,table
from .validation import compare
from .experiments import summarize
from .literature import studies

def figure(path,x,gap,fits):
    fig=Figure(figsize=(10,5.5),layout="constrained")
    a,b=fig.subplots(2)
    a.scatter(x.t,x.y,s=.6,color="#176578",alpha=.72,rasterized=True)
    for r in gap.nlargest(60,"hours").itertuples():
        a.axvspan(r.start_BTJD,r.end_BTJD,color="#e09856",alpha=.27)
    a.set(xlabel="Time (BTJD)",ylabel="Relative flux",title="Observed light curve  /  interruptions shaded")
    if fits:
        f=fits[0]
        h=phase(x.t,f["period_d"],f["epoch_BTJD"])*24
        b.scatter(h,x.y,s=.6,alpha=.49,color="#176578")
        w=f["duration_h"]/2
        b.axvspan(-w,w,color="#e09856",alpha=.23)
        b.set(xlabel="Hours from fitted midpoint",ylabel="Relative flux",
              title=f"Folded on {f['method']}  /  {f['period_d']:.7f} days")
    else:
        b.plot(x.t,x.e*1e6,".",color="#176578",ms=1)
        b.set(xlabel="Time (BTJD)",ylabel="Uncertainty (ppm)",title="Pipeline errors")
    for axis in (a,b):
        axis.spines[["top","right"]].set_visible(False)
        axis.grid(alpha=.13)
    fig.savefig(path,dpi=165)

def review(meta,audit,stats,minutes,analysis,refs,trials):
    lines=[]
    def add(title,body):
        lines.append((title,body))
    add("Observation",f"{meta['archive']} / {meta['pipeline']} / {meta['cadence_s']:g} s. Retrieved {meta['retrieved_utc']}. "
        f"Retained range {audit['first_BTJD']:.5f} to {audit['last_BTJD']:.5f} BTJD. "
        f"File {meta['product']}")
    add("Measurements",f"{audit['flux']} with median {audit['median']:.4f} {meta['flux_unit']}. "
        f"Kept {audit['kept']:,} of {audit['raw']:,} rows. Removed {audit['invalid']} invalid, "
        f"{audit['flagged_removed']} flagged and {audit['duplicates']} duplicate rows. "
        f"Quality-zero filter {audit['strict_quality']}. Flux and errors divided by retained median. "
        f"Search bins {minutes} min (0 means native), inverse variance weights. No interpolation.")
    add("Observation window",f"{stats['coverage']:.2%} estimated coverage inside the retained span. "
        f"{stats['gaps']} gaps above 1.5 cadences, {stats['hours_lost']:.2f} missing hours, "
        f"{stats['long_count']} lasting at least {stats['long_hours']:g} h. No extrapolation beyond endpoints.")
    fits=analysis.get("fits",[])
    add("Search",f"Period range {analysis['low']} to {analysis['high']} days. Automatic signals only." if analysis else "No search requested.")
    for method in dict.fromkeys(["BLS","Segment","TLS"]+analysis.get("methods",[])+[q["method"] for q in fits]):
        f=next((f for f in fits if f["method"]==method),None)
        if not f:
            add(method,analysis.get("errors",{}).get(method,"Not run."))
            continue
        se=f["depth_se_ppm"]
        uncertainty=f"Conditional depth SE {se:.1f} ppm." if np.isfinite(se) else f"Package period width {f['period_width_d']:.6g} d."
        add(method,f"{f['period_d']:.8f} d, epoch {f['epoch_BTJD']:.6f} BTJD, depth {f['depth_ppm']:.1f} ppm, "
            f"duration {f['duration_h']:.3f} h, S/N {f['snr']:.2f}. {uncertainty} "
            f"{f['sampled_events']} sampled and {f['hidden_events']} hidden predicted events.")
        if "effective_events" in f:
            add(method+" diagnostics",f"Effective events {f['effective_events']:.2f} of {f['informative_events']} informative events. "
                f"Largest information share {f['max_event_share']:.1%}. Lag correlation {f['rho']:.3f}. "
                f"Lowest depth after dropping one event {f['min_leave_one_depth_ppm']:.1f} ppm. Fixed-template diagnostics only.")
    if refs.empty:
        add("Published parameters","No catalog records attached.")
    for r in refs.itertuples():
        add(str(r.object)+" / "+str(r.status),f"{r.period_d:.9g} d (+{r.period_plus_d:g}, {r.period_minus_d:g}), "
            f"{r.depth_ppm:g} ppm (+{r.depth_plus_ppm:g}, {r.depth_minus_ppm:g}). {r.reference}. " +
            " ".join(f"{f['method']} minus catalog = {f['period_d']-r.period_d:+.6g} d, {f['depth_ppm']-r.depth_ppm:+.1f} ppm." for f in fits))
    if trials is not None:
        first=trials.iloc[0]
        add("Synthetic injections",f"{first.role} sample, seed {first.seed}. {first.trials} paired trials. "
            f"Nominal {first.period:g} d, {first.depth:g} ppm, {first.duration:g} h. Parameter variation {first.vary}. "
            f"Gap {first.gap:g} h ({first.location}), random loss {first.missing:.0%}, extra noise {first.noise:g} ppm. "
            f"S/N threshold {first.cutoff:g}. Known period mask {first.mask_period:.8g} d (0 means off), width {first.mask_hours:g} h at {first.mask_epoch:.6f} BTJD.")
        for r in summarize(trials).itertuples():
            add(r.method+" trials",f"Recovered {r.TP}/{r.valid_injections}. Completeness {r.completeness:.1%} "
                f"(95% {r.low95:.1%} to {r.high95:.1%}). Control alerts {r.FP_control}/{r.FP_control+r.TN}. "
                f"FPR {r.FPR:.1%}, FDR {r.FDR:.1%}. Failed runs {r.failed_runs}." +
                (f" Median absolute errors across all fitted injections were {r.median_period_error:.5g} d, {r.median_depth_error:.1f} ppm and {r.median_duration_error:.2f} h." if r.valid_injections else ""))
        add("Trial interpretation","Recovery requires two sampled events, period within 1% and epoch within half a duration. "
            "Control alerts can include residual real signals. FDR includes wrong injection alerts. Wilson intervals are approximate. "
            "S/N definitions differ. Compare completeness at matched background alert rates before ranking methods.")
        ctr=trials[(trials.kind=="control") & (trials.error.fillna("")=="")]
        if len(ctr) and first.mask_period>0:
            close=(abs(ctr.period_d/first.mask_period-1)<.01).sum()
            add("Background check",f"{close} of {len(ctr)} valid control fits peak within 1% of the masked period, including peaks below threshold. "
                "Masking selected transits leaves other variations in place. These controls do not establish a planet-free baseline.")
    else:
        add("Synthetic injections","No injections attached.")
    add("Limits","Box depths average part of a shaped transit. TLS uses default stellar assumptions. Segment fits an offset per observing segment at shortlisted BLS peaks. "
        "Errors condition on simplified models. Aliases, correlated noise, binaries and activity can mimic a planet. Catalog proximity alone cannot confirm a detection.")
    return [(a,b.replace("nan","unavailable") if "nan" in b and "unavailable" not in b else b) for a,b in lines]

def export(meta,audit,x,bx,minutes,gap,stats,analysis,refs,trials=None,folder=None):
    if folder is None:
        raise ValueError("Select a session folder.")
    from tempfile import mkdtemp
    folder=Path(mkdtemp(dir=folder))
    folder.mkdir(exist_ok=True,parents=True)
    title=f"TIC {meta['tic']}  /  Sector {meta['sector']}"
    fits=analysis.get("fits",[])
    data={"metadata":pd.DataFrame([{**meta,**audit,**stats,"bin_minutes":minutes}]),
          "normalized":table(x),"search_input":table(bx),"gaps":gap,"candidates":pd.DataFrame(fits),
          "catalog":refs,"comparison":compare(fits,refs),"literature":studies()}
    if trials is not None:
        data.update(trials=trials,summary=summarize(trials))
    for name,df in data.items():
        if len(df.columns):
            df.to_csv(folder/(name+".csv"),index=False)
    fig=folder/"light-curve.png"
    figure(fig,x,gap,fits)
    sections=review(meta,audit,stats,minutes,analysis,refs,trials)
    sources=[("Original MAST product",meta["url"]),("NASA Exoplanet Archive TAP","https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html")]
    sources+=[(r.reference,r.url) for r in refs.itertuples()]
    sources+=[(f"{r.authors} ({r.year}) · {r.title}",r.url) for r in studies().itertuples()]
    md=f"# {title}\n\n![Observed TESS photometry](light-curve.png)\n"
    html=f"""<!doctype html><html lang="en"><meta charset="UTF-8"><title>{title}</title>
    <style>body{{font:17px/1.6 system-ui;color:#19344b;margin:4% auto;max-width:920px;padding:0 4%;overflow-wrap:anywhere}}
    h2,a{{color:#086d70}}h2{{font-size:1.12em;margin-bottom:0}}p{{margin-top:.2em}}img{{width:100%}}
    td,th{{border-bottom:1px solid #ccd;padding:6px}}table{{font-size:14px}}section{{overflow:auto}}
    </style><small>GAP-AWARE EXOPLANET DETECTION &nbsp; / &nbsp; OBSERVED PHOTOMETRY</small>
    <h1>{title}</h1><img alt="Observed TESS photometry" src="data:image/png;base64,{base64.b64encode(fig.read_bytes()).decode()}">"""
    for heading,body in sections:
        md+=f"\n## {heading}\n\n{body}\n"
        html+=f"<h2>{escape(heading)}</h2><p>{escape(body)}</p>"
    if trials is not None:
        html+="<h2>Synthetic recovery statistics</h2><section>"+data["summary"].T.to_html(border=0,na_rep="—")+"</section>"
    md+="\n## References\n"
    html+="<h2>References</h2>"
    for name,url in sources:
        md+=f"\n- [{name}]({url})"
        html+=f'<p><a href="{escape(url)}">{escape(name)}</a></p>'
    (folder/"report.md").write_text(md,encoding="utf8")
    (folder/"report.html").write_text(html+"</html>",encoding="utf8")
    from .print_report import pdf
    pdf(folder,title,sections,sources)
    with zipfile.ZipFile(folder/"bundle.zip","w",zipfile.ZIP_DEFLATED) as z:
        for file in folder.iterdir():
            if file.suffix!=".zip":
                z.write(file,file.name)
        z.write("MODEL.md")
        if Path("LOCAL_MODEL.md").exists():
            z.write("LOCAL_MODEL.md")
    return folder

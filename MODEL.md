# What does a gap change?

A star crossing behind a planet looks slightly fainter. A telescope counts light collected in detector pixels. Aperture photometry sums the star's pixels and estimates the background. Flux is the measured light per unit time. A light curve plots that flux against time. TESS measures many stars repeatedly in sky regions called sectors. Noise includes random counting errors and correlated variations, for example starspots, spacecraft motion and scattered light.

## Established equations

For a small dark planet fully in front of a uniformly bright, isolated star, the blocked fraction is approximately the ratio of disk areas.

$$\delta \simeq (R_p/R_s)^2$$

Here $\delta$ is fractional depth and $R_p,R_s$ are planet and stellar radii. One percent depth suggests a radius ratio near 0.1. Blending, variation in brightness toward the limb and grazing geometry change the relation. Parts per million (ppm) measure a fraction multiplied by one million.

$$f_i=F_i/\mathrm{median}(F),\qquad \sigma_i=\sigma_{F,i}/\mathrm{median}(F)$$

$F_i$ and $\sigma_{F,i}$ are retained flux and its pipeline error at sample $i$. The dimensionless flux $f_i$ is approximately one out of transit. We treat the median as fixed. A bin averages observed samples with inverse variance weights, propagating independent errors. Empty bins stay empty.

$$y_i=M(t_i;\theta)+g(t_i)+\epsilon_i,\quad\theta=(P,T_0,d,\tau)$$

$y_i$ is measured relative flux at time $t_i$. The ideal model $M$ repeats with orbital period $P$, reference midpoint $T_0$, depth $d$ and duration $\tau$. The extra variation $g$ may be stellar or instrumental. Random error is $\epsilon_i$. Folding subtracts the nearest predicted midpoint to overlay events from different cycles. A search tries many periods and ranks how consistently the dips line up.

$$r_i=y_i-\mu_i,\quad \chi^2=\sum_{i:m_i=1}(r_i/\sigma_i)^2$$

The residual $r_i$ is the difference from the full prediction $\mu_i=M_i+g_i$. Smaller weighted squared residuals indicate closer agreement on the same observations. The mask $m_i$ is one for retained measurements and zero elsewhere. An absent measurement contributes no evidence. For independent Gaussian errors with variance $v_i=\sigma_i^2$ and a fixed observation window,

$$\log L=-\tfrac12\sum_{i:m_i=1}\left[r_i^2/v_i+\log(2\pi v_i)\right].$$

$L$ is the probability density of observed data given the model. At fixed variances maximizing it minimizes $\chi^2$. Multiplying by a mask adds nothing to a search that already uses only observed times. If censoring depends on flux, conditioning on availability may bias the result.

## Experimental comparison using standard weighted regression

1. BLS searches a two-level box $M_i=1-dh_i$. The indicator $h_i$ is one inside the predicted transit and zero outside. TLS instead fits shaped transits including ingress, egress and limb darkening. TLS uses default stellar assumptions and its own grid. It can be slower, and neither method can see a fully unobserved event.
2. Retain the 24 highest BLS local maxima, or all if fewer. For each fixed box split observations after an interruption longer than one hour beyond one nominal cadence. Model $\mu_i=b_{s(i)}-d h_i$. The unknown constant $b_s$ allows an instrumental or background offset in segment $s$. The null uses the same intercepts and $d=0$. The one-hour rule and shortlist are design choices, not physical laws.
3. Set weights $w_i=1/v_i$. A bar means the weighted mean within the segment, $\bar z_s=\sum_{i\in s} w_i z_i/\sum_{i\in s} w_i$. Setting the derivative of $\chi^2$ in each intercept to zero gives $b_s=\bar y_s+d\bar h_s$. Thus subtracting segment means removes those unknowns.
4. Write $a_i=h_i-\bar h_{s(i)}$ and $c_i=y_i-\bar y_{s(i)}$. Minimize $\sum_i w_i(c_i+d a_i)^2$ by differentiating in $d$ and constraining a dip to be nonnegative.

$$I=\sum_i w_i a_i^2,\quad \hat d=\max(0,-\sum_i w_i a_i c_i/I),\quad \mathrm{SE}_{\mathrm{fixed}}=I^{-1/2}$$

$I$ is information about depth at a fixed template. A segment entirely in transit or entirely outside has zero contrast and contributes nothing. Skip templates with no information. The standard error describes an unconstrained interior estimate given the box and independent errors.

5. Rank using the reduction in weighted residual sum $\Delta\chi^2=I\hat d^2$. Its square root is the reported signal-to-noise ratio for Segment. This is a profile likelihood comparison with a fixed set of nuisance intercepts. It is not a global false-alarm probability. BLS uses Astropy depth S/N and TLS uses package S/N. A shared numerical threshold may give different false-alert rates. Calibrate each on independent control data before claiming better sensitivity.

## What to test

When only one segment exists this depth estimate reduces to the weighted out-of-transit mean minus the in-transit mean at the same template. Long gaps can hide a whole event. An observation window can favor a multiple or fraction of the true period, called an alias. A longer time baseline can improve period precision even with missing samples. The number and timing of visible events matter. Fewer in-transit points tend to reduce information. Purely random missingness need not systematically change the mean depth. Missing just the deepest part of a shaped transit can bias a box depth downward.

A segment intercept cannot capture trends within a segment. Extra intercepts discard information. No re-ranking can restore a peak outside the shortlist. White-noise errors may be too small. The model is an application of known weighted regression, not an original statistical law. Compare with a single baseline at matched control rates on multiple unseen stars, stratify by the fraction of each event observed, and repeat with a grid of gap widths. Hold period, phase and noise fixed when isolating one change. Use an independent validation set for threshold selection and reserve the last set for one final test.

## Experiment definitions

Control and injection have identical time masks and noise. The injected trapezoid has flat bottom depth $d$ and total duration $\tau$, with 15% of the duration on each ramp. These are samples on the processed time grid. A trial alerts above the specified S/N threshold (inclusive) with at least two sampled predicted events. Recovery requires period error within 1% and an estimated transit center within half an injected duration of the true reference epoch, modulo the fitted period. Harmonics are misses.

Completeness is matched alerts divided by valid injected runs. Control FPR is $FP/(FP+TN)$, where $FP$ counts control alerts and $TN$ counts silent controls. FDR is false alerts divided by all alerts. For this paired mixture, false alerts include control alerts and unmatched injection alerts. $TP$ counts matched injections. Absolute errors use all valid injected fits, even wrong periods. Wilson 95% intervals describe finite trial counts under an independent binomial approximation. Reusing the same star limits that interpretation. Software failures are reported separately and excluded from denominators. Control alerts can include real variability or unmasked planets. They are a background alert proxy, not a sky-wide false-positive probability.

## Native-cadence injections in Research results

The independent study uses a geometric transit before time averaging. The interactive practice experiment above uses a trapezoid. Both keep the original timings. For the study, assume a uniformly bright star of radius one, a dark planet of radius ratio $k=\sqrt{d}$ and a straight track with constant projected speed $v$. Depth $d$ is the dimensionless fully covered fractional loss. The impact parameter $b$ is the closest distance between disk centers in stellar radii. With the total duration $\tau$ in days and time $u$ relative to the nearest transit center,

$$v=2\sqrt{(1+k)^2-b^2}/\tau,\qquad z=\sqrt{b^2+(vu)^2}.$$

The projected center separation $z$ determines the lost flux fraction $D$. It is zero at $z\ge 1+k$ and $k^2$ at $z\le 1-k$. When the disks partially overlap, the cosine rule gives the half-angles $\alpha$ and $\beta$ in radians at the star and planet centers.

$$\alpha=\arccos((z^2+1-k^2)/(2z)),\quad \beta=\arccos((z^2+k^2-1)/(2zk)).$$

Adding the two circular sectors and subtracting the central triangle pair gives the overlap, divided by the stellar area.

$$D=(\alpha+k^2\beta-z\sin\alpha)/\pi.$$

For a sample centered at $t_i$ with exposure length $s$, average $D$ at offsets $-s/3,0,s/3$ from the center. This midpoint approximation gives $\bar D_i$. Multiply observed relative flux by $1-\bar D_i$ and add the same simulated noise as for the control. Uncertainties combine quoted errors and the extra noise in quadrature, ignoring the tiny fractional change in noise caused by the injection. This approximation omits limb darkening, orbital curvature, blending and the effect of upstream processing. The geometry is standard. See Mandel and Agol in Literature.

For uncertainty evaluation, use the absolute period errors of successful calibration recoveries to set a descriptive band around each fitted period. The study then counts how often the injected period falls inside that band on new stars. The empirical band does not consistently attain its nominal coverage. See Research results for the counts.


# Phase 13 · Local generalized least squares

**Question.** Can we tell how much a partially observed dip contributes once we allow for a sloping baseline and correlated measurements? Can this improve recovery without increasing control alerts?

The previous Segment detector changed the brightness intercept after a long interruption. On the earlier corrected calibration data it chose the same period as ordinary BLS for all 24 injections. Its median absolute depth change was only 0.22 ppm. A flat intercept cannot describe a local slope. Also, ranking a shortlist cannot find a period missing from that shortlist.

## 1. Find plausible periods

Use the original normalized and binned observations $(t_i,y_i,\sigma_i)$, where $t_i$ is time in days, $y_i$ is flux and $\sigma_i$ is the propagated error. Split the series when the spacing exceeds one nominal cadence plus one hour. Compute a centered 12-hour median separately within each segment. Subtract this trend and add one. Use BLS on these residuals to propose up to 24 local maxima. No new timestamps are created.

Median BLS stops here. This makes it possible to measure what the trend removal alone accomplishes. All later fits return to the original normalized observations before median subtraction. Median estimates can absorb part of a transit or distort its edges. Proposal duration, phase and period remain fixed at their BLS values.

## 2. Define an event and its neighborhood

Let $P$ denote period, $T_0$ the reference midpoint and $\tau$ the candidate duration. The closest predicted orbit is $j$ and $u_i=(t_i-T_0-jP)/\tau$ is time measured in transit durations. Retain samples within the smaller of $2.5\tau$ and $0.45P$ on either side of each event. Split that neighborhood again at each long gap. Thus each contiguous fragment $s$ has an independent intercept $a_s$ and slope $b_s$.

$$y_i-1=a_s+b_s u_i-d h_i+\epsilon_i.$$

The positive depth $d$ is shared across events. For nominal bin length $\Delta$, use an approximate exposure-averaged box

$$h_i=\operatorname{clip}\!\left(\frac{\tau/2+\Delta/2-|u_i|\tau}{\Delta},0,1\right).$$

Clip keeps the result between 0 and 1. A central sample has $h_i=1$ and an outside sample has $h_i=0$. The approximation treats bins as full exposures even when a bin is only partly populated. The experiment injects a separate disk-overlap signal at native cadence.

## 3. Represent correlated errors

Compute standardized median residuals by dividing the residual by $\sigma_i$. Center on their median, estimate a robust scale $s_0$ as 1.4826 times their median absolute deviation with a floor of 1, divide by that scale and clip at ±3. Use the normalized dot product of consecutive values within 30% of one cadence as the correlation estimate $\rho$, clipped to [0, 0.85]. Fewer than 20 eligible pairs or a zero denominator sets it to zero. These are fixed design choices. They are not physical constants.

For two samples in a single fragment assume

$$C_{ik}=s_0^2\sigma_i\sigma_k\rho^{|t_i-t_k|/\Delta}.$$

$C$ is the covariance of the errors. For $\rho=0$ retain the diagonal alone. Treat event windows and split fragments as independent. Unlike a fixed correlation by row number, this decays with elapsed time. Apply the same transform to the data, both trend columns and the transit template. First divide each input by $s_0\sigma_i$ to get $v_i$. Keep the first value of a fragment. For later samples set

$$r_i=\rho^{(t_i-t_{i-1})/\Delta},\qquad v_i^\ast=\frac{v_i-r_i v_{i-1}}{\sqrt{1-r_i^2}}.$$

The adjacent correlation is $r_i$. This innovation subtracts the predicted part and scales the remainder to unit variance under the working model. This is a plug-in approximation. It omits negative correlations, separate white and red components and uncertainty in the estimated covariance.

## 4. Eliminate the local trend and fit depth

Within each fragment, project the transformed data and template off the transformed intercept and slope. Denote the residuals by $c_i$ and $q_i$ respectively. This is equivalent to fitting the trend jointly with depth. Minimize $\sum_i(c_i+d q_i)^2$. Collect per-orbit information $I_j$ and numerator $N_j$.

$$I_j=\sum_{i\in j} q_i^2,\qquad N_j=-\sum_{i\in j}q_i c_i,\qquad I=\sum_j I_j.$$

Differentiating the objective and constraining the fit to a dip gives

$$\hat d=\max(0,\sum_j N_j/I),\qquad \mathrm{SE}_{\rm fixed}=I^{-1/2},\qquad Z=\hat d\sqrt I.$$

Exclude fragments with fewer than three points or without both positive and zero template values. Require positive information in at least two orbits. A fully hidden event contributes zero. Rank by $Z^2$, a within-template improvement in weighted residual sum. Local windows change across candidates. This score is not a likelihood ratio between different observed subsets or a planet probability. The conditional standard error excludes period search, template mismatch and covariance estimation.

## 5. Inspect event influence

Define $p_j=I_j/I$. Each bar in Transit detection shows the percentage of depth information from one orbit. The effective event count $1/\sum_j p_j^2$ equals the actual count for equal contributions. A small effective count warns that a few events dominate. Dropping event $j$ changes the unconstrained depth to $(\sum_k N_k-N_j)/(I-I_j)$ with the other parameters held fixed. The reported orbit leverage is the weighted standard deviation of orbit indices using $p_j$. It describes the spread of observed cycles and is not a period uncertainty.

## 6. Separate loss from missing time and loss from fitting extra parameters

For a single fixed event, consider the independent-noise linear approximation. With weights $w_i=1/\sigma_i^2$, each fragment contributes

$$I_s=\min_{a,b}\sum_{i\in s} w_i(h_i-a-bu_i)^2.$$

Removing rows cannot increase this minimum because all terms are nonnegative. Allowing separate lines on each side of a gap cannot increase it either because the previous common line remains an allowed choice. Therefore $I_0\ge I_m\ge I_s$ when $I_0$ is information before the extra mask, $I_m$ is after masking with a shared line, and $I_s$ is after allowing separate lines, summed over fragments. Divide $I_0-I_m$ and $I_m-I_s$ by $I_0$ to measure the two costs. The second cost trades precision for possible protection against a baseline discontinuity. This inequality assumes fixed times for retained samples, template, weights and window. It need not hold if noise is re-estimated, bins change or the period is searched again.

The diagnostic in phase13_information.py uses original two-minute sampling, fixed injected ephemerides, a box template and known augmented error bars. It measures one affected event at a time, not total search power. It was added after the first search results and does not modify the detector.

## Prior work and scope

These are applications of standard regression, filtering and first-order exponential covariance. Local continuum fitting appears in [Kruse et al.](https://doi.org/10.3847/1538-4365/ab346b), autoregressive searches in [Caceres et al.](https://doi.org/10.3847/1538-3881/ab26b8), efficient irregular covariance modeling in [Foreman-Mackey et al.](https://doi.org/10.3847/1538-3881/aa9332), correlated-noise transit searches in [Garcia et al.](https://doi.org/10.3847/1538-3881/ad3cd6) and checks for near-gap and dominant events in [Kunimoto et al.](https://doi.org/10.3847/1538-3881/ae070a). The student contribution is the explicit comparison of window placement, information loss and detection on matched real backgrounds. No new statistical law or priority is claimed.

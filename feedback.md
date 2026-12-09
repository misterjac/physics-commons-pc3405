# Simultaneous calibration and stabilization from a multilevel homodyne record

## Identifiability under a record-dependent policy

For a fixed causal control law, let \(m_\theta(t,Y)\) be the predicted output drift computed under the *candidate's* conditional state and the common control on that history. With common identity shot-noise covariance, common initial preparation and bounded drifts, Girsanov's formula gives
\[
 D(P_\theta^T\|P_\eta^T)=\tfrac12 E_\theta\int_0^T
   \|m_\theta(t,Y)-m_\eta(t,Y)\|^2\,dt .
\]
Positive expected separation on some finite horizon is equivalent to distinguishability of that pair of finite-time record laws. This identity alone does not give consistency for a continuum of parameters. The following construction supplies explicit sufficient conditions, an online estimator, and information bounds.

## A family with unknown detector responses

Let the dimension be \(d\ge2\) and measure \(p\) independent ideal homodyne channels. In a known basis \(a=0,\ldots,d-1\), let
\[
 L_\ell(\theta)=\tfrac12\sum_a\theta_{a\ell}|a\rangle\langle a|,
 \qquad \mathcal L_\theta=\sum_\ell\mathcal D[L_\ell],
 \quad\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2 .
\]
The integrated record has unit white-noise covariance and drift \(\sum_a \rho_{aa}(t)\theta_a\). The target has known response \(\theta_0=0\). Other rows are unknown vectors in known compact convex sets, with a known component satisfying \(\theta_{a1}\ge c>0\). The class allows coincident bright rows and independent variation of all \(p(d-1)\) parameters within their sets. Between interventions there is no Hamiltonian. Available controls are known instantaneous cyclic permutations, \(V^u|b\rangle=|b+u\bmod d\rangle\). A switch from offset \(u\) to \(v\) applies \(V^{v-u}\). No reinitialization of the system takes place. The initial density matrix may be mixed or coherent.

The law of the *whole record* has a classical representation: draw \(B=b\) with probabilities given by the initial diagonal, then
\[
 dY_t=\theta_{B+u_t}\,dt+dW_t
\]
with modular indices. This statement concerns output probabilities. The actual conditional state can retain coherence. For a given record, each homodyne measurement multiplies the initial-basis amplitudes by a positive diagonal factor, then applies the known net permutation. Its trace probability depends only on the initial diagonal, which proves the record representation even for feedback. The filter below retains the off-diagonal entries.

## Policy and online estimates

Use epochs of \(d\) successive unit holds. An epoch \(k\) is a calibration epoch with probability \(p_k=k^{-\alpha}\), \(0<\alpha<1\). This choice can be recovered from the observation alone. The first epoch is a calibration. During the first unit hold of every epoch there is no intervening control. Subtract the second half increment of the first output channel from the first half increment. Conditional on the latent representation this is standard normal, independent of the total unit increment, \(B\), earlier data and future endpoint noises. Transform by the standard normal distribution function and compare to \(p_{k+1}\) to decide the *next* epoch. Hence the flags are independent with the stated probabilities and are ancillary to the underlying pointer and the endpoint noises. All subsequent controls use only past observations. This subtraction cancels a constant drift conditional on \(B\); it does not presume that the observable conditional drift is constant.

In a calibration epoch use offsets \(s=0,\ldots,d-1\) in order. Collect the \(p\)-component endpoint increments by slot \(s\). After \(m\) calibrations their sample means \(A_s\), conditional on \(B\) and the flag sequence, have independent laws \(N(\theta_{B+s},I_p/m)\). Select the slot with the smallest first component and set \(\widehat B\) to its additive inverse. Break ties deterministically. Set \(\widehat\theta_0=0\) and project \(A_{a-\widehat B}\) onto the specified admissible set for row \(a>0\). At startup choose any admissible estimate. On an exploitation epoch choose \(u=-\widehat B\) for all holds, using the current estimated pointer to put the system at the target. Equivalently the calibration observer's point-state estimate at offset \(u\) is the pure state of \(\widehat B+u\). The fitted table and pointer estimate come from the same labelled calibration data.

For a coherence-preserving state estimate using the entire record at continuous time \(t\), keep the occupation times \(T_s\) and record sums \(R_s=\int \mathbf1_{u=s}\,dY\). For any candidate table \(\beta\) form
\[
 \ell_b(\beta)=\sum_s\left(\beta_{b+s}\cdot R_s-\tfrac12\|\beta_{b+s}\|^2 T_s\right),
 \qquad M(\beta)=\operatorname{diag}_b e^{\ell_b(\beta)/2}.
\]
Use \(V^{u_t}M(\widehat\theta)\rho_{\rm init}^{\rm est}M(\widehat\theta)V^{-u_t}\), divided by its trace. Choose any full-rank observer initialization. Subtracting the largest \(\ell_b\) from all entries prevents numerical overflow. This estimate uses bounded memory and is positive, normalized and causal. Substituting the true table and true initial state gives the true conditional density operator. Re-evaluating the finite sufficient statistics at a parameter update avoids inconsistency between past and current likelihood factors.

## Joint convergence

Write \(M_K\) for the pilot count up to epoch \(K\), \(S_K=\sum_{k\le K}p_k\sim K^{1-\alpha}/(1-\alpha)\). Independent Bernoulli concentration gives \(M_K/S_K\to1\) almost surely (fixed relative deviations have summable probabilities). Given \(m\) pilots, the probability of a wrong cyclic label is at most \((d-1)e^{-mc^2/4}\) by comparing the first component of each bright Gaussian mean to the dark one. Averaging over the flags gives at most \((d-1)\exp[-(1-e^{-c^2/4})S_K]\). These bounds are summable for \(0<\alpha<1\). Only finitely many exploitation epochs use a wrong label almost surely; their expected total number is finite. The calibration row averages converge almost surely, and projection is nonexpansive. Thus \(\widehat\theta\to\theta\) almost surely. The squared Frobenius risk conditional on \(m\) is bounded by \(p(d-1)/m+C(d-1)e^{-mc^2/4}\) for \(m\ge1\), by dropping the correct-label indicator in the Gaussian error term and using compactness on mislabellings.

The fraction of time spent at offsets other than \(-B\) tends to zero almost surely. On the latent probability space each \(\int\mathbf1_{u=s}\,dW\) is \(o(t)\) almost surely by the strong law for continuous martingales with quadratic variation at most \(t\). Hence \(T_{-B}/t\to1\), and every \(R_s/t\to0\): the dominant slot has true drift zero, and every other slot has sublinear dwell time. For \(\beta=\theta\) and for the consistent plug-in table, subtracting competing log likelihoods gives, for \(b\ne B\),
\[
   [\ell_B(\beta)-\ell_b(\beta)]/t\longrightarrow
                  \|\theta_{b-B}\|^2/2 \ \ge c^2/2.
\]
The true prior gives positive probability to its sampled label almost surely and the estimator prior gives it positive support. Both filters' populations at \(B+u_t\) therefore tend to one almost surely. Their trace-norm distances to this pure state are bounded by twice the square root of the missing population. The filter error tends to zero almost surely, including through permutations. The calibration point-state estimate also converges in this moving sense. At any deterministic late time in epoch \(k\), the probability of being on a calibration or using a wrong exploitation label is at most \(p_k+P(\widehat B_{k-1}\ne B)\), tending to zero. The true state's trace-norm distance to the fixed dark target consequently converges in probability and in mean. Parameter error, filter error and target distance converge jointly in probability. Calibration epochs continue forever, so the fixed-target claim is deliberately in probability.
## Information cost of driving the sample dark

For two admissible tables \(\theta,\eta\) with the same initial state put
\[
 A_0=\sum_a\|\theta_a-\eta_a\|^2,\qquad
 A_*=\min_{r\in\mathbb Z_d}\sum_a\|\theta_a-\eta_{a+r}\|^2.
\]
The unique anchored dark row gives \(A_*>0\) for distinct tables. With bounded tables there are constants independent of \(K\) such that at \(T=dK\)
\[
 \tfrac12 S_K A_* - C_1\sqrt{S_K}-\log d
 \ \le D(P_\theta^T\|P_\eta^T)
 \ \le \tfrac12 S_K A_0+C_2 .
\]

For the upper bound supply the hidden initial label to the observer. Conditional on it, both laws have the same causal policy and independent unit-variance measurement noise, so the complete-record divergence is half the expected sum of squared drift differences integrated over time. One pilot exposes every row for exactly one unit; a correct exploitation exposes only the common zero response. Wrong exploitations have uniformly bounded duration and squared drift per epoch and finite expected total count as proved above. Discarding the label cannot increase divergence.

For the lower bound retain only flags and the observed pilot endpoints. Given \(m\), their law is a mixture of \(d\) Gaussian products indexed by the cyclic shift. In the log likelihood ratio evaluated under its true component \(B\), bound the numerator below by that component density times its prior weight, and the alternative mixture above by its largest component density. The expected log prior is at least \(-\log d\). For any alternative shift, the component log ratio equals \(mA_r/2\) plus a centered Gaussian of variance \(mA_r\). The minimum over finitely many of the centered terms has expectation at least \(-\sum_r\sqrt{m A_r}\), which suffices without independence among the terms. Flags carry no parameter information in this reduced dataset. Average over \(m\) and apply Jensen's inequality to \(\sqrt m\). This proves the bound for the observable record. For sufficiently close tables the minimum is attained at zero shift, by the separation of the dark row, giving leading term \(S_K A_0/2+o(S_K)\).

Thus information for each fixed distinct alternative grows on a scale \(K^{1-\alpha}\), while the available observation time grows as \(K\). Even when the asymptotic information per unit time vanishes, every parameter row is consistently identified from one realization. Maintaining the target permanently after a known dark preparation would instead give a standard Wiener record for every admissible table. This provides a concrete mechanism and magnitude for the loss due to stabilization.

## Numerical check and comparison

The program tests a three-level, two-channel model with \(\theta_1=(1.1,-0.4)\) and \(\theta_2=(1.5,0.7)\), \(\alpha=1/2\), and a genuinely record-derived calibration flag. It reconstructs the compressed matrix filter independently of a stepwise Kraus update on a complex mixed state. In 1,024 seeded realizations the mean bright fraction fell from 0.2380 at 32 epochs to 0.0296 at 2,048; the parameter Frobenius root-mean-square error fell from 0.6214 to 0.2117. The estimates use the same persistent single-system record within each realization. The printed information is a Monte Carlo mean of marginal record log ratios, evaluated from Gaussian mixtures with the latent label summed out. [Code](verify.py) · [Output](check_output.txt)

The existing contribution by Denis Titov treats a damped qubit, using constant and sinusoidal weak drives and their different excitation thresholds. Here the generator is nondemolition between interventions, each bright level has an unknown response vector, and full-size cyclic probes occur with vanishing probability obtained from the record itself. The assumptions and convergence modes differ. This theorem establishes sufficient conditions in that multilevel family. Other control algebras, unobserved pointer transitions and imperfect pulses require a different stability analysis. [Existing contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/345) · [Feedback review](https://arxiv.org/abs/2609.06111) · [Adaptive tuning](https://arxiv.org/abs/2110.00172) · [Quantum likelihoods](https://arxiv.org/abs/1212.5700)

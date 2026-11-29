# Experimental signatures of the dynamical Lamb effect in a trapped ion and superconducting circuits

## Abstract

In the single-mode dynamical Lamb effect (DLE), modulation of the atom–cavity coupling supplies the energy to excite the atom and create a photon in the same transition. We test this prediction in a trapped-ion simulation of an oscillating detector and compare the result with measurements in superconducting circuits. In the ion, the spin excitation probability reaches 91.6% at 0.211 ms. Absorption of residual phonons and those supplied by calibrated idle heating permits at most 5.4%. A separate sideband scan supports coherence between the joint ground state and the spin–phonon pair. The 300 kHz modulation predicts a pair coupling $G/(2\pi)=1.071$ kHz and a population oscillation at 2.142 kHz. Allowing the detuning to vary between shots, a fit to 30 phonon readings gives $G/(2\pi)=1.008$ kHz, 5.9% below nominal. The model predicts seven spin readings withheld from the fit with a root-mean-square error of 0.046 in excitation probability. Changing the waveform predicts a rate ratio of 2.00, compared with 2.05 from spin and 1.96 from motion. Together these tests support the coherent single-emitter pair dynamics predicted by DLE theory. In a physical qubit–resonator circuit, direct pair creation and the absorption of one photon from a pump-created pair fit the measured spectrum equally well.

# I. Introduction

The Lamb shift is a spectroscopic signature of an atom’s interaction with the quantum electromagnetic field \[1\]. A different observable becomes available if the interaction changes faster than the atom and field can follow. A system prepared in its dressed ground state then has a finite amplitude to occupy excited eigenstates of the new Hamiltonian. Fedotov, Narozhny and Lozovik identified a contribution of this kind for an atom in a nonstationary cavity and named it the dynamical Lamb effect \[2, 3\]. Their calculation raised an experimental question that persists in circuit quantum electrodynamics. Both a change of vacuum dressing and the absorption of a photon from a parametrically excited mode can leave the atom excited.

Controlling the transverse coupling at fixed mode frequency offers a way to address the distinction. Shapiro *et al.* proposed switching the coupling of a superconducting qubit to a resonator \[4\]. Amico, Berman and Kezerashvili analyzed the corresponding excitation in a flux-controlled circuit and investigated multi-qubit entanglement \[5–7\]. Amico’s dissertation \[8\] derives the dressing contribution in Sec. 2.4, treats periodic modulation in Chap. 3, and predicts joint excitation at the sum of the time-averaged circuit frequencies in Figs. 6.2 and 6.3. Amico and Kezerashvili also calculated the population oscillations for a single qubit subject to periodic coupling \[9\]. These predictions specify a drive waveform, an initial state and a transition. Each matters experimentally, since blue-sideband transitions were already accessible in trapped ions \[10\] and superconducting circuits \[11–13\].

Cheng *et al.* recently implemented a time-dependent quantum Rabi Hamiltonian with one trapped ion to simulate an oscillating Unruh detector \[14\]. Its internal state realizes the two-level atom, and one motional mode represents the cavity field. This experiment provides both the programmed interaction and a spin-resolved reconstruction of the mode. Lu *et al.* \[15\] and Vool *et al.* \[16\] provide comparisons in physical microwave resonators. We first establish the correspondence between the DLE and the oscillatory detector (Sec. II). We then use the ion measurements to test the predicted rate and excitation balance, and the circuit spectra to test whether the microscopic pump mechanism can be distinguished (Sec. III). Section IV gives a measurement that could separate the two microwave pathways.

# II. Vacuum dressing and parametric excitation

## A. The single-mode DLE

Let $a$ annihilate an oscillator quantum, let $\omega_r$ and $\omega_q$ denote the mode and qubit angular frequencies, and write $\Sigma=\omega_q+\omega_r$. The transverse quantum Rabi Hamiltonian is

$$H/\hbar=\omega_r a^\dagger a+\tfrac12\omega_q\sigma_z
                  +g(t)\sigma_x(a+a^\dagger).\tag{1}$$

For weak static coupling, the ground state and its energy acquire the corrections

$$\lvert G\rangle=\lvert g,0\rangle-\frac{g}{\Sigma}\lvert e,1\rangle+\cdots,\qquad
 \frac{\delta E_{g0}}{\hbar}=-\frac{g^2}{\Sigma}+\cdots .\tag{2}$$

Here $\delta E_{g0}$ is the ground-state energy correction. Spectroscopy of a qubit transition would measure a *difference* of level shifts. For a sudden cavity-frequency change at fixed $g$, the difference between the initial and final admixtures gives the leading dressing probability $P_{\rm L}=g^2(\Sigma_2^{-1}-\Sigma_1^{-1})^2$, with $\Sigma_j=\omega_q+\omega_j$ \[8, Sec. 2.4, Eqs. (2.59)–(2.63)\]. The moving-boundary problem also admits amplitudes for absorption of a real dynamical Casimir photon and for transient virtual-photon absorption \[3\]. Amplitudes leading to the same final state can interfere.

In the fixed-mode protocol one varies $g$ directly. Starting from $\lvert g,0\rangle$ at $g(0)=0$, first-order perturbation theory gives \[9, App. B\]

$$A^{(1)}_{e1}(t)=-i\int_0^t g(s)e^{i\Sigma s}\,ds.\tag{3}$$

For a pulse returning to $g(t)=0$, integration by parts gives $A^{(1)}_{e1}=\Sigma^{-1}\int_0^t\dot g(s)e^{i\Sigma s}ds$. Ordinary absorption removes a cavity photon and gives $\sigma_+a\lvert g,0\rangle=0$. The Fourier component of $g(t)$ at $\Sigma$ drives the counter-rotating term, for which $\sigma_+a^\dagger\lvert g,0\rangle=\lvert e,1\rangle$. The pump supplies the pair energy $\hbar\Sigma$. Equation (2) distinguishes the resulting population oscillation from a spectroscopic shift. Reversing the sign of $g$ reverses the dressing amplitude, while $H(-g)=\sigma_z H(g)\sigma_z$ leaves the frozen spectrum unchanged.

## B. Connection to an oscillating detector

A two-level detector traversing one standing-wave mode samples a position-dependent coupling. In the prescribed-trajectory model of Cheng *et al.*, $g(t)=g_0\sin[kx(t)]$. For a trajectory oscillating about a node, a choice of phase yields

$$g(t)=g_0\sin[u\sin(\Omega t)],\qquad u=kA ,\tag{4}$$

where $A$ is the modeled displacement amplitude. The entire single-trajectory Hamiltonian reduces to Eq. (1). This equivalence underlies the connection drawn in Amico’s dissertation (pp. 9–10) between cavity-enhanced acceleration radiation and modulated-coupling proposals \[8, 17, 18\]. Rapid switching at a cavity boundary can itself produce detector excitation \[19\].

The thermal Unruh prediction concerns uniform proper acceleration $a_{\rm p}$ in the Minkowski vacuum. Its temperature is $T_{\rm U}=\hbar a_{\rm p}/(2\pi c k_{\rm B})$. In the stationary limit the excitation and de-excitation rates satisfy $\Gamma_\uparrow/\Gamma_\downarrow=\exp[-2\pi c\omega_q/a_{\rm p}]$ \[20\]. Oscillatory motion generally gives a nonstationary response \[21\]. In the ion, laser amplitudes encode the trajectory. If its time variable were literally the cavity time and $\omega_r=ck$, the Fig. 2 parameters of Ref. \[14\] would give $A\Omega/c=u\Omega/\omega_r=3$. The mapping therefore realizes a coupling waveform. A separate timelike Unruh analogue used a programmed detector gap and compared excitation and emission probabilities across effective temperatures \[22\].

# III. Calculations and experimental results

## A. Trapped-ion dynamics near the joint ground state

Cheng *et al.* used laser sidebands to couple the internal states of $^{40}{\rm Ca}^{+}$ to a quantized vibrational mode. Their single-trajectory run set $\omega_q/(2\pi)=\omega_r/(2\pi)=150$ kHz, $\Omega=\Sigma$, $g_0/(2\pi)=1.92$ kHz and $u=1.5$ \[14, Fig. 2 and Eqs. (S3)–(S7)\]. The first sine harmonic of Eq. (4) has amplitude $2g_0J_1(u)$, where $J_1$ is a Bessel function. The resonant Fourier coefficient has magnitude $G=g_0|J_1(u)|$. Choosing the spin phase to make this coupling real gives the anti-Jaynes–Cummings Hamiltonian and its solution,

$$H_{\rm pair}/\hbar=G(\sigma_+a^\dagger+\sigma_-a),\qquad
 P_{e1}(t)=\sin^2(Gt)\tag{5}$$

for an ideal initial vacuum. The drive frequency of 300 kHz equals the sum of the spin and mode frequencies. The slower population oscillation at $2G/(2\pi)$ measures how quickly the drive transfers population between the two states. In the laboratory, the blue laser tone is set $\Sigma$ below the physical blue sideband. Modulation puts a Fourier component on that sideband and drives the same transition \[14, Supplement, Sec. I\].

The reported drive parameters predict $G/(2\pi)=1.07124$ kHz and an ideal population frequency of 2.14248 kHz. The full, lossless one-period propagator gives 2.14244 kHz. To estimate $G$ from the measured time trace, we held the reported initial occupation, heating and Ramsey time fixed. We modeled the spin-frequency detuning as constant within each shot and Gaussian across shots (Appendix B). Fitting only $G$ to all 30 pump-on phonon readings gives $G/(2\pi)=1.0081$ kHz, with a conditional 95% interval of 0.9974–1.0188 kHz. The root-mean-square (RMS) phonon error is 0.117, compared with 0.160 for white dephasing fixed by the same Ramsey time. On the seven spin readings excluded from both fits, the respective RMS errors are 0.046 and 0.146 in excitation probability (Fig. 1(a)). These spin readings preferentially sample peaks at times also used in the motion fit.

![Figure 1](figures/ion.png)

**Figure 1.** Trapped-ion measurements and the calculated response. (a) The upper trace shows all 30 pump-on phonon readings from Cheng *et al.* \[14, Fig. 2\], together with the pump-off control. Only $G$ was fitted, separately under slow detuning (solid) and white dephasing (dashed). The lower trace shows the same models’ predictions for the seven recoverable spin readings, all withheld from fitting. (b) Joint spin–phonon occupations reconstructed from separate red- and blue-sideband scans \[14, Fig. S1\]. Whiskers reproduce the plotted half-widths.

The absolute frequency tests the predicted timescale. A separate test asks whether changing the waveform changes the rate by the predicted factor. Equation (5) predicts a ratio $|J_1(1.5)/J_1(0.5822)|=2.0002$ for the two programmed trajectory amplitudes in Ref. \[14, Fig. 3\]. The common coupling scale $g_0$ cancels. The slow and fast population frequencies fitted to spin are 1.146 and 2.354 kHz (ratio 2.05). Those fitted to motion are 1.056 and 2.071 kHz (ratio 1.96). The absolute spin and motion frequencies fall on opposite sides of the nominal branch values, 1.071 and 2.142 kHz.

Excitation balance tests whether absorption of phonons already present could explain the spin signal. Let $\Pi_e=\lvert e\rangle\!\langle e\rvert$ and $n=a^\dagger a$. Each spin excitation by absorption consumes one phonon, so ordinary exchange conserves $n+\Pi_e$. For a ground-state spin, residual motion and calibrated idle heating then give the bound

$$P_{\mathrm e}(t)-P_{\mathrm e}(0)\leq \bar n_0+\dot{\bar n}_{\rm bg}\,t .\tag{6}$$

Cheng reports $\bar n_0=0.05$ after cooling and obtains $\dot{\bar n}_{\rm bg}=20$ s$^{-1}$ from occupation versus idle time for the single-trajectory run \[14, Supplement, Sec. I\]. At 0.211 ms these inputs permit a rise of at most 0.0542 in $P_{\mathrm e}$. The observed $P_{\mathrm e}=0.916$ rules out absorption from this background alone. The mean phonon number also rises, to 0.868 (0.049 with modulation off). At this time the fitted slow-detuning model gives 0.935 and 0.989 for the spin and motion, respectively. Pair creation under Eq. (5) conserves $n-\Pi_e$. Including heating predicts $\bar n-P_{\mathrm e}=0.075$ at 1.243 ms, compared with 0.081 measured. All seven recoverable spin–motion comparisons agree with this relation within the sums of their plotted half-widths.

The two peak observables are separate means. The joint-state information comes from Fig. 1(b) and the blue analysis pulse used to reconstruct it. At a mean occupation of $0.235\pm0.045$, the reconstructed populations are $p_{g0}\simeq0.780$ and $p_{e1}\simeq0.178$. Under the calibrated sideband readout, the depth of one measured spin-population minimum requires $|\rho_{g0,e1}|\gtrsim0.277$. The reconstructed populations allow at most $0.014$ for a separable state (Appendix A). This retrospective witness supports coherent spin–phonon pair creation. Its statistical precision depends on correlated population estimates from the same scans.

## B. A flux-modulated qubit–resonator coupler

Lu *et al.* coupled a transmon to a microwave resonator through a flux-controlled superconducting quantum interference device \[15\]. A blue-sideband avoided crossing appears in probe transmission \[their Fig. 4(a)\]. At a separate, zero-bias operating point they used a blue drive to stabilize the qubit \[their Fig. 5\]. Lu’s dissertation also reports a cavity-frequency emission peak under a strong blue pump with the readout input disconnected \[23, pp. 116–118\]. These measurements establish a driven resonance and qubit excitation. The joint excited-qubit/one-photon probability was outside their readout.

The static flux dependence gives an estimate of the required drive. A fit to five exchange measurements in Fig. 2(b) of Ref. \[15\] gives $j(x)\simeq11.0+321x^2$ MHz for $0\leq x=\Phi/\Phi_0\leq0.20$. In the shared-inductance circuit model the blue and exchange couplings have approximately equal flux-dependent parts. With $x=A_\Phi\cos\theta$, the complex second-harmonic coefficient is $321 A_\Phi^2/4$ MHz. A nonzero flux modulation thus produces a direct pair term in this model. The 0.50 MHz blue coefficient reported for Fig. 5 would require a peak flux $A_\Phi\simeq0.079$. This is an inverse estimate. An independent absolute drive calibration at the chip would turn it into a quantitative prediction for that pulse.

![Figure 2](figures/circuit.png)

**Figure 2.** Microwave transmission and two candidate pump mechanisms. (a) Digitized probe transmission from Lu *et al.* \[15, Fig. 4(a)\]. The vertical dashed line marks the withheld pump frequency shown in (b). The solid and dashed curves come from independent fits to the remaining training data. A direct qubit–photon pair drive and a bare-cavity pair drive with static exchange predict nearly identical lines in this slice and in the second withheld frequency strip.

To test what the spectrum determines, we modeled two microscopic pump operators in the same bare circuit coordinates. One creates a transmon excitation and a photon directly. The other creates two cavity photons, after which static exchange can transfer one excitation to the transmon. Hybridization gives both operators a matrix element on the same dressed transition. We fit each finite-probe model while withholding two pump-frequency strips containing 580 pixels (Fig. 2 and Appendix B). The respective held-out RMS residuals are 0.03536 and 0.03534 in normalized transmission. The RMS difference *between predictions* is $9.9\times10^{-5}$. The scan alone cannot determine which operator supplied the transition amplitude. In the actual shared inductor the self and cross terms are related. Fitting a cavity-only pump does not demonstrate that such an independent pump acted in this device. A separate ambiguity arises at half the sum frequency, where Li *et al.* used a charge line to drive the same blue transition at a sideband rate of 0.47 MHz \[24\]. Both mechanisms can scale quadratically with the applied drive amplitude near zero bias.

## C. Independent circuit and cold-atom measurements

Vool *et al.* provide a control on the interaction itself. A cubic Josephson element couples fluxonium to a microwave antenna \[16\]. Displacing one factor of the cubic term by the pump produces a bilinear coupling to the resonator fluctuations. As flux increased the cubic coefficient, a normally parity-forbidden blue transition emerged above the detection threshold \[their Fig. 3\]. Blue pumping followed by resonator loss raised the inferred excited-state population from 40% thermal equilibrium to 91.5% \[Fig. 4(a)\]. The drive also displaced the resonator by an estimated $|\alpha|^2=0.35$. In a separate two-tone measurement the drive-normalized cubic coupling is approximately 0.0033, compared with 0.003 estimated from circuit parameters, assuming comparable transfer of the RF tones \[16, Apps. C–E\]. This flux dependence connects the sideband to an identified nonlinear element. Both this experiment and Lu’s preceded the 2019 circuit proposal \[5\].

With two nonlinear transmons, Koenig *et al.* observed two-mode squeezing under direct coupler modulation \[25\]. We find a contrast minimum at 12.2676 GHz in their deposited transmission scan \[26\]. The bare frequency sum is 12.277 GHz. Including the reported $-9.158$ MHz cross-Kerr shift predicts 12.26784 GHz. Earlier trapped-ion \[27\], cold-rubidium \[28\] and digital circuit experiments \[29\] test complementary Rabi dynamics. In particular, Lv *et al.* followed the oscillator vacuum after a quench from $\lvert \downarrow,0\rangle$. Koch *et al.* followed band excitation and oscillator growth from an encoded $\lvert g,0\rangle$ at different gaps. Neither measurement supplies a joint population trace for the periodic sum-frequency drive. Chen *et al.* resolved a single-photon-driven blue sideband in a circuit with static ultrastrong coupling \[30\]. In a physical optical cavity, a known Raman process can create a collective Cs spin excitation and a herald photon \[31\]. Even resolving the pair leaves the origin of its matrix element an experimental question.

Roth *et al.* observed $\lvert 00\rangle\leftrightarrow\lvert 11\rangle$ oscillations in two transmons by modulating their bus at the sum frequency \[32, 33\]. The three lowest amplitudes on each branch of their Fig. 4(a) give an exchange-to-pair slope ratio of 4.15 on the published flux scale. Their weak-drive model gives 4.70, compared with 1 under adiabatic elimination. The unmeasured bus leaves a virtual two-quantum path open. Zhang *et al.* observed the analogous pair oscillation in two fluxonia, with a 400 ns period at their 110.2 MHz sum frequency \[34, Fig. 3\]. Both experiments test physical two-emitter transitions. Appendix C compares the preparations and readouts with those in the ion experiment.

# IV. Discussion and conclusions

Among these experiments, Cheng’s trapped ion provides the strongest test of the single-emitter DLE dynamics predicted in Refs. \[4, 5, 8, 9\]. The spin excitation exceeds what the measured phonon background can supply by absorption. The sideband reconstruction supports coherence between $\lvert g,0\rangle$ and $\lvert e,1\rangle$, and changing the waveform changes the oscillation rate by approximately the predicted factor of two. Those observations support the pair interaction. The slow-detuning fit also predicts the spin readings withheld from the fit to motion. Its coupling for this run is 5.9% below the nominal drive prediction. The laboratory blue sideband and the resonant DLE model have the same pair matrix element, so both descriptions give these spin–motion observations. In this realization a phonon represents the cavity photon. Spectroscopy of a time-dependent electromagnetic Lamb shift and the multi-qubit entanglement predictions \[6, 7\] remain separate tests.

Quanta created during the pump pulse raise a separate attribution question. In the ion, $\omega_q=\omega_r$ puts the desired sum resonance at $2\omega_r$, the frequency of mode squeezing. Equation (6) bounds absorption from the calibrated background. Bounding absorption of phonons produced by squeezing during the pulse would require a pump-on control. In the microwave experiments, Lu’s characterized coupler supports a direct pair term, and Vool’s flux dependence ties the sideband to a particular circuit element. In Lu’s circuit, absorption of one photon from a pump-created pair fits the observed spectrum as well as direct qubit–photon creation. When both paths reach the same final state their amplitudes interfere, so the transmission alone gives no unique fraction of events for either path. Microwave dynamical Casimir experiments \[35, 36\] and parametric matter-wave pairs \[37\] establish field-pair production. Subcycle switching in semiconductor cavities \[38, 39\] establishes control of genuine light–matter coupling with a coherent probe. Direct measurements of phononic or time-dependent level shifts \[40, 41\] isolate an energy correction.

A next experiment could prepare $\lvert g,0\rangle$ with unequal qubit and cavity frequencies, sweep $\omega_q$ at fixed $\omega_r$, and measure $P_{e1}$ and $P_{g2}$ during a calibrated pump step. In bare coordinates direct pair creation starts linearly in time in *amplitude*, whereas squeezing followed by exchange starts quadratically. Resolving that difference requires characterizing the pulse rise, initial dressing and readout before the intermediate state mixes. A matched-power run with the coupling modulation nulled would independently bound drive-induced backgrounds. If their combined amplitude bound falls below the observed pair matrix element, the difference gives a positive lower bound on the direct electromagnetic DLE contribution.

# Appendix A. Spin–motion coherence from a blue-sideband scan

The supplementary data of Cheng *et al.* permit a bound that uses a single analysis-pulse duration. Let $B$ denote the initial two-state block on $\{\lvert g,0\rangle,\lvert e,1\rangle\}$, with diagonal entries $q,r$ and off-diagonal entry $c$. An ideal blue analysis pulse rotates each $\{\lvert g,n\rangle,\lvert e,n+1\rangle\}$ doublet independently. Its ground-spin probability $m$ includes a nonnegative contribution from every doublet. Thus $m\geq\lambda_{\min}(B)$. When $m<\min(q,r)$, the determinant of $B-m\mathbb{I}$ is nonpositive, giving

$$|c|\geq\sqrt{(q-m)(r-m)} .\tag{7}$$

For every separable spin–mode state the spin partial transpose is positive \[42\]. The principal minor on $\{\lvert g,1\rangle,\lvert e,0\rangle\}$ of this transpose then requires $|c|\leq\sqrt{p_{g1}p_{e0}}$. With $q=0.7795$, $r=0.1780$, $p_{g1}=0.0225$ and $p_{e0}=0.0083$, the blue readout gives $m=0.0701$ at an analysis time of 45.7 $\mu$s \[14, Fig. S1\]. The two limits are 0.2767 and 0.0137. This is a conditional entanglement witness. The fitted populations and the measured minimum come from the same scans. Their covariance and independent bounds on readout leakage would be needed for a confidence level.

# Appendix B. Numerical and data-reduction methods

For the ion we integrated the lossless Eq. (1) in the interaction picture over $T=2\pi/\Omega$. If the one-period propagator has eigenvalues $e^{-i\epsilon_jT/\hbar}$, the population frequency is $|\epsilon_1-\epsilon_2|/h$ for the near-resonant doublet. We selected the two Floquet modes with the greatest overlap with $\{\lvert g,0\rangle,\lvert e,1\rangle\}$. Six and eight retained phonon levels agree to the displayed precision. For the fitted traces the spin starts in $\lvert g\rangle$ and the oscillator in a thermal state of mean $\bar n_0$. For a shot with constant angular detuning $\Delta$, we propagate

$$\begin{aligned}
 H_\Delta &= H_{\rm pair}+\tfrac12\hbar\Delta\sigma_z,\\
 \dot\rho_\Delta &=-i[H_\Delta/\hbar,\rho_\Delta]
         +\nu(\mathcal D[a]+\mathcal D[a^\dagger])\rho_\Delta,\\
 \rho(t) &=\int_{-\infty}^{\infty}p(\Delta)\rho_\Delta(t)\,d\Delta .
 \end{aligned}\tag{8}$$

Here $\nu=\dot{\bar n}_{\rm bg}$ and $\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2$. A Gaussian detuning distribution $p$ with angular standard deviation $\sqrt{2}/T_2$ gives the Ramsey envelope $e^{-(t/T_2)^2}$. The reported $T_2=1$ ms sets $\sigma_\Delta/(2\pi)=0.225$ kHz under this assumption. We averaged over eleven Gauss–Hermite nodes using eight phonon levels. The white-dephasing comparison uses $\Delta=0$ and adds $\mathcal D[\sigma_z]\rho/(2T_2)$ to the same heating equation. Tracing $\rho$ against $n$ and $\Pi_e$ gives the two observables in Fig. 1(a).

We minimized the unweighted squared residuals of the 30 phonon readings, with the seven recovered spin readings reserved for prediction. The quoted 95% interval profiles this residual sum over $G$ using an $F_{1,29}$ cutoff. It assumes independent errors of common variance and fixed calibration inputs. At the equal-weight optima the sums of squared residuals normalized by the plotted half-widths are 107 for slow detuning and 200 for white dephasing. The coverage of the plotted bars and their covariance are unspecified. A zero-detuning-width fit predicts the held-out spin almost as well (RMS 0.047), so the measurements do not resolve the noise width. As a separate measure of periodicity, an equal-weight damped cosine with free phase gives 2.033 kHz on all 30 motion points. The Hamiltonian estimate above accounts for detuning and thermal occupation. Drive-calibration uncertainties were unavailable for assigning a significance to the 5.9% difference.

For Lu’s transmission map we diagonalized a Duffing transmon (anharmonicity $-188$ MHz) coupled by static exchange to a resonator. We retained two dressed transmon branches and six cavity levels and computed the stationary Lindblad response to the finite transmission probe. The competing bare pump operators were $a^\dagger d^\dagger+\mathrm{H.c.}$ and $a^{\dagger 2}+\mathrm{H.c.}$, where $d$ annihilates a transmon excitation. Both fits used the same fit protocol and background parametrization. From a $90\times58$ grid we excluded the pump strips 4790.05–4790.90 and 4791.60–4792.10 MHz from training, with a further 0.15 MHz guard on each side. We report RMS errors on the 580 withheld pixels as descriptive discrepancies. Neighboring pixels in a published color map do not supply independent shot statistics.

#### Data and code.

The accompanying source archive contains the digitized points, calculated curves, fit routines and plotting scripts. The underlying ion measurements are in Ref. \[14\], the native-circuit spectrum in Ref. \[15\], and the transmon transmission data in Ref. \[26\].

# Appendix C. Comparison of experiments

**Table I.** Selected comparisons with the ion experiment. Each row refers to the stated preparation and observable. An effective pair changes the excitation number of the two indicated subsystems. The dynamical Casimir effect (DCE) column asks whether control measurements bound an alternative path through creation of two mode quanta. A dash marks a question outside the measurement.

| Experiment | Physical frame | Ground-state start | Time-domain data | Joint readout | Needs counter-rotating terms? | DCE path bounded? |
| --- | --- | --- | --- | --- | --- | --- |
| Cheng 2026 \[14\] | Ion spin, trap motion | Spin $g$, $\bar n_0=0.05$ | Spin and motion | Joint reconstruction | Simulated pair, lab sideband | Staged only$^{a}$ |
| Meekhof 1996 \[10\] | Ion spin, trap motion | Ground cooled | Sideband flops | Spin infers motion | Lab blue sideband | — |
| Luo 2026 \[22\] | Ion detector analogue | Both spin inputs | Spin rates | Spin only | Encoded interaction | — |
| Lu 2017 \[15\] | Transmon, LC mode | Unverified for map | Spectrum, stabilization | Transmission or qubit | Effective sideband | No |
| Lu thesis 2019 \[23\] | Same device family | Steady state | Emission spectrum | Cavity power | Path unresolved | No |
| Vool 2018 \[16\] | Fluxonium, resonator | Thermal spin | Steady inversion | Qubit population | Driven blue process | No |
| Chiorescu 2004 \[11\] | Flux qubit, plasma mode | Nominal vacuum | Blue-sideband flops | Switching signal | Driven sideband | — |
| Wallraff 2007 \[12\] | Qubit, resonator | Cavity probed | Two-tone spectra | Dispersive phase | Driven exchange model | — |
| Leek 2009 \[13\] | Two qubits, resonator | Yes for sideband | Blue-sideband flops | Two qubits in gate test | Driven sideband | — |
| Roth 2017 \[32\] | Two transmons, bus | Yes, for bSWAP | Pair oscillations | Two qubits, bus unobserved | Effective pair | Model test only |
| Zhang 2024 \[34\] | Two fluxonia, coupler | Yes, among inputs | Pair oscillations | One qubit in trace, two in gate tests | Effective pair | Real bus pair off resonance |
| Koenig 2026 \[25\] | Two nonlinear transmons | Unverified for line | Spectrum | One transmon probed | Effective pairing model | No |
| Poletto 2012 \[43\] | Two transmons, direct tone | Yes | Pair oscillations | Two-qubit tomography | Direct two-photon drive | — |
| Ganzhorn 2020 \[44\] | Two qubits, bus | Gate inputs | Gate sequences | Two qubits | No, CZ/iSWAP | — |
| Noh 2023 \[45\] | Two transmons, LC mode | Prepared inputs | Dispersive pulses | Two qubits, no photon count | No for exchange response | — |
| Forn-Díaz 2010 \[46\] | Flux qubit, LC mode | Equilibrium | Spectrum | Transition line | 50 MHz Bloch–Siegert shift | — |
| Forn-Díaz 2016 \[47\] | Same circuit | Excited doublet | Spectrum | Transition line | Strength diagnostic | — |
| Wang 2023 \[48\] | Flux qubit, LC, ancilla | Equilibrium | Spectrum | Ancilla line | Full model, indirect | — |
| Chen 2017 \[30\] | Qubit, driven resonator | Populated mode | Spectrum | Transmission | Yes in sideband model | No |
| Langford 2017 \[29\] | Digital Rabi simulator | In supplement | Trotter steps | Conditional Wigner, other input | Encoded interaction | — |
| Wilson 2011 \[35\] | SQUID-terminated line | Cold input | Output spectrum | Two frequency modes | Field squeezing | DCE measured |
| Lähteenmäki 2013 \[36\] | Josephson metamaterial | Cold input | Output spectrum | Frequency correlations | Field squeezing | DCE measured |

<sup>a</sup> Equation (6) bounds absorption from the measured background. At 0.211 ms a completed squeeze of the initial thermal mode followed by lossless exchange gives an upper limit of 0.406 for $P_e$ from the measured spin and phonon means (derivation in the source archive). Concurrent squeezing and exchange remain open.

# References

\[1\] W. E. Lamb, Jr. and R. C. Retherford, [Fine Structure of the Hydrogen Atom by a Microwave Method](https://doi.org/10.1103/physrev.72.241), *Phys. Rev.* **72**, 241 (1947).

\[2\] A. M. Fedotov, N. B. Narozhny, and Yu. E. Lozovik, [“Shaking” of an atom in a non-stationary cavity](https://doi.org/10.1016/s0375-9601(00)00542-9), *Phys. Lett. A* **274**, 213 (2000).

\[3\] N. B. Narozhny, A. M. Fedotov, and Yu. E. Lozovik, [Dynamical Lamb effect versus dynamical Casimir effect](https://doi.org/10.1103/physreva.64.053807), *Phys. Rev. A* **64**, 053807 (2001).

\[4\] D. S. Shapiro, A. A. Zhukov, W. V. Pogosov, and Yu. E. Lozovik, [Dynamical Lamb effect in a tunable superconducting qubit-cavity system](https://doi.org/10.1103/physreva.91.063814), *Phys. Rev. A* **91**, 063814 (2015).

\[5\] M. Amico, O. L. Berman, and R. Ya. Kezerashvili, [Dynamical Lamb effect in a superconducting circuit](https://doi.org/10.1103/physreva.100.013841), *Phys. Rev. A* **100**, 013841 (2019).

\[6\] M. Amico, O. L. Berman, and R. Ya. Kezerashvili, [Tunable quantum entanglement of three qubits in a nonstationary cavity](https://doi.org/10.1103/physreva.96.032328), *Phys. Rev. A* **96**, 032328 (2017).

\[7\] M. Amico, O. L. Berman, and R. Ya. Kezerashvili, [Dissipative quantum entanglement dynamics of two and three qubits due to the dynamical Lamb effect](https://doi.org/10.1103/physreva.98.042325), *Phys. Rev. A* **98**, 042325 (2018).

\[8\] M. Amico, [Generating Entanglement with the Dynamical Lamb Effect](https://academicworks.cuny.edu/gc_etds/3699/), Ph.D. thesis, Graduate Center, City University of New York (2020).

\[9\] M. Amico and R. Ya. Kezerashvili, [Dynamics of a qubit-oscillator system with periodically varying coupling](https://doi.org/10.1088/1361-6455/abc7fc), *J. Phys. B* **54**, 015502 (2021).

\[10\] D. M. Meekhof, C. Monroe, B. E. King, W. M. Itano, and D. J. Wineland, [Generation of Nonclassical Motional States of a Trapped Atom](https://doi.org/10.1103/physrevlett.76.1796), *Phys. Rev. Lett.* **76**, 1796 (1996).

\[11\] I. Chiorescu, P. Bertet, K. Semba *et al.*, [Coherent dynamics of a flux qubit coupled to a harmonic oscillator](https://doi.org/10.1038/nature02831), *Nature* **431**, 159 (2004).

\[12\] A. Wallraff, D. I. Schuster, A. Blais *et al.*, [Sideband Transitions and Two-Tone Spectroscopy of a Superconducting Qubit Strongly Coupled to an On-Chip Cavity](https://doi.org/10.1103/physrevlett.99.050501), *Phys. Rev. Lett.* **99**, 050501 (2007).

\[13\] P. J. Leek, S. Filipp, P. Maurer *et al.*, [Using sideband transitions for two-qubit operations in superconducting circuits](https://doi.org/10.1103/physrevb.79.180511), *Phys. Rev. B* **79**, 180511(R) (2009).

\[14\] X. Cheng, Y. Li, Z. Tian *et al.*, [Quantum simulation of oscillatory Unruh effect with superposed trajectories](https://doi.org/10.1007/s11433-025-2841-0), *Sci. China Phys. Mech. Astron.* **69**, 230411 (2026).

\[15\] Y. Lu, S. Chakram, N. Leung *et al.*, [Universal Stabilization of a Parametrically Coupled Qubit](https://doi.org/10.1103/physrevlett.119.150502), *Phys. Rev. Lett.* **119**, 150502 (2017).

\[16\] U. Vool, A. Kou, W. C. Smith *et al.*, [Driving Forbidden Transitions in the Fluxonium Artificial Atom](https://doi.org/10.1103/physrevapplied.9.054046), *Phys. Rev. Applied* **9**, 054046 (2018).

\[17\] M. O. Scully, V. V. Kocharovsky, A. Belyanin, E. Fry, and F. Capasso, [Enhancing Acceleration Radiation from Ground-State Atoms via Cavity Quantum Electrodynamics](https://doi.org/10.1103/physrevlett.91.243004), *Phys. Rev. Lett.* **91**, 243004 (2003).

\[18\] S. Felicetti, C. Sabín, I. Fuentes *et al.*, [Relativistic motion with superconducting qubits](https://doi.org/10.1103/physrevb.92.064501), *Phys. Rev. B* **92**, 064501 (2015).

\[19\] B. L. Hu and A. Roura, [Comment on “Enhancing Acceleration Radiation from Ground-State Atoms via Cavity Quantum Electrodynamics”](https://doi.org/10.1103/physrevlett.93.129301), *Phys. Rev. Lett.* **93**, 129301 (2004).

\[20\] W. G. Unruh, [Notes on black-hole evaporation](https://doi.org/10.1103/physrevd.14.870), *Phys. Rev. D* **14**, 870 (1976).

\[21\] J. Doukas, S.-Y. Lin, B. L. Hu, and R. B. Mann, [Unruh effect under non-equilibrium conditions: oscillatory motion of an Unruh-DeWitt detector](https://doi.org/10.1007/jhep11(2013)119), *J. High Energy Phys.* **11**, 119 (2013).

\[22\] Z. Luo, Y. Li, X. Zhao *et al.*, [Experimental demonstration of the timelike Unruh effect with a trapped-ion system](https://doi.org/10.1103/fckc-3kbv), *Phys. Rev. Lett.*, accepted (2026).

\[23\] Y. Lu, [Parametric Control of Flux-Tunable Superconducting Circuits](https://schusterlab.stanford.edu/static/pdfs/Yao_thesis.pdf), Ph.D. thesis, University of Chicago (2019).

\[24\] Z. Li, T. Roy, Y. Lu, E. Kapit, and D. I. Schuster, [Autonomous stabilization with programmable stabilized state](https://doi.org/10.1038/s41467-024-51262-4), *Nat. Commun.* **15**, 6978 (2024).

\[25\] J. D. Koenig, G. Barbieri, F. Fani Sani *et al.*, [Flux-modulated tunable interaction regimes in two strongly nonlinear oscillators](https://doi.org/10.1103/3pf2-8n9b), *Phys. Rev. Research* **8**, 013192 (2026).

\[26\] J. Koenig, [Data and scripts underlying the PhD thesis: Parametrically Activated Interactions in Circuit Quantum Electrodynamical Systems](https://doi.org/10.4121/0d0ef8aa-43d9-46ab-8afd-e02b76f2469a), 4TU.ResearchData (2024).

\[27\] D. Lv, S. An, Z. Liu *et al.*, [Quantum Simulation of the Quantum Rabi Model in a Trapped Ion](https://doi.org/10.1103/physrevx.8.021027), *Phys. Rev. X* **8**, 021027 (2018).

\[28\] J. Koch, G. R. Hunanyan, T. Ockenfels *et al.*, [Quantum Rabi dynamics of trapped atoms far in the deep strong coupling regime](https://doi.org/10.1038/s41467-023-36611-z), *Nat. Commun.* **14**, 954 (2023).

\[29\] N. K. Langford, R. Sagastizabal, M. Kounalakis *et al.*, [Experimentally simulating the dynamics of quantum light and matter at deep-strong coupling](https://doi.org/10.1038/s41467-017-01061-x), *Nat. Commun.* **8**, 1715 (2017).

\[30\] Z. Chen, Y. Wang, T. Li *et al.*, [Single-photon-driven high-order sideband transitions in an ultrastrongly coupled circuit-quantum-electrodynamics system](https://doi.org/10.1103/physreva.96.012325), *Phys. Rev. A* **96**, 012325 (2017).

\[31\] J. Simon, H. Tanji, J. K. Thompson, and V. Vuletić, [Interfacing Collective Atomic Excitations and Single Photons](https://doi.org/10.1103/physrevlett.98.183601), *Phys. Rev. Lett.* **98**, 183601 (2007).

\[32\] M. Roth, M. Ganzhorn, N. Moll *et al.*, [Analysis of a parametrically driven exchange-type gate and a two-photon excitation gate between superconducting qubits](https://doi.org/10.1103/PhysRevA.96.062323), *Phys. Rev. A* **96**, 062323 (2017).

\[33\] M. Roth, M. Ganzhorn, N. Moll *et al.*, [Erratum: Analysis of a parametrically driven exchange-type gate and a two-photon excitation gate between superconducting qubits \[Phys. Rev. A 96, 062323 (2017)\]](https://doi.org/10.1103/PhysRevA.97.049903), *Phys. Rev. A* **97**, 049903 (2018).

\[34\] H. Zhang, C. Ding, D. K. Weiss *et al.*, [Tunable Inductive Coupler for High-Fidelity Gates Between Fluxonium Qubits](https://doi.org/10.1103/PRXQuantum.5.020326), *PRX Quantum* **5**, 020326 (2024).

\[35\] C. M. Wilson, G. Johansson, A. Pourkabirian *et al.*, [Observation of the dynamical Casimir effect in a superconducting circuit](https://doi.org/10.1038/nature10561), *Nature* **479**, 376 (2011).

\[36\] P. Lähteenmäki, G. S. Paraoanu, J. Hassel, and P. J. Hakonen, [Dynamical Casimir effect in a Josephson metamaterial](https://doi.org/10.1073/pnas.1212705110), *Proc. Natl. Acad. Sci. USA* **110**, 4234 (2013).

\[37\] J. Hu, L. Feng, Z. Zhang, and C. Chin, [Quantum simulation of Unruh radiation](https://doi.org/10.1038/s41567-019-0537-1), *Nat. Phys.* **15**, 785 (2019).

\[38\] G. Günter, A. A. Anappara, J. Hees *et al.*, [Sub-cycle switch-on of ultrastrong light–matter interaction](https://doi.org/10.1038/nature07838), *Nature* **458**, 178 (2009).

\[39\] M. Halbhuber, J. Mornhinweg, V. Zeller *et al.*, [Non-adiabatic stripping of a cavity field from electrons in the deep-strong coupling regime](https://doi.org/10.1038/s41566-020-0673-2), *Nat. Photon.* **14**, 675 (2020).

\[40\] T. Rentrop, A. Trautmann, F. A. Olivares *et al.*, [Observation of the Phononic Lamb Shift with a Synthetic Vacuum](https://doi.org/10.1103/physrevx.6.041041), *Phys. Rev. X* **6**, 041041 (2016).

\[41\] A. Colla, F. Hasse, D. Palani *et al.*, [Observing time-dependent energy level renormalisation in an ultrastrongly coupled open system](https://doi.org/10.1038/s41467-025-57840-4), *Nat. Commun.* **16**, 2502 (2025).

\[42\] A. Peres, [Separability Criterion for Density Matrices](https://doi.org/10.1103/physrevlett.77.1413), *Phys. Rev. Lett.* **77**, 1413 (1996).

\[43\] S. Poletto, J. M. Gambetta, S. T. Merkel *et al.*, [Entanglement of Two Superconducting Qubits in a Waveguide Cavity via Monochromatic Two-Photon Excitation](https://doi.org/10.1103/PhysRevLett.109.240505), *Phys. Rev. Lett.* **109**, 240505 (2012).

\[44\] M. Ganzhorn, G. Salis, D. J. Egger *et al.*, [Benchmarking the noise sensitivity of different parametric two-qubit gates in a single superconducting quantum computing platform](https://doi.org/10.1103/PhysRevResearch.2.033447), *Phys. Rev. Research* **2**, 033447 (2020).

\[45\] T. Noh, Z. Xiao, X. Y. Jin *et al.*, [Strong parametric dispersive shifts in a statically decoupled two-qubit cavity QED system](https://doi.org/10.1038/s41567-023-02107-2), *Nat. Phys.* **19**, 1445–1451 (2023).

\[46\] P. Forn-Díaz, J. Lisenfeld, D. Marcos *et al.*, [Observation of the Bloch–Siegert Shift in a Qubit-Oscillator System in the Ultrastrong Coupling Regime](https://doi.org/10.1103/PhysRevLett.105.237001), *Phys. Rev. Lett.* **105**, 237001 (2010).

\[47\] P. Forn-Díaz, G. Romero, C. J. P. M. Harmans, E. Solano, and J. E. Mooij, [Broken selection rule in the quantum Rabi model](https://doi.org/10.1038/srep26720), *Sci. Rep.* **6**, 26720 (2016).

\[48\] S.-P. Wang, A. Ridolfo, T. Li *et al.*, [Probing the symmetry breaking of a light–matter system by an ancillary qubit](https://doi.org/10.1038/s41467-023-40097-0), *Nat. Commun.* **14**, 4397 (2023).

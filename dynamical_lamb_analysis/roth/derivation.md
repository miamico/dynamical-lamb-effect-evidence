# Flux-modulated coupler response in the fixed basis of Roth's Eq. (A1)

Roth et al., *Phys. Rev. A* **96**, 062323 (2017), Eqs. (2), (15), (17), (A1), Fig. 4 and Table I. The erratum, *Phys. Rev. A* **97**, 049903(E) (2018), identifies the iSWAP combination as \(XX+YY\), the bSWAP combination as \(XX-YY\), and the blue lines in Fig. 4(a) as bSWAP. The rate equations are unaffected. The local arXiv v1 contains earlier fitted device parameters.

All frequencies are cyclic, with Hamiltonians in \(H/h\). Let \(D_i=f_i-f_c,\ S_i=f_i+f_c,\ d_i=1/D_i,\ s_i=1/S_i\). The accepted Table I gives \(f_1=4.420,\ f_2=4.997,\ g_1=0.116,\ g_2=0.118\) GHz. \(f_c\) is the coupler frequency at the operating bias. Write \(Q=(c^2+c^{\dagger2})/2,\ N=c^\dagger c\) and the test perturbation \(H_d/h=\delta f_c\cos(2\pi f_p t)(N+\kappa Q)\). The sign of \(Q\) refers to the positive \(XX\) qubit–bus couplings of Eq. (A1). For a resonant weak drive the population oscillation frequency is \(|\delta f_c M_{ts}|\), where \(M_{ts}=\langle t|N+\kappa Q|s\rangle\) between the eigenstates of the undriven device. The positive-frequency part of the cosine contributes one half of \(\delta f_c\). The population oscillation frequency is twice the resulting off-diagonal coupling.

## Harmonic bus

To quadratic order in the static couplings, linear dressing gives the coefficients \(g_i d_i\) and \(-g_i s_i\) of the qubit-like annihilation and creation operators in \(c\). Substituting them into \(N,Q\) gives the signed response matrix

\[
\frac{1}{g_1g_2}
\begin{pmatrix}M_-^N&M_-^Q\\M_+^N&M_+^Q\end{pmatrix}
=\begin{pmatrix}A&B\\ B&A\end{pmatrix},
\qquad A=d_1d_2+s_1s_2,\quad B=-d_1s_2-d_2s_1 .
\]

The rows denote exchange (iSWAP) and pair creation (bSWAP). The state phases are fixed by choosing each state's dominant bare-state component real and positive. Only absolute rates are reported experimentally. The number-only elements reproduce the magnitudes in Roth's Eqs. (15) and (17) after applying the common gate-frequency convention. For \(N+\kappa Q\), the harmonic ratio is \(|A+\kappa B|/|B+\kappa A|\). At \(\kappa=1\) the matrix elements are equal. At \(\kappa=-1\) they are equal in magnitude and opposite in sign. For a quadratic three-oscillator circuit this equality of magnitudes for a single squared quadrature persists upon exact normal-mode diagonalization.

## Duffing bus

The bare levels are \(E_{n,c}/h=n f_c+\alpha_c n(n-1)/2\) with signed \(\alpha_c\simeq-0.260\) GHz. Roth reports this anharmonicity for a device of similar coupler geometry. Second-order static perturbation of the initial and final eigenvectors gives

\[
\begin{aligned}
C_- \equiv M_-^Q/(g_1g_2)&=
\frac{d_2-s_1}{D_2-S_1-\alpha_c}
+\frac{d_1-s_2}{D_1-S_2-\alpha_c},\\
C_+ \equiv M_+^Q/(g_1g_2)&=
\frac{d_1+d_2}{D_1+D_2-\alpha_c}
+\frac{s_1+s_2}{S_1+S_2+\alpha_c}.
\end{aligned}
\]

The number-only coefficients remain \(A,B\). In bSWAP the first \(Q\) term arises from the \(|002\rangle\) component of the dressed \(|110\rangle\) state. \(Q\) connects the undressed vacuum to \(|002\rangle\) with matrix element \(1/\sqrt2\). Two ordinary exchange vertices connect this state to \(|110\rangle\) via \(|101\rangle\) or \(|011\rangle\). The second term arises from the \(|112\rangle\) component of the dressed vacuum and requires static pair vertices. With exchange-only static couplings it vanishes, \(M_+^N=M_-^Q=0\), and \(M_-^N=g_1g_2d_1d_2\). A bus-pair term can therefore produce bSWAP without a static atom–bus pair vertex. Its intermediate bus pair can be virtual.

Roth's Table I lists 6.006 GHz for the bus without specifying its flux point in the frequency heading. With \(f_c(0)=6.006\) GHz and \(\theta=-0.108\Phi_0\), Eq. (2) gives \(f_c(\theta)=5.83229\) GHz. The independently digitized zero-modulation intercepts of Roth's sideband curves are 0.83553 GHz for \(|010\rangle\leftrightarrow|001\rangle\), 0.70627 GHz for the two-pump-quantum \(|100\rangle\leftrightarrow|001\rangle\) resonance [Fig. 4(b)], and 10.25253 GHz for \(|000\rangle\leftrightarrow|101\rangle\) [Fig. 4(c)]. They agree with \(f_c-f_2\), \((f_c-f_1)/2\), and \(f_c+f_1\), respectively. The difference of 0.24 MHz is below the tabulated frequency precision in this inference. Putting 6.006 GHz at the bias would instead predict 1.009, 0.793, and 10.426 GHz. The sideband curves are simulations and analytic calculations and resolve the *authors' convention*. They do not provide an additional independent measurement of \(f_c\).

At this bias \(A=0.85670,\ B=0.18216,\ C_-=0.18638,\ C_+=0.96770\) in GHz\(^{-2}\). The bare \(|002\rangle\) level is 1.988 GHz above \(|110\rangle\).

| Model | iSWAP slope | bSWAP slope | Ratio |
|---|---:|---:|---:|
| \(N\), second order in \(g_i\) | 37.92 | 8.06 | 4.703 |
| \(N+Q\), second order in \(g_i\) | 46.17 | 50.89 | 0.907 |
| \(N\), diagonalization | 36.23 | 8.07 | 4.488 |
| \(N+Q\), diagonalization | 44.22 | 50.31 | 0.879 |
| \(N-Q\), diagonalization | 28.24 | 34.16 | 0.827 |
| \(N+Q\), exchange-only static couplings, diagonalization | 35.70 | 41.53 | 0.860 |

The slopes give MHz of population oscillation frequency per unit \(\delta/\Phi_0\). Eq. (2) gives \(\left|df_c/d(\Phi/\Phi_0)\right|=(\pi/2)f_c|\tan(\pi\theta/\Phi_0)|\). The numerical calculation diagonalizes Eq. (A1) with signed anharmonicities \((-0.349,-0.330,-0.260)\) GHz, selects static eigenstates by maximal overlap with the four computational states and projects \(N,Q\) between them. Increasing the local dimensions from \((4,4,5)\) to \((5,5,6)\) changes the three full-coupling ratios by less than \(4\times10^{-6}\). Two bus levels would impose \(c^2=0\) at the outset. At 1/50 of the reported couplings, the four signed matrix elements agree with the perturbative expansion to relative \(2\times10^{-5}\).

If 6.006 GHz is instead put at the bias, the perturbative \(N\) and \(N+Q\) ratios become 4.159 and 0.923 and their numerical counterparts become 3.997 and 0.897.

## What the rate ratio constrains

Roth inferred modulation amplitudes from measured resonance shifts and a calibration model allowing a constant frequency offset. The exchange and pair experiments use different pump frequencies. Their population records determine magnitudes of total transition amplitudes. Inferring the drive operator also requires a transfer calibration and a weak-drive extrapolation.

Even with an ideal common calibration, take any measured unsigned ratio \(R\). The two real candidates for \(\kappa\) are \((M_-^N-r M_+^N)/(rM_+^Q-M_-^Q)\), with \(r=\pm R\). For the illustrative 4.3856 all-triangle slope estimate, the exact matrix gives \(\kappa=0.00467\) or \(-0.37074\), corresponding to a bSWAP squeezing amplitude of \(+0.0244\) or \(-1.940\) times the number-mediated amplitude. The second solution involves substantial destructive interference. In a separate explicit countermodel, take *exchange-only* static couplings and \(N+\kappa Q\). Its exact weak-drive slopes are \(35.704,\ 41.534|\kappa|\). Choosing \(|\kappa|=0.1960\) gives the same illustrative ratio and a bSWAP slope of \(8.14\) MHz per flux quantum, close to the \(8.07\) of the full-\(XX\), number-drive model. These conditional values illustrate nonuniqueness of the ratio; they are not experimental measurements of \(\kappa\). The empirical slope changes if the finite-amplitude fit window is changed.

In a fixed phase-coordinate harmonic oscillator, stiffness modulation couples to \(N+Q+1/2\). For a capacitive circuit the charge is the orthogonal quadrature. Rephasing all oscillators to express the charge–charge interaction as \(+XX\) flips the sign of \(Q\). Choosing an instantaneous oscillator basis instead generates a basis-motion term and changes the coupling coefficients. A physical microscopic comparison must transform the entire Hamiltonian consistently. The literal \(+Q\) modification tests the operator specified in the fixed quadrature convention of Eq. (A1). Its coefficient and phase were not independently measured by Roth.

## Check at finite experimental amplitudes

A periodic-drive cross-check uses the complete flux waveform of Roth's Eq. (2) and the perturbation \([f_c(t)-f_c(\theta)](N+\kappa Q)\), with a constant pulse envelope. For each trial pump frequency a midpoint-ordered product of unitary steps gives the one-period propagator. The two Floquet eigenstates of largest summed projection on the target computational doublet determine a quasienergy gap. Minimizing that gap over pump frequency gives the population oscillation frequency on resonance.

| Lowest-amplitude published triangle | Observed (MHz) | \(N\) drive (MHz) | \(N+Q\) drive (MHz) |
|---|---:|---:|---:|
| iSWAP, \(\delta/\Phi_0=0.028014\) | 1.080 | 1.047 | 1.283 |
| bSWAP, \(\delta/\Phi_0=0.076383\) | 0.710 | 0.649 | 4.364 |

The bSWAP calculation used dimensions \((4,4,9)\) and 256 steps per period. Repeating it with \((5,5,9)\) and 128 steps changes the \(N+Q\) result by 0.0011 MHz. Each of the two Floquet states retains over 99.5 percent total overlap with the static target doublet in the \(N+Q\) calculation. These population frequencies test the specified drive model at the published amplitude scale. Unmeasured transfer gains and residual drive operators preclude a model-independent bound on every physical route.

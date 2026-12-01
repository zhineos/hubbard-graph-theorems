# Half-filled onsite pairs: complete spectral allocation

Additive follow-up to the [cubic strengthening](half_filling_pair_cubic_strengthening.md). Proposed in review on 29 November 2026, audited, and then **passed the independent reviewer's analytical review the same day**, including the norm bound and its closed form in §3. It is **not Lean-checked**, and no thermodynamic-uniform bound is claimed. No priority is asserted; see §5.

## 1. Statement

The hypotheses are exactly those of the cubic strengthening:

- a fixed finite graph and volume;
- a half-filled source and final charge \(L\pm2\);
- source and final hopping that are restrictions of the same Hermitian, occupancy-independent, spin-preserving one-body hopping;
- \(\alpha_c=2\|T_c\|/U<1\) in both sectors.

For the denominator, add a half-filled fixed-spin ground ensemble with both spins present, at least one nonzero edge, and \(P_0^sT_sP_0^s=0\) after subtracting a constant onsite term.

Let \(E_j^c\) be the dressed projector continued from atomic grade \(X_c=j\). For either channel and \(\rho_g\) supported in \(E_0^s\), let \(R_j=L^{-1}\sum_i\operatorname{Tr}(\rho_gB_i^\dagger E_j^fB_i)\), \(R_{\rm tot}=\sum_jR_j\) and \(R_{\rm exc}=\sum_{j\ge1}R_j\). Then
\[
\|E_j^fBE_0^s\|=
\begin{cases}
O(U^{-1}), & j=0,\\
O(U^{-3}), & j=1\quad\text{(existing cubic theorem)},\\
O(U^{-(j+1)}), & j\ge2\quad\text{(grade support)},
\end{cases}
\]
\[
R_{\rm exc}=O(U^{-6}),\qquad \frac{R_0}{R_{\rm tot}}=1-O(U^{-4}).
\]
The fourth power cannot be improved in general: on the four-site witness the final grades are only \(0\) and \(1\), so \(R_{\rm exc}=R_1\), and \(\lim U^4R_{\rm exc}/R_{\rm tot}=4\).

## 2. Grade-support lemma

With \(\lambda=1/U\) and \(R(z)=(z-X_c)^{-1}\),
\[
C_n^{c,j}=\frac1{2\pi i}\oint_{|z-j|=1/2}R(z)\,(T_cR(z))^n\,dz=\sum_{a_0,\ldots,a_n}c_j(\mathbf a)\,P_{a_n}T_cP_{a_{n-1}}\cdots T_cP_{a_0}.
\]
The residue at \(z=j\) of \(\prod_\ell(z-a_\ell)^{-1}\) vanishes unless some \(a_\ell=j\), the same fact as \(c_j=0\) for \(r=0\) in the [witness supplement](half_filling_cubic_witness_supplement.md). Consecutive grades in a word differ by at most one, because \(T_c\) changes \(\widehat D\) by \(-1,0,+1\) and the sector shift is constant.

- **Source.** A word of \(C_m^{s,0}\) visits \(0\) and has \(m\) steps, so its output grade is at most \(m\).
- **Probe.** At half filling every nonzero onsite action has \(\Delta X=-1\) in both channels (paper Eq. (1)), and it annihilates grade \(0\). So \(BC_m^{s,0}\) maps into grades at most \(m-1\).
- **Final.** A word of \(C_k^{f,j}\) whose input grade is at most \(m-1\) visits \(j\) only if \(k\ge j-(m-1)\).

Therefore
\[
C_k^{f,j}\,B\,C_m^{s,0}=0\qquad\text{whenever } m+k\le j .
\]

## 3. Norm bound and corollary

On the circle \(\|R(z)\|=2\), so \(\|\lambda^nC_n^{c,j}\|\le\alpha_c^n\) (paper Sec. II). Both series converge absolutely for \(\alpha_c<1\). With \(\alpha=\max(\alpha_s,\alpha_f)\) and the lemma,
\[
\|E_j^fBE_0^s\|\le\|B\|\sum_{m+k\ge j+1}\alpha_s^m\alpha_f^k\le\|B\|\sum_{n\ge j+1}(n+1)\alpha^n=\|B\|\,\frac{\alpha^{j+1}\,[(j+2)-(j+1)\alpha]}{(1-\alpha)^2}.
\]
For \(j=1\), use the sharper cubic bound (paper Eq. (3)). For \(j\ge2\), the display is \(O(\alpha^3)\). \(\|B_i\|=1\), \(\rho_g\) is supported in \(E_0^s\), and the \(E_j^f\) are orthogonal (\(K_c\) is Hermitian), so
\[
R_{\rm exc}\le L^{-1}\sum_i\sum_{j\ge1}\|E_j^fB_iE_0^s\|^2=O(\alpha^6).
\]
There are at most \(L+1\) final grades, so the sum is finite at fixed volume. Combining this with the existing lower bound \(R_{\rm tot}\ge\epsilon^2/(4LJ^2)=\Theta(U^{-2})\) (Lean: `total_pair_residue_ge_inverse_sq`, `normalized_pair_residue_le`) gives \(R_0/R_{\rm tot}=1-R_{\rm exc}/R_{\rm tot}=1-O(U^{-4})\).

**Audit notes.**

1. The lemma uses only grade adjacency, the residue support of the Riesz coefficients, and the half-filling probe shift. It does not use the disjoint-path cancellation, which is needed only for \(j=1\).
2. The bound is valid for any coherent \(B\) in one channel, like the cubic bound. The ratio statement needs the complete local-probe denominator.
3. \(E_0^s\) contains the source ground ensemble because the lowest cluster is within \(\|\lambda T_s\|<1/2\) of grade \(0\).

## 4. Numerical illustration (unregistered)

[`checks/half_filling_spectral_allocation.py`](../checks/half_filling_spectral_allocation.py) → [`results/half_filling_spectral_allocation_20261129.json`](../results/half_filling_spectral_allocation_20261129.json), with a [checksum file](../results/half_filling_spectral_allocation_20261129.sha256). It uses floating-point exact diagonalization at \(U/(2\max\|T_c\|)=2,4,8,16\) (and \(32\) for the witness), so isolation holds at every sampled point. Runtime is about 8.5 minutes on a laptop CPU. This illustrates the statement; it does not prove it, and no exponent is claimed from it.

| Graph | Channel | Final grades | log-slope of \(R_{\rm exc}\) | log-slope of \(1-R_0/R_{\rm tot}\) | Largest-\(U\) values |
|---|---|---|---|---|---|
| Four-site witness | addition, removal | 0, 1 | −5.98 → −6.00 | −4.01 → −4.00 | \(U^2R_{\rm tot}=11.9989\), \(U^6R_{\rm exc}=48.000\), \(U^4(1-R_0/R_{\rm tot})=4.0003\) |
| 2×3 triangular strip, random complex hopping | addition, removal | 0, 1, 2 | −5.98 → −6.00 | −3.99 → −4.00 | sum-rule defect \(R_{\rm tot}\) vs \(\langle\widehat D\rangle/L\) \(<10^{-15}\) |
| 2×4 triangular strip, random real signed hopping | addition | 0, 1, 2, 3 | −6.00 | −4.00 | sum-rule defect \(<10^{-15}\) |

**Observation, not used above and kept out of the manuscript.** Exponents are stated in \(1/U\), and amplitude and residue exponents are listed separately. A residue is a squared amplitude, so its exponent is twice the amplitude exponent.

| Final group \(j\) | Proved amplitude order | Observed amplitude log-slope \(\max_i\|E_j^fB_iE_0^s\|\) | Observed residue log-slope \(R_j\) |
|---:|---|---|---|
| 0 | \(U^{-1}\) | −1.00 | −2.00 |
| 1 | \(U^{-3}\) (cubic theorem) | −3.00 | −6.00 |
| 2 | \(U^{-3}\) (grade support) | about −5.0, both strips | about −10.0 |
| 3 | \(U^{-4}\) (grade support) | −6.98, eight-site strip, first interval only | −13.9, first interval only |

So for \(j\ge2\) the amplitudes fall faster than grade support requires. These graphs suggest further cancellations, consistent with amplitude order \(2j+1\) (residue order \(4j+2\)). That is a **conjecture** to test with exact rational arithmetic, not a claim. It does not change the corollary, whose sharp order comes from \(j=1\), and the manuscript should not wait for it. The \(j=3\) slopes at the two largest \(U\) are limited by floating-point precision and must be ignored.

## 5. Prior art and scope

Carmelo, Martelo and Sacramento (J. Phys.: Condens. Matter 16, 1375 (2004)), already cited in the cubic draft, set aside the weak third and higher upper groups of the Fourier-transformed onsite pair spectrum of the one-dimensional model. At half filling these are the \(X_f\ge1\) groups for addition. That is the qualitative precedent for this allocation statement. The added content is the integrated finite-volume bound on general finite graphs, its explicit constants and its sharpness. Read the [cubic prior-art comparison](half_filling_pair_cubic_prior_art.md) before writing any novelty sentence.

The corollary is a statement about spectral accessibility. It does not identify pairing order, a pairing symmetry, attraction, or phase stiffness.

## 6. Lean target

Proposed formal statement: let \(X=\sum_a aP_a\), let \(T\) satisfy \(P_aTP_b=0\) for \(|a-b|>1\), and let \(B\) satisfy \(P_{a'}BP_a=0\) unless \(a'=a-1\), with \(BP_0=0\). Then the Riesz coefficients satisfy \(C_k^{j}BC_m^{0}=0\) for \(m+k\le j\). Together with the existing `pair_cubic_remainder` pattern, this would give the tail estimate. The residue representation itself remains analytical, as for the cubic theorem.

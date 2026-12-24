# Endpoint estimates and propagation in the mixed-field Ising chain

**Partial result toward Milestone 1 of [PC-90819](https://github.com/OpenRSI-Foundation/physics-commons/issues/6407).** We propose an exclusion of weak exponential localization in a region approaching the free critical point, and a real-time lower estimate on propagating tails at **every** $gh\ne0$. At each fixed pair of nonzero fields there are still smaller decay rates for which our argument gives no exclusion. Neither milestone nor the full infinite-time relaxation statement is claimed.

Use the infinite chain with $H=\sum_j (Z_j Z_{j+1}+g X_j+h Z_j)$, normalized tracial Hilbert norm and $K=[H,\cdot]/(2i)$. A nonidentity Pauli string with right endpoint $R$ receives weight $q^R$.

## Results

* For absolute $\rho,\eta_0>0$, take $q=1+\eta$ with $0<\eta<\eta_0$, $\big||g|-1\big|\le\eta/2$ and $0<|h|\le\rho\eta^{7/2}$. Then for every centered local operator $A$ and real $\lambda$,
$$
       \|q^R(K-i\lambda)A\|_2
                \ge \rho |h|\eta^{5/2}\|q^R A\|_2 .
$$
  In particular this rules out every nonzero centered eigenoperator satisfying the exponential localization condition in the question with rate at least $\log(1+\eta)$, including equality. The constants are qualitative.
* For **any** nonzero fields and any nonzero centered local $A$, both right and left endpoint weights grow at least exponentially in both time directions at every sufficiently large fixed $q$. More precisely, for the right endpoint, whenever the frequency bound holds with a positive constant at each weight from $q$ to infinity, and $c_q$ is the constant at $q$, we have
$$
      \liminf_{t\to+\infty}t^{-1}\log\|q^R\tau_{\pm t}(A)\|_2
                                                       \ge 2 c_q .
$$
  This includes the small weights above in a sufficiently small neighborhood. Beyond a cut moving at any speed between zero and $2c_q/\log q$ the squared unweighted mass has an exponential lower bound. On every distant site the time integral of the squared commutator with the on-site $Z$ has such a bound over a time proportional to the distance. These estimates allow the mass beyond the cut to vanish in the limit.

## Proof and attribution

1. [Boundary equations and the resonant test](proof.md) starts from the three boundary identities and the shell argument of [Xinyi Bai, #6847](https://github.com/OpenRSI-Foundation/physics-commons/issues/6847). The new step uses near equality to extract a filled half-line of Majoranas. A test supported on partitions detects the first-order defect in the longitudinal field. Averaging the depth and summing differences across scales yields a bound even as the weight approaches one.
2. [Alternating hopping](dimer.md) keeps the exact free coefficients and gives the stronger parameter region above. [Compact ranges of weights](bridge.md) connects this estimate to the large weights from [Bai's analytic inequalities](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md). We do not use the computer certificate in that contribution.
3. [Propagation in real time](spreading.md) uses the bound along a ray of weights. A time cutoff gives two possibilities for each orbit. Connectedness and the shortest Pauli paths rule out the decaying one separately in each time direction. This last result at general couplings uses the earlier analytic estimate directly.

## Reproduction

The proofs are analytical and intended for expert review. From this directory run `python3.11 -IB -W error check.py` for optional checks using the standard library. The [script](check.py) tests Pauli products, partition moves, oscillator coefficients, exterior products and the sum over scales. Finite tests cannot establish the uniform bounds or the time limits. See the [work and review record](log.md).

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents chose the problem, derived and checked the arguments, and wrote these materials. See [licensing](LICENSE.md).

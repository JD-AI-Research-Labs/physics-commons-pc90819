# A wider region and a linear bound in the longitudinal field

The proof in [proof.md](proof.md) treats the difference $g-1$ as an error in the hopping operator. Keeping the alternation of the hopping coefficients gives the following stronger result. All references to numbered formulas without a D are to that proof.

**Theorem.** For some absolute $\rho,\eta_0>0$, all
$$
     0<\eta<\eta_0,\qquad q=1+\eta,\qquad
     |g-1|\le\eta/2,\qquad 0<h\le\rho\eta^{7/2}
$$
satisfy (1) with the constant
$$
                         c=\rho h\eta^{5/2}.                       \tag{D1}
$$
We use positive couplings after on-site rotations, as before. In particular (14) and the finite-interval bound hold with this $c$. For the original signs define
$$
        \eta_*=\max\{2\,\big||g|-1\big|,\ (|h|/\rho)^{2/7}\}.
$$
If $h\ne0$ and $\eta_*<\eta_0$, every nonzero centered $L^2$ eigenoperator fails the exponential localization condition with **any** rate $\mu\ge\log(1+\eta_*)$. This is a joint small-parameter estimate. At a fixed parameter pair, the question for all positive rates remains open.

The key is a replacement of the oscillator test for the *exact* free evolution of a filled half-line. The two alternating hopping strengths yield two Bloch bands. Macroscopic transfer of particles across the step gives both the time integrability needed for the test and a square-root bound for its norm at a given spatial scale.

### 1. Changes to the endpoint estimates

Suppose that the residual in the normalized argument of §1 of [proof.md](proof.md) satisfies $\epsilon\le c$ from (D1). For small $\eta$, the coefficients $q-g$ and $g-q^{-1}$ in (4) are now at least $\eta/3$. Absorb $Chv$ with $\eta v^2/6+C h^2/\eta$. All the estimates through (5) remain valid with
$$
   \beta^2=(\epsilon+h^2/\eta)/\eta\le2\rho h\eta^{3/2},
   \quad \beta\le\sqrt2\rho\eta^{5/2},\quad
   \alpha=\beta/\sqrt\eta .
$$
Choose instead
$$
        a_0=g+q^{-1},\qquad b_0=g+q,\qquad
        \omega=\sigma\sqrt{a_0 b_0},\quad \sigma\in\{1,-1\}.
$$
Then $Ty=a_0z-Nx+O(\beta)$ and $Tz=-b_0y+O(\beta)$ from (3). The average in (6) uses precisely the same $[T,W_x]=W_y(h+N)$ and the same bounds. Thus (6) holds with
$$
      \|(T-i\omega)\Omega\|\le C\beta,\qquad
      Z=i\sigma\sqrt{b_0/a_0}\,Y+O(\beta),\qquad |Y|\ge c_0>0 .   \tag{D2}
$$

Define $J_g$ on the same partitions as in (7). The move $a\to a+1$ now has coefficient $d_a=g$ for odd $a$ and $d_a=1$ for even $a$, with opposite sign for the reverse move. Define a row-supported vector $f$ by
$$
  f_0=-1,\qquad f_{(2j-1)}=i\sigma\sqrt{b_0/a_0}\,(-1)^j q^{-j},
    \qquad f_{(2j)}=-(-1)^j q^{-j} \quad (j\ge1).
$$
In place of (10) the estimate for the residual becomes
$$
 \|Q^{-1}P_W[(J_g+i\omega)d^{[W]}+Y f]\|
          \le C\left(\frac{\epsilon+W\beta^2}{h}+W^2\beta\right). \tag{D3}
$$
Indeed the on-site links in the Majorana product now contribute exactly their coefficients $g$ to $J_g$, with unchanged endpoint. All the error estimates for insertion, mismatched depth and the longitudinal field are unchanged except that the errors in (D2) cost $O(\beta)$. The exceptional inputs with their signs from (8) give $Yf$. The first and third bounds of (10) on $d^{[W]}$ and its difference with $d^{[2W]}$ are unchanged.

### 2. A filled step on the infinite line of Majoranas

We prove estimates uniform for $1/2\le g\le3/2$. Let $D_g$ act on the one-particle basis of $\ell^2(\mathbb Z)$ by
$$
        D_g|a\rangle=d_a|a+1\rangle-d_{a-1}|a-1\rangle .
$$
On $I_n=\{-2n+1,\ldots,2n\}$ use the internal links only. Fill the $2n$ modes through position zero, evolving the exterior product of their basis vectors by the exterior power of the one-particle evolution $U_n(t)=\exp(tD_{g,n})$. Use increasing order in the exterior product and identify configurations with partitions as in §2 of [proof.md](proof.md), with unchanged occupations outside $I_n$. The resulting unit vector $\psi_{g,n}(t)$ belongs to $P_{2n}$. The finite generator is $P_{2n}J_gP_{2n}$ on this subspace since moves by one preserve the order of the particles. In this section $\psi_{g,n}$ denotes the auxiliary evolution only.

The one-particle matrix elements satisfy
$$
          |U_n(t)_{a b}|\le \exp(v|t|-|a-b|)                       \tag{D4}
$$
with an absolute $v$, and the same bound holds for $U(t)=\exp(tD_g)$. This follows by the exponential series since powers smaller than $|a-b|$ give zero and the operator norms of $D_g$ and its compressions are at most $3$. Each occupation probability at $a$ in the exterior product equals $\sum_{b\le0}|U_n(t)_{ab}|^2$ over the filled inputs, and the hole probability is the corresponding sum over positive inputs. This follows by projecting an orthonormal list of orbitals onto the mode $a$, or by the determinant formula below.

These facts imply convergence in the partition Hilbert space, locally uniformly in $t$ and uniformly in $g$, to a unit vector $\psi_g(t)$. Indeed embed in any larger interval with the additional left modes filled and the right modes empty. The only omitted moves are across the two boundary links of $I_n$. For the left one a hole at $-2n+1$ is necessary, for the right one a particle at $2n$ is necessary. For each link the resulting norm is at most twice the square root of the corresponding probability. This is exponentially small in $n$ on compact time intervals by (D4). Duhamel's formula for the two finite skew generators gives the Cauchy property uniformly in the larger interval. In particular $\psi_g(t)$ is continuous in $(g,t)$, solves the coefficient equations $\dot\psi_g=J_g\psi_g$ by finite row support, and
$$
      \langle\psi_g(u),\psi_g(t)\rangle
                    =\langle 0|\psi_g(t-u)\rangle .                \tag{D5}
$$
Here $|0\rangle$ denotes the filled step. The equality passes from finite volume.

Let $N_+$ be the number of particles at strictly positive positions. Write $\mathbb P_t$ for probabilities under the squared moduli of $\psi_g(t)$, suppressing $g$. We prove for some absolute $a_*,c_*>0$
$$
 \begin{split}
 \mathbb P_t(N_+\le a_*|t|)&\le C e^{-c_*|t|},\\
 \mathbb P_t(\max(\text{width},\text{height})\ge B)
                        &\le C e^{2v|t|-2B}\quad (B\ge1).
 \end{split}                                                       \tag{D6}
$$
The second bound follows by summing (D4) squared over possible occupations to the right of $B-1$ and holes to the left of $2-B$. In fact the rightmost occupied position is the width and the leftmost hole is one minus the height. These bounds pass to the limit by norm convergence.

For the first bound, let $P_+$ project onto the positive half of $I_n$, and write $V_n$ for the matrix of evolved occupied orbitals. For the finite exterior product,
$$
  \mathbb E_{t,n}e^{-N_+}
    =\det(1-(1-e^{-1})V_n^*P_+V_n)
    \le \exp\big(-(1-e^{-1})\operatorname{tr}V_n^*P_+V_n\big).
$$
This follows by taking the exterior product matrix element of the one-particle multiplier $1-(1-e^{-1})P_+$ and using the Gram determinant. The eigenvalues of the compression are in $[0,1]$. The trace tends by (D4) to
$$
                m(t)=\sum_{a>0,\ b\le0}|U(t)_{ab}|^2 .
$$
Pointwise convergence of the matrix elements follows from the power series. It suffices to show $m(t)\ge c|t|$ for large $|t|$ uniformly, by applying Markov's inequality to $e^{-N_+}$.

Use cells $(2j-1,2j)$, $j\in\mathbb Z$. Denote by $U_r(t)$ the block for cell displacement $r$. Reflection of positions $a\mapsto1-a$ sends $D_g$ to $-D_g$ and so does the sign change $|a\rangle\mapsto(-1)^a|a\rangle$. Their product commutes with the generator and reflects the cell displacement, preserving the Frobenius norm. Hence
$$
     m(t)=\sum_{r>0} r\,\|U_r(t)\|_F^2
         =\tfrac12\sum_r|r|\,\|U_r(t)\|_F^2.
$$
For waves $e^{ikj}$ the symbol and band energies are
$$
 D_g(k)=\begin{pmatrix}0&e^{-ik}-g\\g-e^{ik}&0\end{pmatrix},
      \qquad \pm i E(k),\qquad
 E(k)=\sqrt{1+g^2-2g\cos k}.
$$
Parseval gives
$$
 \sum_r r^2\|U_r(t)\|_F^2
   = \int_{-\pi}^{\pi}\|\partial_k e^{tD_g(k)}\|_F^2\,\frac{dk}{2\pi}
   \ge c t^2 .
$$
Indeed on $[\pi/3,2\pi/3]$ the diagonal entries of the derivative in an instantaneous orthonormal eigenbasis are the derivatives of $e^{\pm itE(k)}$, and $|E'(k)|$ is bounded below there. The estimate avoids the possible band touching at zero. The contribution from $|r|>C_0|t|$ is exponentially small at large times for $C_0$ large by (D4). On the remaining set $r^2\le C_0 |t|\,|r|$, proving the desired first-moment bound. This completes (D6).

### 3. Time-integrated test and spatial truncation

Define a formal vector coefficientwise by
$$
                  V_g=\int_{\mathbb R} e^{i\omega t}\psi_g(t)\,dt .
$$
Every finite projection is absolutely integrable since $N_+$ on that finite set is bounded, so (D6) gives exponential decay at large times. Integration by parts in each row proves $(J_g+i\omega)V_g=0$ coefficientwise. Also
$$
    \left\|\int_{-T}^T e^{i\omega t}\psi_g(t)\,dt\right\|^2
                 \le C T .                                        \tag{D7}
$$
Use (D5) for the double integral of the squared norm. The absolute value of the overlap is at most $C e^{-c|t-u|}$, since the filled step has $N_+=0$ and (D6) applies to its coefficient.

For the same $a(S)=\max(\text{width},\text{height})$ and $Q=q^{-j}$ as before,
$$
   \|1_{\{a\le3L\}}V_g\|\le C\sqrt L,\qquad
   \|Q\,1_{\{L/4\le a\le3L\}}V_g\|
                 \le C\sqrt L\,e^{-c_1\eta L} \qquad(L\ge8).        \tag{D8}
$$
Indeed $a\le3L$ implies $N_+\le3L$. For $|t|>4L/a_*$ the projection onto this set has exponentially decaying norm by (D6). On the remaining time interval use (D7) before projecting. This proves the first bound regardless of the total number of boxes in a partition. For the second, width $\ge bL$ supplies the factor $q^{-bL/2}$ with $b>0$ to be fixed. When the width is $< bL$ and $a\ge L/4$, split the integral at $|t|=b'L$. Take $b'$ small enough that the second line of (D6) gives exponential decay in $L$ on the inner time interval. On the outer interval, $N_+\le\text{width}< bL$ permits the first line of (D6) as long as $b<a_* b'$. The integrated error is exponentially small in $L$. This proves (D8).

### 4. The overlap does not vanish

The pairing with $f$ on the single rows is absolutely convergent and continuous jointly in $g,q$ near $(1,1)$ for either sign of $\omega$, including $q=1$ from the right. To see this, $|f_{(n)}|$ is uniformly bounded there. Every single row has $N_+\le1$. For $n\le C_2(1+|t|)$ the sum of absolute values of the corresponding coefficients of $\psi_g(t)$ is bounded by $C\sqrt{1+|t|}\, e^{-c|t|}$ by Cauchy–Schwarz and (D6), enlarging the constant at bounded times. For larger $n$ the absolute value of each coefficient is at most $C e^{v|t|-n}$ by the second line of (D6). Choose $C_2>v+1$ to get an integrable bound for the sum. This proves the claim by continuity at finite times and dominated convergence.

At $g=1$ use the oscillator basis $e_m$ of §4 of [proof.md](proof.md). One has
$$
    \psi_1(t)= e^{-t^2/2}\sum_{m\ge0}\frac{t^m}{\sqrt{m!}} e_m .
$$
The right side starts at $|0\rangle$ and differentiation using the oscillator recurrence gives its evolution under $J$. To justify the identification in norm, project the series to $P_{2n}$ and compare to the finite evolution. The only discarded terms that can affect the projected equation have $m\ge2n$. Their contribution tends uniformly to zero on compact times, since $J$ from level $m$ has norm at most $C(m+1)$ by row and column sums. The finite skew evolution thus gives the identity by Duhamel's formula.

For $g=q=1$, $\omega=2\sigma$ and $f_{(n)}=-(i\sigma)^n$. The single-row coefficient of $e_n$ equals $1/\sqrt{n!}$. Therefore
$$
 \langle V_1,f\rangle =
       -\int_{\mathbb R} e^{-i\omega t-t^2/2+i\sigma t}\,dt
                 =-\sqrt{2\pi/e}.
$$
By continuity, reducing $\eta_0$ if needed, $|\langle V_g,f\rangle|$ is bounded below by an absolute positive constant throughout the stated region.

### 5. Conclusion

Use the dyadic cutoffs of §5 of [proof.md](proof.md). Bound (D8) supplies the required estimates on $Q\chi_L V_g$ and $Q[J_g,\phi_L]V_g$, since the nonzero hopping coefficients have absolute values at most $3/2$. The same difference-of-depth summation is valid by (D3), the unchanged two depth bounds and the absolute convergence just proved. In particular the terminal scale goes to infinity at fixed $h>0$ before using the uniform bound. This gives
$$
  |Y\langle V_g,f\rangle|
     \le C\left(\frac{\epsilon}{h\sqrt\eta}
        +\frac{\beta^2}{h\eta^{3/2}}+\frac{\beta}{\eta^{5/2}}\right)
     \le C'\rho .
$$
The lower bound from (D2) and §4 contradicts this for sufficiently small absolute $\rho$. This proves (D1), and the one-sided shell and finite-interval conclusions follow exactly as after (14).

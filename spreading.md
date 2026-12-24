# Endpoint growth in real time

We give a dynamical consequence of the frequency estimates. In particular there is a conclusion at **every** $gh\ne0$, even away from the neighborhood of the free critical point. It gives a lower bound on small propagating tails, without claiming a positive limiting fraction of the mass there.

Let $A$ be any nonzero centered local operator, possibly complex. Write $a_S(t)$ for the Pauli coefficients of $\tau_t(A)$ and $R(S)$ for the right endpoint of a nonempty string. Define
$$
          y_q(t)=\sum_{S\ne I}q^{2R(S)}|a_S(t)|^2,\qquad q>1.
$$
Suppose that, for **every** $p\ge q$, there is $c_p>0$ such that
$$
  \|p^R(K-i\lambda)B\|\ge c_p\|p^R B\|
          \qquad(\lambda\in\mathbb R,\ B\text{ centered local}).     \tag{G1}
$$
Then
$$
         \liminf_{t\to+\infty}\frac{\log y_q(\pm t)}{t}
                                  \ \ge\ 4 c_q .                    \tag{G2}
$$
The two signs each satisfy the bound. There is also the reflected result with $R$ equal to the negative of the left endpoint. Thus for $0<v<2c_q/\log q$ and each $p>q$, putting $u=\log q/\log p$ and $b_p=p-p^{-1}$,
$$
  \liminf_{t\to+\infty}\frac1t
        \log\sum_{R(S)>vt}|a_S(\pm t)|^2
                 \ \ge\ -\frac{2u b_p-4c_q}{1-u}.                 \tag{G3}
$$
In particular at all sufficiently large times, the weight past either of two linearly receding cuts has at least an exponential lower bound. This estimate allows that weight to tend to zero. It gives neither relaxation nor a nonzero memory.

The hypothesis holds at every $gh\ne0$ for all sufficiently large $q$ by [Bai, #6847, (1)–(2)](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md). Near $(|g|,|h|)=(1,0)$ it holds already at the [small endpoint weights](dimer.md) by [the compact-interval argument](bridge.md), with the constant of (D1) at those weights. Decrease the small-parameter neighborhood to meet all three estimates. The estimate at the particular weight $q$ supplies the growth rate. The other weights in the ray will exclude the possibility of a decaying orbit.

## 1. An inequality in time

For any $p>1$ and real $s,t$ we have
$$
                 y_p(t)\le e^{2b_p|t-s|}y_p(s).                    \tag{G4}
$$
Indeed work first with open dynamics on $[-m,m]$ containing the support of $A$ and put $K_m=[H_m,\cdot]/(2i)$. In the evolution generator $-2p^R K_m p^{-R}$ only the terms changing $R$ contribute to its Hermitian part. The raising part of $K_m$ is a contraction from the transverse endpoint sector to the $Z$ endpoint sector, by (3) of [the endpoint calculation](proof.md). The lowering part is its negative adjoint. Hence the Hermitian part of the evolution generator has norm at most $b_p$. This gives (G4) in finite volume. The open evolution converges in trace norm of order two for local initial data by the norm convergence in the question. It converges also with the endpoint weight on bounded time intervals. In fact (G4) from time zero at any larger weight gives uniform smallness of the positive endpoint tails, and the weight is bounded on every remaining left half-line. This proves (G4) in infinite volume.

For every compactly supported real Lipschitz function $\chi$ on the time line and $p$ satisfying (G1),
$$
      4 c_p^2\int \chi^2 y_p\ \le\ \int |\chi'|^2 y_p .            \tag{G5}
$$
Apply (G1) to the time Fourier transform of $\chi(t)\tau^{[-m,m]}_t(A)$ at each frequency, using Plancherel with $\partial_t+2K$. This is a local test and $K$ here is the full generator divided as in [proof.md](proof.md). In addition to the time derivative of $\chi$ there are just the two boundary commutators from $K-K_m$. For the left edge use the following truncation. Restrict first to right endpoint at most $J$, where its norm is at most $p^J$ times the norm touching the left edge. The latter vanishes by ordinary norm convergence and the square summability of the infinite-volume coefficients. The left crossing adds a site on the left and preserves the right endpoint. The remaining part, and the right crossing, vanish by the uniform right-tail bound from (G4) at a larger weight, allowing a factor $p$ to extend the endpoint by one. Both crossing maps are signed partial permutations. Dominated convergence on the support of $\chi$ proves (G5).

## 2. Integrable or growing

Fix $p$ and consider positive times. If $\int_0^\infty y_p<\infty$, (G5) gives
$$
                     \int_0^\infty e^{2a t} y_p(t)\,dt<\infty
                                \qquad(0<a<2c_p).                  \tag{G6}
$$
Use a cutoff rising from zero at time zero to one at time one, equal to one thereafter, times $\exp(a\min(t,T))$ with $T>1$. One may first impose a unit-width terminal cutoff and let its location tend to infinity at fixed $T$ by integrability. On $[1,\infty)$ the derivative term costs at most $a^2$ times the weighted integral there. Absorb it and send $T$ to infinity. By (G4) this implies pointwise $y_p(t)\le C e^{-2at}$ at $t\ge1$ by integration over the next unit interval.

If instead $\int_0^\infty y_p=\infty$, then $\int_1^\infty e^{-2at}y_p(t)\,dt=\infty$ for every $0<a<2c_p$. Indeed if the latter were finite, use the same initial ramp and a factor $\exp[-a(t-T)_+]$. A terminal cutoff can again be removed, this time using the supposed integrability with decaying weight. Absorbing the derivative beyond $T$ would bound the integral on $[1,T]$ uniformly, a contradiction. Now use in (G5) the initial ramp multiplied by $e^{-at}$ and a final ramp down from one to zero over $[T,T+1]$. We obtain
$$
   (4c_p^2-a^2)\int_1^T e^{-2at}y_p(t)\,dt
                        \le C_{a,p,A}+C_{a,p}e^{-2aT} y_p(T)
$$
by (G4). Hence the last weighted value tends to infinity. Send $a$ up to $2c_p$ to obtain (G2) at $p$ in this second case.

## 3. Excluding the integrable option on the entire ray

The two cases above are open relative to $[q,\infty)$. Indeed for fixed $p$ in the integrable case, interpolate between its exponential decay and (G4) at two surrounding fixed positive weights greater than one, one on either side. Hölder gives decay throughout a neighborhood. If $p$ is in the growing case and arbitrarily close weights $p'$ are in the integrable case, interpolate between $p'$ and a fixed weight on the opposite side of $p$. More explicitly, take a subsequence approaching from one side and write $\log p=(1-r)\log p'+r\log p''$ with $r\to0$. Then
$$
      \limsup_{t\to\infty}t^{-1}\log y_p(t)\le 2r b_{p''}.
$$
This contradicts the strictly positive lower rate at $p$. Thus connectedness forces the same alternative throughout.

For fixed couplings and sufficiently large $p$ one may take $c_p\ge C_{g,h}/p$. Here we use the explicit proof of [Bai's bound](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md) in positive coupling conventions. Its three strict conditions hold for all large weights. In the lower bound for $2(g+p^{-1})F$ there, the coefficient on $X^2$ tends to infinity and the coefficient on $Y^2$ tends to $2h^2>0$. Thus the auxiliary $L$ in that proof stays bounded and $w^2=X^2+Y^2\le L\epsilon$ for normalized residual $\epsilon$, where we use $w$ only in this paragraph. Before weakening to a bound involving $\sqrt\epsilon$, the inequality for $F_2$ in that proof gives
$$
          g-p^{-1}\le(p+2g)w^2+(h+1)w+2\epsilon.
$$
Use $(h+1)w\le g/4+(h+1)^2L\epsilon/g$. For $p$ large the resulting left side is at least $g/2$ after absorbing $g/4$, and the right side is at most $C'_{g,h} p\epsilon$. This proves the claimed inverse-polynomial estimate.

Let $R_0$ be the rightmost occupied site of the initial local operator. If all the positive-time integrals were finite, take a ramp from zero to one in time $1/p$, stay at one and remove the terminal cutoff in (G5). By (G4),
$$
     \int_{1/p}^\infty y_p(t)\,dt
          \le C_{g,h}'' p^3 y_p(0)
          \le C_{g,h,A} p^{2R_0+3}.
$$
On any compact subinterval of positive times the squared mass on $R(S)\ge R_0+2$ would therefore have integral $O(p^{-1})$. Letting $p\to\infty$, continuity forces this mass to vanish identically.

This is impossible. The local generator has every fixed derivative at zero on local polynomials, with derivatives of the evolution given there by powers of $-2K$. If some initial coefficient at $R_0$ ends in $X$ or $Y$, three actions of $K$ reach $R_0+2$. They must extend once, rotate the resulting $Z$ by the transverse field, and extend once more. This is a signed injective map on those words with coefficient of modulus $|g|$, with no other contribution at this order. If all the words at $R_0$ end in $Z$, first rotate this letter by the transverse field. Four actions now give a nonzero component of modulus factor $g^2$, again with a unique shortest sequence. An interior bond removing a terminal $Z$ would decrease the endpoint, so it cannot make such a shortest path. No shorter initial endpoint can reach the same site at this order. This excludes the integrable alternative.

The entire proof applies to $y_p(-t)$ by changing the cutoff in (G5) and the sign of the time derivatives. Reflection of the chain gives the left statement. Finally for $p>q$ the portion of $y_q(t)$ with $R(S)\le vt$ is at most $q^{2vt}\|A\|^2$. The remaining portion is bounded above by $y_p(t)^u$ times the unweighted tail mass to power $1-u$, by Hölder. Equations (G2) and (G4) prove (G3) and its negative-time version.

## 4. A local commutator on every distant site

One can sharpen the argument to a lower estimate with a fixed prefactor at the exponent in (G2). The integral of $y_q$ on positive times is infinite. Fix the initial unit ramp and then leave the test equal to one until $T_0>1$, chosen so that
$$
          4c_q^2\int_1^{T_0} y_q(t)\,dt > 1+\int_0^1 y_q(t)\,dt .
$$
For $T>T_0$ continue the cutoff by $e^{-2c_q(t-T_0)}$ up to $T$, and decrease linearly from that value to zero on $[T,T+1]$. On the exponential piece the two integrands in (G5) are equal. Consequently by (G4)
$$
          1\le e^{-4c_q(T-T_0)}\int_T^{T+1}y_q(t)\,dt
                  \le e^{2b_q-4c_q(T-T_0)}y_q(T).
$$
Thus for each $0<v<2c_q/\log q$ and $p>q$ the argument of (G3) gives constants $C>0,T_1$ with
$$
    \sum_{R(S)>vT}|a_S(\pm T)|^2
             \ \ge C e^{-\Gamma T},\qquad
    \Gamma=\frac{2u b_p-4c_q}{1-u},\qquad T\ge T_1.                 \tag{G7}
$$
This exponent is positive since (G4) implies $2c_q\le b_q$ and $(p-p^{-1})/\log p$ is strictly increasing on $p>1$.

For each sufficiently large positive integer $r$ take $T=r/v$. Set $P_{>r}$ equal to the orthogonal projection onto strings with endpoint $>r$. For $B(t)=\tau_{\pm t}(A)$ we have
$$
 \|P_{>r}B(T)\|\le \|P_{>r}B(s)\|+
                     \int_s^T\|[B(t),Z_r]\|\,dt
                    \qquad(0\le s\le T).
$$
Indeed in finite volume the compression of the time generator to $P_{>r}$ is skew Hermitian. Its forcing from the complement comes only from endpoint $r$ with an $X$ or $Y$ letter, by the raising part of the crossing bond. Its norm is twice the norm of that transverse component. The squared commutator norm with $Z_r$ is four times the entire squared mass on strings with $X$ or $Y$ at $r$, because multiplication by a fixed Pauli preserves orthogonality. This bounds the forcing. Variation of constants followed by the norm limit proves the inequality.

Choose $p'>1$ sufficiently large and then $0<\nu<1/v$ so small that $2\log p'-2 b_{p'}\nu>\Gamma/v$. Equation (G4) implies
$$
       \|P_{>r} B(\nu r)\|^2
             \le y_{p'}(0)\exp[-(2\log p'-2 b_{p'}\nu)r]
             \le (C/4)e^{-\Gamma r/v}
$$
for all large $r$. By Cauchy–Schwarz and (G7),
$$
    \int_{\nu r}^{r/v}\|[\tau_{\pm t}(A),Z_r]\|^2\,dt
            \ \ge\ \frac{C v}{4r}\,e^{-\Gamma r/v} .              \tag{G8}
$$
The same result holds at the site $-r$ by reflection, decreasing $C$ and increasing the threshold if necessary. Thus **each distant site** has a nonzero integrated squared commutator with one prescribed Pauli observable on a time interval whose two endpoints are proportional to its distance. This does not give a lower bound at a prescribed individual time on that particular site.

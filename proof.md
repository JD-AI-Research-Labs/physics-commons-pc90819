# An arbitrarily small endpoint tilt near the critical transverse Ising point

We work on the infinite chain of [PC-90819](https://github.com/OpenRSI-Foundation/physics-commons/issues/6407). This is a partial result towards Milestone 1. We use the weighted endpoint method of [Xinyi Bai, #6847](https://github.com/OpenRSI-Foundation/physics-commons/issues/6847), in particular the three identities in the [pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md). The analytic conditions there require $qg>\sqrt{3/2}$ in positive coupling conventions. The new estimate permits $q$ arbitrarily close to one in a region approaching $(g,h)=(1,0)$. Its extra ingredient is a resonant test on the first-order defect in a long string of $X$ letters.

On Pauli polynomials write $K=[H_{g,h},\cdot]/(2i)$ and give each nonempty string the weight $q^R$, where $R$ is its rightmost occupied site. All norms are the normalized trace Hilbert norm or the corresponding coefficient $\ell^2$ norm. On-site rotations reduce matters to $g,h>0$.

**Theorem.** There are absolute constants $\rho,\eta_0>0$ such that if
$$
  0<\eta<\eta_0,\qquad q=1+\eta,\qquad
  h>0,\qquad \Delta=h+\gamma\le\rho\,\eta^{7/2},
  \qquad \gamma=|g-1| ,
$$
then, for every centered local $A$ and real $\lambda$,
$$
  \|q^R(K-i\lambda)A\|\ \ge\ c\|q^R A\|,\qquad
  c=\rho\min\left\{h\eta^{5/2},\frac{h^2\eta^6}{\gamma^2}\right\}. \tag{1}
$$
Omit the second alternative when $\gamma=0$. Thus $c\ge h^2/\eta$ (taking $\rho\le1$), and at $g=1$ the bound is linear in $h$ at fixed $\eta$.

In particular, for all sufficiently small $\Delta=|h|+\big||g|-1\big|$ with $h\ne0$, Milestone 1 holds for every rate
$$
     \mu\ge \log\big(1+(\Delta/\rho)^{2/7}\big).
                                                                    \tag{2}
$$
A simpler sufficient rate is $\mu\ge\log(1+\Delta^{1/4})$ for sufficiently small $\Delta$. This reaches arbitrarily small prescribed rates by varying the parameters. It leaves slower exponential decay at **each fixed** parameter pair open, as well as Milestone 2 and the full relaxation question. The constants are existential. The proof does not give a practical numerical parameter range.

### 1. Near equality in the endpoint identities

Here and below $C$ denotes absolute constants independent of $\lambda$, $\eta$, the couplings in the theorem and the support of $A$. Take $\rho\le1$ and $\eta$ sufficiently small. We will choose $\rho$ small at the end, with only absolute constants in our estimates. Suppose there is a vector $\psi=q^R A$ with $\|\psi\|=1$ and residual
$$
         \epsilon=\|q^R(K-i\lambda)A\|\le c .
$$
We follow Bai's notation, with $\psi=(x,y,z)$ according to the final Pauli letter. Each component is indexed by the endpoint $j$ and its word at $j-1,j-2,\ldots$, eventually the identity $i$. The isometry $W_s$ increments $j$ and prefixes the letter $s$ to the word. The four ranges are orthogonal and sum to the whole space. Put
$$
 \begin{split}
 N&=W_zW_i^*+W_iW_z^*,\qquad B=h+N,\qquad
 P=W_xW_x^*+W_yW_y^*,\\
 \xi&=W_y x-W_x y,\qquad
 D=\|\xi-y\|,\quad w=\|(1-P)z\|,\quad v=\|Pz+W_xz\| .
 \end{split}
$$
Write $T$ for $K$ on the open half-chain of the word, minus $i\lambda$. It is skew symmetric on finite vectors. With the convention $\langle u,v\rangle$ antilinear in $u$, the endpoint equations are
$$
 (a,b,c')=
 \big(Tx-By-q^{-1}W_y^*z,\ Ty+Bx-gz+q^{-1}W_x^*z,\
                  Tz+gy+q\xi\big),\quad \|(a,b,c')\|=\epsilon.  \tag{3}
$$
For example an exterior $ZZ$ creates a new $Z$ endpoint from $X$ or $Y$, and an interior $ZZ$ toggles $i,z$ on the nearest word letter when the endpoint is transverse. We use the following two consequences of Bai's $F_1+F_2$ and $F_3$ (before the final square completion there). With $X=\|x\|$,
$$
 \begin{split}
 &(q+g)X^2+(g+q^{-1})w^2-2(g+1)Xw+
       (q-g)D^2+(g-q^{-1})v^2
       \le 2h\operatorname{Re}\langle x,z\rangle+C\epsilon ,\\
 &(g+q^{-1})\operatorname{Re}\langle x,z\rangle
       \le (1+h)X^2+D^2+q^{-1}v+C\epsilon .
 \end{split}                                                     \tag{4}
$$
For clarity, the first pairing takes the real part of
$\langle \xi,c'\rangle+\langle W_y a-W_x b,z\rangle-\langle z,b\rangle-\langle y,c'\rangle$,
then doubles it. The terms involving $T$ cancel by
$[T,W_x]=W_yB$ and $[T,W_y]=-W_xB+g W_z$. Use
$2(\|\xi\|^2-\operatorname{Re}\langle\xi,y\rangle)=X^2+D^2$ and $2(\|z\|^2+\operatorname{Re}\langle W_xz,z\rangle)=w^2+v^2$.
The second pairing is $\operatorname{Re}(\langle x,b\rangle+\langle y,a\rangle)$, using $\|(1-P)y\|\le D$ and dropping $-h\|y\|^2$ from the upper bound.

The determinant of the $(X,w)$ form is $g(q+q^{-1}-2)\gtrsim\eta^2$ and its trace is bounded. Both remaining coefficients are at least $\eta/2$. Apply the second estimate to the first, absorbing $Ch(X^2+D^2)$ and bounding $Chv$ by $\eta v^2/4+C h^2/\eta$. Thus
$$
   X+w\le C\alpha,\qquad D+v\le C\beta,\qquad
   \beta=\sqrt{(\epsilon+h^2/\eta)/\eta},\qquad \alpha=\beta/\sqrt\eta .
$$
In particular $\beta^2\le2\rho h\eta^{3/2}$ and $\beta\le\sqrt2\rho\eta^{5/2}$. For $\gamma>0$ we also have $\beta^2\le2\rho h^2\eta^5/\gamma^2$, even when $h$ is much smaller than $\gamma$.

We refine the prefix estimate before choosing our test vector. Each of $(1+W_x)y$ and $(1+W_x)z$ is the sum of a vector of norm $O(\alpha)$ orthogonal to the range of $W_x$ and an error of norm $O(\beta)$. These decompositions are
$$
   (1+W_x)y=W_yx+(y-\xi),\qquad
   (1+W_x)z=(1-P)z+(Pz+W_xz).
$$
For $u=y,z$ and $r\ge1$ it follows that
$$
  \|u-(-W_x)^r u\|\le C\left(\sqrt r\,\alpha+r\beta\right).          \tag{5}
$$
Indeed expand by summing $(-W_x)^a(1+W_x)u$ for $0\le a<r$. The translates of the first vector are mutually orthogonal since the first non-$x$ letter is at position $a+1$. Sum the errors by the triangle inequality. In particular at $r\ge\eta^{-1}$ the right side is at most $Cr\beta$.

Let $a_0=1+q^{-1}$ and $b_0=1+q$. From (3)
$$
      Ty=a_0 z-Nx+O(\beta+\gamma),\qquad
      Tz=-b_0 y+O(\beta+\gamma),
$$
using $\|W_x^*z+z\|\le v$. Choose a sign $\sigma=\pm1$ with $y-i a_0z/\omega$ of norm bounded below, where $\omega=\sigma\sqrt{a_0 b_0}$. This is possible by averaging the squared norms over both signs. Let $\Omega_0$ be that combination normalized. We use its average
$$
        \Omega=\frac1{b_*}\sum_{a=0}^{b_*-1}(-W_x)^a\Omega_0,
                 \qquad b_*=\lceil1/\eta\rceil .
$$
Put $Y=\langle\Omega,y\rangle$, $Z=\langle\Omega,z\rangle$. Then
$$
 \begin{split}
 \|\Omega\|&\le1,\quad \|(1+W_x)\Omega\|\le C\beta,\quad
                       \|(T-i\omega)\Omega\|\le C(\beta+\gamma),\\
 Z&=i\sigma\sqrt q\,Y+O(\beta+\gamma),\qquad |Y|\ge c_0>0 .
 \end{split}                                                     \tag{6}
$$
To check the first difference bound, apply (5) at $r=b_*$ and divide by $b_*$ after telescoping. Also $\|\Omega-\Omega_0\|\le C b_*\beta=o(1)$ by (5).
For the $T$ estimate first average $(T-i\omega)\Omega_0$. The part proportional to $Nx$ costs $O(\alpha/\sqrt{b_*})$ by orthogonality of its translates. The rest costs $O(\beta+\gamma)$. For the commutator terms use
$$
 [T,W_x^a]\Omega_0=\sum_{m=0}^{a-1}
            W_x^m W_y(h+N)W_x^{a-1-m}\Omega_0 .
$$
The $h$ terms for a fixed $a$ are orthogonal, of combined norm at most $\sqrt a\,h$. Only $m=a-1$ survives for $N$, since $NW_x=0$. These surviving terms are orthogonal for distinct $a$, and $\|N\Omega_0\|\le C\alpha$ by (5) at $r=1$. The averaged cost is therefore at most $C(\sqrt{b_*}\,h+\alpha/\sqrt{b_*})\le C\beta$. Finally $\langle\Omega,Ty\rangle=i\omega Y+O(\beta+\gamma)$. Here $\langle\Omega,Nx\rangle=O(\beta)$ since $\|N\Omega\|\le\|(1+W_x)\Omega\|$. This proves the relation for $Z$. Together with $\langle\Omega,\Omega_0\rangle=1+o(1)$ it gives the lower bound on $|Y|$. No estimate of $\|T\|$ was used.

### 2. A finite portion of a filled half-line

We describe the test space and then show how it occurs in (3). Its orthonormal basis consists of occupation sets of integers differing from the filled step $\{k\le0\}$ by finitely many particles and equally many holes. Equivalently, a partition $\lambda_1\ge\lambda_2\ge\cdots\ge0$, eventually zero, gives the occupied positions $1-j+\lambda_j$ for $j=1,2,\ldots$. In this and the following sections we use $\lambda_j$ only for the parts of a partition, independently of the real frequency in $T$. Size $m=\sum_j\lambda_j$ is the level, the largest part is the width and the number of positive parts is the height. Denote the empty partition by $|0\rangle$ and a single row of length $n$ by $|(n)\rangle$, including $|(0)\rangle=|0\rangle$.

Let $U$ move any one occupied position to the right by one if the destination is empty, summing the results with coefficient one. This adds one box to the partition. Its transpose $U^*$ removes one box. We need
$$
                  J=U-U^* .                                      \tag{7}
$$
The following Pauli realization fixes all signs. Take an integer cut $l<0$ well to the left of the modified sites. Label site $j$ by Majorana positions $2j-1,2j$, in that order. On a sufficiently large finite interval $[l+1,b]$ write
$$
 c_{2j-1}=Y_j\prod_{k=j+1}^b X_k,\qquad
 c_{2j}=Z_j\prod_{k=j+1}^b X_k .
$$
Here $X_j,Y_j,Z_j$ denote Pauli matrices. These Majoranas anticommute at distinct positions, square to one, and the free Hamiltonian ($g=1,h=0$) there equals $-i\sum_a c_a c_{a+1}$, the sum internal to the interval. Its commutator divided by $2i$ sends $c_a$ to $c_{a+1}-c_{a-1}$ with absent boundary terms omitted.

For a partition $S$ with all changes inside the interval form $\Gamma_S=(-i)^{-l}\prod_{a\ {\rm occupied}}c_a$, using only the interval positions in increasing order. There are $-2l$ such positions. Each $\Gamma_S$ is a real sign $\sigma_S$ times an unsigned Pauli word $s$. In particular $\Gamma_0=X_{l+1}\cdots X_0$. Extending the interval to the left by one site prefixes $X$ with the sign unchanged. Extending to the right appends identities. Distinct occupations give distinct unsigned words, as can be read from left to right, or from the Pauli basis of Majorana products. The free commutator acts by (7) on these signed words away from the cuts. Moves into occupied positions cancel in adjacent pairs by the product rule. Each $g-1$ correction acts by $\gamma$ in absolute value on moves along the on-site links only.

The right endpoint $j$ is $\lceil\lambda_1/2\rceil\ge0$. If its letter is $y$ or $z$, its prefix word to the left contains a deviation from the all-$x$ prefix. Indeed the parity of the number of $y,z$ letters is even since the occupied count is even. The single-row words for $j\ge1$ are
$$
 \Gamma_{(2j-1)}=\Big(\prod_{k=l+1}^{-1} X_k\Big)Y_0X_1\cdots X_{j-1}Z_j,\qquad
 \Gamma_{(2j)}=-\Big(\prod_{k=l+1}^{-1} X_k\Big)Y_0X_1\cdots X_{j-1}Y_j . \tag{8}
$$
They follow by replacing $c_0$ with $c_{2j-1}$ or $c_{2j}$ in the filled step.

### 3. Projecting the equations

Fix an integer $W\ge 4/\eta$, put $k=W+8$ and let $P_W$ project onto the partitions of width and height at most $W$. Every such partition and each of its neighbors in (7) have identical filled occupations far enough to the left. For $S$ in $P_{W+1}$ with right endpoint $j$, take
$$
                          l=j-k-1 .
$$
Thus the prefix has the **same depth $k$ from the right** for every partition. This cut works since $j\le\lceil(W+1)/2\rceil$ and all Majorana positions $\le-(W+1)$ are occupied. The first several letters on the left are $X$ even if the depth is changed by one.

For an unsigned word $s$ on $[l+1,j]$ ending in a nonidentity letter define
$$
 E_s\nu=\text{insertion of } W_{s_{j-1}}\cdots W_{s_{l+1}}\nu
                    \text{ in component }s_j .
$$
Here $j$ is an **auxiliary** site coordinate. The increments built into each $W_s$ handle the actual right-endpoint index of the vector $\nu$. For each partition $S$ in $P_{W+1}$ use its sign and word from §2 and set
$$
        d_S=\frac{(-1)^{l+1}\sigma_S}{h q^j}
                                \langle E_s\Omega,\psi\rangle .   \tag{9}
$$
Set $d_S=0$ elsewhere and denote the vector also by $d^{[W]}$ to record the depth. The sign $(-1)^{l+1}$ compensates the alternating left tail. With $Q$ the diagonal multiplier $q^{-j}$ on partitions we show that
$$
 \begin{split}
 \|Q^{-1}d^{[W]}\|&\le C W\beta/h,\\
 \|Q^{-1}P_W[(J+i\omega)d^{[W]}+F]\|&\le C\left(
    \frac{\epsilon+W\beta^2+W^2\gamma\beta}{h}
                     +W^2\beta+\sqrt W\gamma\right),\\
 \|Q^{-1}P_W(d^{[W]}-d^{[2W]})\|&\le C W^2\beta^2/h,\\
 F&=-Y\sum_{n\ge0}\zeta^n |(n)\rangle,\qquad
                   \zeta=i\sigma/\sqrt q .
 \end{split}                                                       \tag{10}
$$
The inverse weight here acts only on finite sets.

**Orthogonality and smallness.** At fixed depth the different words $s$ give orthogonal insertion ranges. In particular *all* the words in (9) are different as relative words, even across different auxiliary endpoints. From the word of $k+1$ letters one reconstructs the Majorana subset in that interval in relative coordinates. Its count $-2l=2(k+1-j)$ recovers $j$ and hence the partition. This observation works at depths $k\pm1$ too.

Call a relative word exceptional if it ends in $y$ or $z$ with a pure $x$ prefix. No word from (9) is exceptional by parity. For any collection of distinct nonexceptional words of a common depth $r\in\{k-1,k,k+1\}$, and any common $\nu$,
$$
      \left(\sum_s|\langle E_s\nu,\psi\rangle|^2\right)^{1/2}
                         \le C W\beta\|\nu\| .                  \tag{11}
$$
Indeed $x$ is already small. For $u=y,z$ the projection off the pure $x$ prefix has norm bounded by $\|u-(-W_x)^r u\|\le C r\beta$ by (5). This and orthogonality prove (11), whence the first line of (10). For the third line of (10) the deeper word on the same partition has $W$ additional leftmost $X$ letters and the adjusted sign. Apply (11) at the shorter depth with $\nu=\Omega-(-W_x)^W\Omega$, of norm at most $C W\beta$ by (6).

**Free part.** Pair $q^R(K-i\lambda)q^{-R}\psi$ with the tests in (9), including their factors, and multiply each resulting row by $q^j$ for the second line of (10). The resulting vector on $P_W$ has norm at most $\epsilon/h$ by orthogonality. Move the operator onto the tests using the formal adjoint $-q^{-R}(K-i\lambda)q^R$. On the word left of the inserted letters this contributes $-T\Omega$ in place of $\Omega$, giving $Q^{-1}i\omega d$ by antilinearity up to $C W\beta(\beta+\gamma)/h$ by (6) and (11). The crossing bond there turns the leftmost inserted $X$ into $Y$ and acts by $N$ on $\Omega$. Since $\|N\Omega\|\le C\beta$ by (6), this costs at most $C W\beta^2/h$. Indeed the modified words are still distinct and nonexceptional, since the non-$x$ letter created is in the prefix.

The remaining free terms are exactly the moves in (7). Before multiplying the row by $q^j$, for a move from a test at endpoint $j$ to one at $j'$, the adjoint weighting contributes $q^{j-j'}$, taking the prefactor $q^{-j}$ to $q^{-j'}$. After multiplying the row by $q^j$ the relative factor is bounded by $q$. These moves leave a nonempty inserted word, and exterior $ZZ$ terms can only extend it by one or undo that extension. The minus sign of the adjoint and the signed Pauli formulas give the row of $J$ because $J$ is real and skew symmetric.

A move keeping $j$ fixed needs no further change. A move changing $j$ by one keeps the old left cut, giving a depth $k+1$ or $k-1$ before readjustment. At the two depths the same signed Pauli word differs by one extra $X$ on the left, while $(-1)^{l+1}$ changes sign. The mismatch is therefore insertion of $(1+W_x)\Omega$ in the shorter word, times a sign. For each of the two move directions the shorter words are distinct and nonexceptional. In fact changing endpoint means crossing the link between the two adjacent sites at the edge, so the reverse move is unique at the new endpoint. Thus the total mismatch costs at most $C W\beta^2/h$ by (6) and (11). The $g-1$ perturbation acts along on-site links only, with unchanged endpoint. Its matrix norm between these finite sets of partitions is bounded by $C W\gamma$ from row and column sums. Its effect on $Q^{-1}d$ is at most $C W^2\gamma\beta/h$.

**Longitudinal field.** Each term on the inserted letters rotates $x\leftrightarrow y$ with signs, preserving the endpoint. For a fixed position relative to the endpoint this signed partial permutation is injective where nonzero. Its outputs other than exceptional words therefore cost $C W\beta$ by (11), as the factor $h$ cancels. Summing over the positions gives $C W^2\beta$.

To compute the exceptional contribution, act in the forward direction on a pure $x$ prefix with endpoint $y$ or $z$. Rotation of the $y$ endpoint gives $-x$ and hence only the step $j=0$. Rotation in the prefix turns one $x$ at site $t<j$ into $y$. Its occupied positions are a filled set through $2t-1$ and one additional position at site $j$, by the same Pauli multiplication as (8) shifted by $t$. Thus equal particle and hole counts relative to the step require $t=0$. These outputs are exactly (8).
For such an input the pure prefix coefficient, multiplied by $(-1)^{l+1}$, equals $(-1)^jY$ or $(-1)^j Z$ up to $C W\beta$, by telescoping (6). Before undoing the weight $q^{-j}$, the step receives $-Y$, row $2j-1$ receives $(-1)^j q^{-j} Z$, and row $2j$ receives $-(-1)^j q^{-j}Y$ to this accuracy. By (6) the result after undoing the weight is $Q^{-1}P_WF$ up to a total error at most $C\sqrt W(W\beta+\gamma)$. This proves (10).

### 4. A resonant test vector

We give details of the oscillator calculation to keep the size and cutoff estimates explicit. On the finite span of the partition basis,
$$
            U^*U-UU^*=1 .
$$
Indeed, distinct partitions of equal size have a common upper neighbor exactly when they have a common lower neighbor, with the two neighbors then given by union and intersection of their diagrams. On the diagonal there is one more addable than removable corner. Consequently the vectors
$$
      e_m=U^m|0\rangle/\sqrt{m!},\qquad m=0,1,\ldots,
$$
are orthonormal, and $Je_m=\sqrt{m+1}\,e_{m+1}-\sqrt m\, e_{m-1}$, the last term omitted at zero. The coefficient of $S$ in $e_m$ is $f_S/\sqrt{m!}$ where $f_S$ counts orders of adding the boxes, equivalently fillings by $1,\ldots,m$ increasing along each row and column. In particular a single row has coefficient $1/\sqrt{m!}$.

Use the real Hermite polynomials defined by $\exp(tx-t^2/2)=\sum_{m\ge0}H_m(x)t^m/m!$. With
$$
  v_m=(-i)^m H_m(-\omega)/\sqrt{m!},\qquad
                  V_M=\sum_{m=0}^M v_m e_m ,
$$
the recurrence $H_{m+1}=xH_m-mH_{m-1}$ gives $(J+i\omega)V_M=0$ at levels strictly below $M$. Also
$$
   \langle V_M,F\rangle=-Y\sum_{m=0}^M
                           \frac{H_m(-\omega)(i\zeta)^m}{m!}
       \longrightarrow -Y\exp(-i\omega\zeta+\zeta^2/2)              \tag{12}
$$
in the sense that the difference tends to zero uniformly in our parameters. Indeed $|\omega|\le3$, $|\zeta|\le1$ and $|Y|\le1$. The modulus of the expression on the right is bounded below by a positive constant by (6). This is the resonance that precludes a small first-order defect.

We use $|v_m|\le C(m+1)^{-1/4}$, so $\|V_M\|\le C(M+1)^{1/4}$. For a real standard Gaussian $G$ one has $H_m(x)=\mathbb E(x+iG)^m$ by the generating function. For $m=2a$,
$$
 \mathbb E(x^2+G^2)^a\le e^{x^2}(2a-1)!! .
$$
This follows by the binomial expansion since
$\binom{a}{b}(2a-2b-1)!!/(2a-1)!!\le1/b!$. Now $(2a-1)!!/\sqrt{(2a)!}\le C(a+1)^{-1/4}$ by Stirling's formula. Cauchy–Schwarz between consecutive even powers gives the same estimate for odd powers.

Two elementary bounds on $e_m$ will suffice. Write $r$ for width and $u$ for height.
* For width at most $r_0$, the squared mass is bounded by $r_0^{2m}/m!$. A filling is determined by the list of columns in which the entries are inserted. Thus this counts at least all pairs of fillings of equal shape subject to the width bound.
* For height exactly $u\ge1$, the squared mass is at most
$$
 \frac{\binom m u^2(m-u)!}{m!}
                =\frac{\binom m u}{u!}\le(e^2m/u^2)^u .
$$
Indeed remove the first column in each of two fillings of the same shape. Choose its entries in each filling and use $\sum_{|S|=m-u} f_S^2=(m-u)!$ on the relabeled remainder. Transposition gives the same upper-tail bound for width.

We use the formal vector $V=\sum_{m\ge0}v_m e_m$, which solves $(J+i\omega)V=0$ coefficientwise. Every row of this equation is finite. Let $a(S)$ be the maximum of width and height. For integers $L\ge8$,
$$
  \|Q\,1_{\{L/4\le a\le3L\}} V\|\le C\sqrt L\, e^{-c_1\eta L}.   \tag{13}
$$
Indeed the unweighted norm for $a\le3L$ is at most $C\sqrt L$ since then $m\le9L^2$. If the width is at least $L/128$, then $j\ge L/256$ and the weight gives the exponential using $\log q\ge\eta/2$. Otherwise the height is at least $L/4$. For $m\le L^2/256$ the height estimate above bounds the squared mass at these heights by a geometric tail with ratio at most $e^2/16$. For $m>L^2/256$ the small-width estimate gives at most $(e/64)^m$ using $m!\ge(m/e)^m$. This proves (13).

### 5. Contradiction and consequences

Set $L_0=\lceil1/\eta\rceil$ and use the scales $L=L_0,2L_0,4L_0,\ldots$. Let $\phi_L$ multiply by a cutoff in $a(S)/L$ equal to one up to $1$, zero from $2$ onwards and linear between. Put $\chi_{L_0}=\phi_{L_0}$ and $\chi_L=\phi_L-\phi_{L/2}$ at subsequent scales. Then
$$
  \|Q\chi_L V\|\le C\sqrt L\,e^{-c_1\eta L},\qquad
  \|Q[J,\phi_L]V\|\le C L^{-1/2} e^{-c_1\eta L}.
$$
The first bound follows from (13) with the unweighted bound at $L_0$ since $\eta L_0\le 2$. For the second, each partition has at most four neighbors that change height or width, by adding or removing from the first row or the first column. Each difference of cutoff values costs at most $1/L$ and the ratio of neighboring weights is at most $q$. Thus the row and column sums of absolute values for $Q[J,\phi_L]Q^{-1}$ are bounded by $4q/L$. The input is restricted to the region in (13) and the output has $a\le2L+1$.

Use $d_L=d^{[4L]}$ from (9). The test $\chi_L V$ is supported on $P_{4L}$, so by (10)
$$
 \left|\langle\chi_L V,(J+i\omega)d_L+F\rangle\right|
 \le C\sqrt L\,e^{-c_1\eta L}
 \left(\frac{\epsilon+L\beta^2+L^2\gamma\beta}{h}
                     + L^2\beta+\sqrt L\gamma\right).
$$
We now sum this inequality, using the *difference* of successive projections to handle the terms containing $J+i\omega$. Specifically, up to scale $L_N$ the sum of $\langle\chi_L V,(J+i\omega)d_L\rangle$ equals
$$
 -\sum_{L<L_N}\langle[J,\phi_L]V,d_L-d_{2L}\rangle
       -\langle[J,\phi_{L_N}]V,d_{L_N}\rangle .
$$
This follows by skew symmetry on finite vectors and $(J+i\omega)V=0$ coefficientwise. The last term tends to zero as $L_N\to\infty$ at fixed parameters by the first line of (10). The summands in the first term are bounded by $C L^{3/2} e^{-c_1\eta L}\beta^2/h$ by the third line of (10). Using differences here avoids having to bound $\beta/h$ uniformly as $h\downarrow0$.

The sum of $\langle\chi_L V,F\rangle$ tends to the right side of (12) by absolute convergence on the single rows. Summing the scale bounds, with $\sum_L L^s e^{-c_1\eta L}\le C_s\eta^{-s}$ for the indicated positive powers, gives
$$
 \begin{split}
 \left|Y\exp(-i\omega\zeta+\zeta^2/2)\right|
 &\le C\left(
  \frac{\epsilon}{h\sqrt\eta}
  +\frac{\beta^2}{h\eta^{3/2}}
  +\frac{\gamma\beta}{h\eta^{5/2}}
  +\frac{\beta}{\eta^{5/2}}+\frac{\gamma}{\eta}\right)
 \le C'(\rho+\sqrt\rho).
 \end{split}
$$
Indeed $\epsilon\le\eta\beta^2$, $\beta^2\le2\rho h\eta^{3/2}$, $\gamma\beta\le\sqrt{2\rho}\,h\eta^{5/2}$, $\beta\le\sqrt2\rho\eta^{5/2}$ and $\gamma\le\rho\eta^{7/2}$. The left side is bounded below by an absolute positive constant by (6) and (12). Choose $\rho$ sufficiently small for a contradiction. This proves (1).

For completeness the one-sided shell argument of [Bai](https://github.com/OpenRSI-Foundation/physics-commons/issues/6847) now has the constant $c$ of (1). If $A$ is a centered $L^2$ eigenvector, testing against local observables yields $(K-i\lambda)A=0$ coefficientwise for a real $\lambda$. With $a_j$ the norm of its endpoint-$j$ part, (1) gives
$$
   c^2\sum_{j\le n}q^{2j}a_j^2
             \le q^{2(n+1)}a_n^2+q^{2n}a_{n+1}^2 .               \tag{14}
$$
Indeed project to strings in $[-m,n]$. Only the crossing bonds contribute to the residual. Each crossing commutator divided by $2i$ is a signed partial permutation, with orthogonal outputs for moves in opposite directions. The left-cut contribution has weighted norm bounded by $q^n$ times the norm on strings of left endpoint $-m$ or $-m-1$, which vanishes as $m\to\infty$ at fixed $n$. The right cut gives the stated two terms. For any nonzero vector, (14) implies $a_n^2+a_{n+1}^2\ge C_A q^{-2n}$ at every sufficiently large $n$.

The inequality (1) persists at a slightly smaller $q'>1$ with $c/2$, since in (3) the dependence on $q$ is only in bounded operators, continuous in operator norm. A vector satisfying the interval bound of Milestone 1 with $\mu\ge\log q$ has $\|(q')^R A\|<\infty$ after centering. Indeed $R\le |I|+\operatorname{dist}(I,0)$ and the number of intervals at each fixed value of the latter is polynomially bounded. This contradicts (14) at $q'$ unless the centered part vanishes. Taking $\eta=(\Delta/\rho)^{2/7}$ proves (2). For $\Delta\le\rho^8$ this $\eta$ is at most $\Delta^{1/4}$.

The finite-interval consequence, also by Bai's reflection argument, is
$$
   \|(K-i\lambda)A\|\ge
             \frac{c}{\sqrt2}\,q^{-(m+1)/2}\|A\|
$$
for centered $A$ supported on $m$ consecutive sites. At least half the squared mass has right endpoint at or beyond the midpoint or left endpoint at or below it, and the residual extends by at most one site on each side. All these estimates concern the actual infinite-chain generator. No long-time assertion about finite rings enters.

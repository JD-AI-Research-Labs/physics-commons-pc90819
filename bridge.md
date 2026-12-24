# The remaining endpoint weights

Fix a compact interval $I\subset(1,\infty)$. There are $c_I,\delta_I>0$ such that for every $q\in I$, $|g-1|<\delta_I$ and $0<h<\delta_I$, estimate [(1)](proof.md) holds with constant $c_I h$, uniformly in the real frequency. As in [dimer.md](dimer.md) we use positive coupling conventions.

Indeed (4) has uniformly positive coefficients and a uniformly positive $(X,w)$ determinant at $g=1$ on $I$, hence also nearby. Assuming residual $\epsilon\le c_Ih$ on a unit vector, one obtains $X+w+D+v\le C_I\beta$ with $\beta=\sqrt{\epsilon+h^2}$. Now (5), (D2) and (D3) and both depth bounds in (10) hold with constants depending on $I$ and $W\ge8$. One can simply take $\Omega=\Omega_0$ since $\alpha$ is no longer needed. The coefficients $a_0,b_0$, endpoint weight ratios and inverse normalization factors are uniformly bounded. The lower bound on $|Y|$ follows as before for sufficiently small $\beta$.

In (D8) the exponential in the second bound can be taken as $e^{-c'_I L}$ since $\inf I>1$. The pairing with $f$ is continuous uniformly for $q\in I$ near $g=1$ by the same integrable majorant. At $g=1$ the oscillator formula gives $f_{(n)}=-(i\sigma/\sqrt q)^n$, including the step at $n=0$, so that
$$
 \langle V_1,f\rangle
   =-\sqrt{2\pi}\exp\left(-(\omega-\sigma/\sqrt q)^2/2\right)
   =-\sqrt{2\pi}\,e^{-q/2}.
$$
Its absolute value has positive infimum on $I$. Dyadic summation starting at $L_0=8$ gives
$$
  |Y\langle V_g,f\rangle|\le
           C_I(\epsilon/h+\beta^2/h+\beta)
            \le C_I(2c_I+h+\sqrt{c_I h+h^2}),
$$
contradicting this lower bound upon taking $c_I,\delta_I$ small. This proves the compact-interval assertion.

Consequently, for $g$ sufficiently close to one and $h>0$ sufficiently small, a positive bound holds at **every** $q\ge1+\eta_*$, with $\eta_*$ from (D1). Use (D1) below $1+\eta_0$, this argument on $[1+\eta_0/2,2]$, and [Bai's analytic inequalities (1)](https://github.com/wwwbxy123/physics-commons-solutions/blob/f5eb88e1e8ca487cfd5e56fe1e11f01fd2bdf98c/pc-90819/PROOF.md) from $2$ onwards. For the last step those inequalities are strict at $q=2,\ g=1,\ h=0$ and persist nearby for positive $h$. Their margins are increasing in $q\ge2$ since $(q-g)(g+q^{-1})=gq+1-g^2-g/q$. No uniform lower constant as $q\to\infty$ is asserted.

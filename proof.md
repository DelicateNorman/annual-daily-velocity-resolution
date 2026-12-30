# Dark matter velocity resolution from annual and daily modulation

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal proposer contributions, 50% each

### An ideal dark matter experiment

A nondirectional detector scans the mean inverse speed of dark matter particles relative to the Earth. We ask how different two velocity distributions could be if their **entire** scans agree within an absolute error.

Use the solar frame and the orbital speed as the speed unit. Take independent phases $a,b\in[0,2\pi)$, neglect gravitational focusing and approximate both motions by circles. The laboratory velocity is
$$
 P_\epsilon(a,b)=(\cos a,\sin a,0)+\epsilon(\cos b,c\sin b,s\sin b),
 \qquad s=2/5,\quad c=\sqrt{21}/5 .
$$
Here $\epsilon\in(0,1/4)$ is the daily rotation speed divided by the orbital speed. The tilt is an idealization. The unknown is a stationary smooth probability density $\mu$ supported in the closed ball $K=\{|v|\le R\}$, $R=24$. This fixed cutoff specifies the experiment. There is no common bound on derivatives or on the height of a density.

For a threshold $u\ge0$ and a boost $x$ define
$$
   \eta_\mu(u,x)=\int_{|v-x|>u}\frac{d\mu(v)}{|v-x|}.
$$
Write $W_2(\mu,\nu)$ for the infimum over couplings of the root mean squared Euclidean distance. For $B>0$ put
$$
 \Omega(\epsilon,B)=\sup\left\{
  W_2(\mu,\nu):\ 
  \sup_{a,b,u}|\eta_\mu(u,P_\epsilon(a,b))-\eta_\nu(u,P_\epsilon(a,b))|
                          \le\epsilon^B\right\},
$$
where both densities are admissible. If the tolerance is $\delta$ then $B=\log(1/\delta)/\log(1/\epsilon)$.

**Open question.** Does $B\,\Omega(\epsilon,B)$ approach the same finite positive constant along every joint limit $\epsilon\downarrow0$, $B\to\infty$? Existence is the question. No value is prescribed.

\newpage

## 1. Results and a necessary test

**Theorem 1.** There is a numerical $c_0>0$ such that
$$
  c_0 \le \liminf B\,\Omega(\epsilon,B)
       \le \limsup B\,\Omega(\epsilon,B)\le\sqrt{2}\,\pi R .       \tag{1}
$$
Both limits here are joint. The upper bound comes from nearly equal ordinary velocity moments through degree $(2-o(1))B$. The lower bound uses the wave operator in three variables built from the horizontal velocity and the squared speed.

### A hierarchy on the annual circle

For an integer $m\ge1$ consider all probability measures $\mu,\nu$ on $K$, allowing atoms. Put $f=\mu-\nu$, $e(a)=(\cos a,\sin a,0)$ and
$$
                L_a(v)=|v|^2-2e(a)\cdot v .
$$
Define $A_m$ as the largest $W_2(\mu,\nu)$ under the constraints
$$
      \int v^\beta\phi(L_a(v))\,df(v)=0
    \quad \text{for every }a,\quad |\beta|<m,\quad
                     \text{every polynomial }\phi.              \tag{2}
$$
Here $\beta$ is a nonnegative integer triple and $|\beta|$ is total degree. This is a maximum by weak compactness and continuity of $W_2$ on a compact domain.

**Theorem 2.** For each fixed $m-1<B<m$,
$$
                   \lim_{\epsilon\downarrow0}\Omega(\epsilon,B)=A_m .
                                                                    \tag{3}
$$
Moreover $A_1=2R$, $A_m<\sqrt2 R$ for $m\ge2$, and $A_m\le\sqrt{2}R\sin(\pi/m)$ for $m\ge2$ by Section 11.

The fixed-$B$ result imposes a necessary test on the proposed joint limit. Take $B=m-1/2$ and for each $m$ choose $\epsilon<1/m$ so the error in (3) is at most $m^{-2}$. Then a joint limit would equal $\lim mA_m$. In particular $mA_m$ has positive lower limit and upper limit at most $\sqrt2\pi R$ by (1). Failure of convergence of this single sequence would answer the question negatively. The converse does not follow from (3).

\newpage

## 2. Filling in part of the scan

Throughout, constants denoted by $C$ may increase from line to line. They depend only on the fixed geometry. Write
$$
 \ell=\log(1/\epsilon),\qquad H=B\ell,\qquad D=R+3 .
$$
For a signed difference $f$ of two admissible densities put
$$
 F(t,x)=\int \frac{\sinh(t|v-x|)}{t|v-x|}\,df(v)
       =\int_0^\infty \cosh(tu)\,\eta_f(u,x)\,du.
$$
This holds also at zero by continuity. For complex $t$ the first integrand is the uniform average of $\exp(t\omega\cdot(v-x))$ over unit $\omega$ in three dimensions. Hence $\Delta_x F=t^2 F$, and $|F(t,x)|\le2e^{D|t|}$ for $|x|\le3$. On the observed surface and for real $t$,
$$
                        |F(t,x)|\le D e^{-H+D|t|}.
$$

### A pair of short radial intervals

Use coordinates
$$
               X=x_1,\quad Y=x_2-cx_3/s,\quad Z=x_3/s.
$$
At fixed $|Y|<1$ the observed set consists of the two circles in $(X,Z)$ of radius $\epsilon$ centered at $(\pm\sqrt{1-Y^2},0)$. Consider the open set with $|Y|<1$ lying strictly inside one circle and strictly outside the other. Its boundary is in the scan, including at $|Y|=1$ by continuity. The set lies in $|x|\le3$. This is the geometric observation from [2]. For every real $t$, the same bound on $|F|$ holds there by the maximum principle for $\Delta-t^2$.

We will use in particular all points
$$
  x=(\rho\cos a,\rho\sin a,h),\qquad
  |\sin a|\le1/3,\quad \big||\rho|-1\big|\le\epsilon/50,\quad
                       |h|\le\epsilon/50 .                         \tag{4}
$$
Indeed $|Y|<1/2$ and $Y$ differs from $\operatorname{sgn}(\rho)\sin a$ by at most $4\epsilon/50$. On this interval the derivative of $\sqrt{1-Y^2}$ is bounded in magnitude by one. Thus $X$ is within $5\epsilon/50$ of the center of the appropriate circle in the first coordinate and $|Z|\le\epsilon/20$. The other center is at horizontal distance greater than one.

\includegraphics[width=\linewidth]{sections.png}

**Sections at $\epsilon=0.2$.** Dark dots are annual velocities. Green curves are observed. Shading marks the region controlled by the maximum principle, shown at two scales.

\newpage

## 3. From an error bound to many speed moments

Define $Q_j(x)=\int |v-x|^{2j}\,df(v)$. We prove in the joint limit
$$
   \max_{0\le j\le 3B}\ \sup_{x\text{ in (4)}}|Q_j(x)|
                          \le \exp(-H+o(H)).                       \tag{5}
$$
All error terms in exponent estimates are uniform in the allowed measures.

### A polynomial estimate

For a polynomial of degree at most $n$, its supremum on $|z|\le L$, $L\ge1$, is bounded by $(2eL)^n$ times its supremum on $[-1,1]$. Interpolate at the $n+1$ equally spaced points. Each numerator is bounded by $(2L)^n$ and each denominator has modulus $(2/n)^n i!(n-i)!$ for index $i$. Sum and use $n!\ge(n/e)^n$. The case $n=0$ is immediate. On rescaling, extrapolation from any interval of length $h\le1$ in a fixed bounded range to a fixed bounded disk costs at most $(C/h)^n$. The same bound applies to coefficients by taking a disk containing the unit circle and using Cauchy's formula.

### Truncate at a degree larger than the moment order

For large $\ell$ use
$$
                N=\left\lceil 3H/\log\ell\right\rceil .
$$
Then $N=o(H)$ but $N/B\to\infty$. Truncate $F$ as a series in $t$ through degree $N$. On $|t|\le B$ the remainder is at most
$$
               4\left(\frac{e D B}{N+1}\right)^{N+1}
                      \le e^{-2H}
$$
eventually. The first inequality follows by bounding the exponential tail by twice its first term. For the second use $\log((N+1)/(eDB))\sim\log\ell$.

The polynomial in $t/B$ has real interval norm at most $D e^{-H+DB}+e^{-2H}$ on $[-1,1]$ at each point of (4). Its coefficient of $(t/B)^{2j}$ is $B^{2j}Q_j/(2j+1)!$ for $j\le3B$. Multiply the real bound by $(2e)^N$ and use $(2j+1)!/B^{2j}\le e^{O(B)}$ to get (5).

For later use, at fixed $B>0$ set the disk radius to one in this calculation, keeping the same $N$. Every fixed finite set of moment orders satisfies (5) with that changed index range.

\newpage

## 4. Two sides of the circle double the order

Write $v=(w,z)$, with $w\in\mathbb R^2$, $T=|v|^2$. Fix any $0<\gamma<1$ and put $n=\lfloor(2-\gamma)B\rfloor$. We claim that all monomials in $v$ through degree $n$ have integrals against $f$ bounded in absolute value by $e^{-\gamma H/3}$ eventually in the joint limit.

Consider
$$
 p_{j,k}(y)=\int z^k(T-2y\cdot w)^j\,df(v),
        \qquad k=0,1,\quad 0\le j\le n .
$$
For $x=(y,h)$ in (4), expand
$$
 \int (T-2y\cdot w-2hz)^{j+k}\,df(v)=
     \sum_{i=0}^{j+k}\binom{j+k}i(-|x|^2)^{j+k-i}Q_i(x).
$$
This is bounded by $e^{-H+o(H)}$ by (5). The coefficient of $h^k$ on the left is $(-2)^k\binom{j+k}k p_{j,k}(y)$. Rescale $h$ by $\epsilon/50$ and apply Section 3 to extract the coefficient. The cost is at most $C^{j+1}\epsilon^{-k}$.

### Even and odd radial powers

For fixed $a$ in (4) put $y=\rho(\cos a,\sin a)$. Each $p_{j,k}(y)$ is a polynomial of degree at most $j$ in $\rho$. Knowledge at both signs gives its even and odd parts on the positive interval. Divide the odd part by $\rho$, bounded away from zero there. Both resulting polynomials in $\rho^2$ have degree at most $\lfloor j/2\rfloor$. The available interval in $\rho^2$ has length $4\epsilon/50$. Extrapolation to $|\rho|\le1$ therefore costs at most $C^{j+1}\epsilon^{-\lfloor j/2\rfloor}$.

The resulting planar sector contains a fixed rectangle of positive area. Applying Section 3 in each variable on that rectangle extracts every coefficient of $p_{j,k}$ at further cost $C^{j+1}$. Each such coefficient gives the integral of $z^k w_1^a w_2^b T^{j-a-b}$ times a nonzero integer, for $a+b\le j$.

Use $z^2=T-|w|^2$ to expand any physical monomial of degree at most $n$. Only the stated moments occur, and the sum of absolute multipliers is at most $3^n$. The total exponent bound is $-H+(n/2+1)\ell+o(H)\le-\gamma H/3$, as claimed.

\newpage

## 5. Transport from approximate moments

Lift $v\in K$ to the unit sphere in four dimensions by
$$
          x=(v/R,\ \pm\sqrt{1-|v|^2/R^2})
$$
with an independent fair sign. Write $\mu',\nu'$ for the lifted laws. Odd powers of the fourth coordinate cancel and even powers expand polynomially. Thus moment discrepancies through degree $n$ are at most $C^n e^{-\gamma H/3}$ by Section 4. Projecting any coupling back multiplies costs in root mean square by at most $R$.

Let $d=\lfloor(n-1)/2\rfloor$ and $\theta=\pi/(d+2)$. Define
$$
 K_d(t)=\left(\sum_{j=0}^d b_j U_j(t)\right)^2,\quad
 b_j=\sqrt{\frac2{d+2}}\sin((j+1)\theta),\qquad
 U_j(\cos u)=\frac{\sin((j+1)u)}{\sin u}.
$$
For uniform probability $\sigma$ on the sphere and any unit $x$,
$$
      \int K_d(x\cdot y)\,d\sigma(y)=1,\qquad
      \int (x\cdot y) K_d(x\cdot y)\,d\sigma(y)=\cos\theta .
$$
In fact the angle has density $(2/\pi)\sin^2u$ on $[0,\pi]$, giving orthonormality of the $U_j$. The coefficients have squared sum one by summing the cosines of double angles. The recurrence $2tU_j=U_{j+1}+U_{j-1}$, $U_{-1}=0$, gives the second identity since $b_{j-1}+b_{j+1}=2\cos\theta\, b_j$ with zero endpoint extensions.

### Match two smoothed laws

For the first lifted law form
$$
       a(y)=\int K_d(x\cdot y)\,d\mu'(x),\qquad
       u(y)=\int x K_d(x\cdot y)\,d\mu'(x).
$$
Use $b,v_*$ for the corresponding functions from $\nu'$. These polynomials in the input $x$ under the integral have degree at most $2d+1\le n$ and coefficient sums in absolute value at most $C^n$ uniformly in $y$, by the recurrence. Consequently
$$
        \sup_y(|a-b|+|u-v_*|)\le e^{-\gamma H/4}=:\tau
$$
for sufficiently large $B,\ell$.

\newpage

### Use the first conditional moments

Let $r(y)=\min(a,b)$. With mass $r(y)d\sigma(y)$ sample two inputs independently at this same $y$, from their respective conditional laws proportional to the kernel times their lifted law. Couple the residual masses arbitrarily, at squared cost at most $4\tau$ in total. Write $m_1=u/a$ and $m_2=v_*/b$, using zero at a zero denominator. Since their norms are at most one,
$$
          r|m_1-m_2|\le |u-v_*|+|a-b|\le\tau .
$$
On the matched part the conditional mean squared distance is
$$
     (1-|m_1|^2)+(1-|m_2|^2)+|m_1-m_2|^2 .
$$
The final term integrates against $r$ to at most $2\tau$. For the first term use
$$
  \int r(1-|m_1|^2)\,d\sigma
   \le1-\int a|m_1|^2\,d\sigma
   \le1-\left(\int y\cdot u\,d\sigma\right)^2=\sin^2\theta .
$$
The same holds for the second. Thus $W_2^2(\mu,\nu)\le R^2(2\sin^2\theta+6\tau)$. Since $d/B\to1-\gamma/2$, letting $\gamma\downarrow0$ proves the upper bound of (1).

## 6. Characterizing the annual constraints

For a measure difference on $K$, condition (2) is equivalent to
$$
      \partial_x^\beta Q_j(e(a))=0
          \quad\text{for all }a,\ j\ge0,\ |\beta|<m .             \tag{6}
$$
Indeed the derivatives apply to arbitrary polynomials $\Phi(|v-x|^2)$ by linearity. At order $k=|\beta|$ the leading term is $(-2)^k(v-x)^\beta\Phi^{(k)}(|v-x|^2)$. All other terms have smaller degree in $v-x$ multiplying derivatives of $\Phi$. At $x=e(a)$ the argument is $1+L_a(v)$. This proves one implication. For the reverse, use induction in $k$. Lower degree terms integrate to zero by induction, and the shifted $k$th derivative ranges over all polynomials, giving (2).

\newpage

## 7. The limit at fixed nonintegral precision

Take $m-1<B<m$. For any sequence $\epsilon\downarrow0$ take nearly maximizing pairs and pass to a weakly converging subsequence. For each fixed $j$, (5) and the fixed degree of $Q_j$ imply
$$
  |(\partial_\rho^i\partial_h^k Q_j)(\cos a,\sin a,0)|
         \le C_j\epsilon^{B-i-k-o(1)}
$$
for $|\sin a|\le1/3$. Here derivatives refer to (4), taken at $(\rho,h)=(1,0)$. Rescale both small intervals to unit length and extract the coefficients as in Section 3. Thus the limiting pair has these derivatives zero for $i+k<m$. The derivatives on the circle are trigonometric polynomials in $a$. Vanishing on an arc implies vanishing everywhere, including all their angular derivatives. The cylindrical coordinates are regular near the circle, proving (6) for the limiting pair. Its distance is at most $A_m$, which gives the upper bound in (3) by compactness.

### Making room for smoothing

To prove the reverse we approximate any pair satisfying (2) by smooth pairs still satisfying (2). The support constraint requires care. For $0<\lambda<1$ move $v=(w,z)$ to $(w',z')$ with
$$
       w'=\lambda w,\qquad
       z'^2=\lambda z^2+\lambda(1-\lambda)|w|^2,\qquad
       \mathbb E[z'\mid v]=\lambda z .
$$
The random sign is possible since the required absolute mean is at most the new height in magnitude. The squared speed and $L_a$ both scale by $\lambda$. Each conditional monomial of degree $k$ in the new velocity is a polynomial of degree at most $k$ in the old one, by splitting the height power into even and odd cases. Thus (2) persists. Support has radius at most $\sqrt\lambda R$ and the conditional expected squared displacement is $(1-\lambda)|v|^2$.

Convolve each new measure with the same smooth radial probability supported in a ball of radius less than $(1-\sqrt\lambda)R$. This preserves (6). Indeed, averaging $|v+y-x|^{2j}$ over the radial displacement $y$ gives a rotationally invariant polynomial in $v-x$, hence a polynomial in $|v-x|^2$ by restriction to a line. Taking $\lambda\uparrow1$ gives the required approximation in $W_2$.

\newpage

### From all moments back to all thresholds

For a fixed smooth pair satisfying (6), differentiate
$$
        \eta_f(u,x)=\int_{|y|>u} \frac{f(x+y)}{|y|}\,dy
$$
in $x$. Derivatives of each fixed order are uniformly bounded for $|x|\le2$ and continuous in the threshold, by local integrability and compact support. Also
$$
              Q_j(x)=(2j+1)\int_0^D u^{2j}\eta_f(u,x)\,du
                  \qquad (|x|\le2).
$$
By (6), all boost derivatives through order $m-1$ of $\eta_f$ vanish on the annual circle at **every** threshold. Indeed the even powers span a dense subspace of continuous functions on $[0,D]$ by polynomial approximation in $u^2$. Taylor's formula now bounds the data by $C_f\epsilon^m$, eventually below $\epsilon^B$. Taking the smoothed approximations arbitrarily close proves (3).

### First values and a strict bound

At $m=1$ take atoms at the two vertical poles of $K$, giving $A_1=2R$. For $m\ge2$ condition (2) gives equal means. Independent coupling then costs at most $2R^2$ in mean square, with equality possible only when both measures are supported on $|v|=R$ and both means are zero. In that case $L_a$ is affine in the horizontal projection along $e(a)$. Taking multipliers $1$ and $z$ in (2) gives equality of both the horizontal marginals and the horizontal pushforwards weighted by $z$. Indeed powers of linear forms span homogeneous polynomials by comparing coefficients, and polynomials are dense on the compact disk. These two measures determine the original law on the sphere. At each horizontal point the two possible heights are opposites, and at height zero there is only one possibility. This rules out equality for a maximizing pair. Together with the upper bound of (1) and the diagonal choice following (3), this proves Theorem 2.

\newpage

## 8. A family hidden to arbitrarily high order

For the lower bound in (1), we construct smooth pairs with
$$
   W_2\ge c_1/m,\qquad
   \sup_{a,b,u}|\eta_f(u,P_\epsilon(a,b))|\le(C\epsilon)^m
                                                               \tag{7}
$$
for every positive integer $m$. The constants $c_1>0,C>1$ are independent of $m$ and $\epsilon$. The derivative constants left unspecified in Section 7 would not suffice.

Use coordinates $t=(2w_1,2w_2,T-4)$ with $T=|v|^2$. On the cube $[-1,1]^3$ each $t$ has two preimages of opposite heights, since
$$
             z^2=4+t_3-(t_1^2+t_2^2)/4\ge5/2 .
$$
On the cube form the polynomial
$$
      G(t)=\left(\partial_3^2-\partial_1^2-\partial_2^2\right)^m
                                      \prod_{i=1}^3(1-t_i^2)^{4m},
$$
extended by zero outside. It is $C^{2m-1}$ and nonzero, since integration against $t_3^{2m}$ gives $(2m)!$ times the integral of the original product by parts. Divide $G$ by its $L^1$ norm from now on.

### Cancellation on the cone

Lift $G(t)\,dt$ back with equal weight at the two heights. This signed density has integral zero and satisfies (2). Odd powers of $z$ cancel. With even powers the multiplier $v^\beta$ averages to a polynomial in $t$ of degree at most $|\beta|$. The other factor is a function of
$$
        L_a=4+t_3-t_1\cos a-t_2\sin a .
$$
The wave operator defining $G$ annihilates every function of this linear expression, since $1-\cos^2a-\sin^2a=0$. In the product rule each surviving term differentiates the multiplier at least once. After $m$ applications the result is zero by the degree bound. Integration by parts is valid because of the boundary powers. The same argument with the constant multiplier gives the zero integral.

The lifted density in physical coordinates is $g(v)=4|z|G(t)$ since the absolute Jacobian is $8|z|$. It has norm $\|g\|_1=1$. Take $2g_+$ and $2g_-$ as preliminary probabilities, with signed difference $2g$.

\newpage

## 9. Uniform bounds on the hidden data

We record a polynomial estimate used twice. On any fixed nondegenerate real box in a fixed number of variables, the $L^1$ norm of a polynomial of total degree at most $N$ controls its supremum on a fixed bounded complex box by a factor $C^{N+1}$. One elementary proof maps each real interval to $[-1,1]$ and uses products of Legendre polynomials. The coefficient in one variable is bounded by $(2k+1)/2$ times the $L^1$ norm at degree $k$, by orthogonality and $|P_k|\le1$ on $[-1,1]$. In several variables multiply the factors. Section 3 gives complex bounds $C^{k+1}$ for each $P_k$. Summing over at most $(N+1)^3$ terms in the dimensions used here proves the estimate.

### The derivative cost

The preliminary signed difference $2g$ has two pieces on the preimages of the cube and is zero elsewhere. On each piece it is a polynomial in physical velocities of degree at most $48m+1$. This follows from the degree of the undifferentiated product and the quadratic substitution. The absolute value in the Jacobian has constant sign choice there. Each piece contains a fixed box with interior, independent of $m$. On that box the integral of the absolute polynomial is at most two.

The preceding estimate bounds each polynomial by $C^m$ in the complex unit neighborhood of its piece. Cauchy's formula on complex lines bounds the directional derivatives of order $m$ along real unit vectors by $m! C^m$. The extension by zero is $C^{2m-1}$, so the bound applies globally. It also holds after convolution by any smooth radial probability of radius at most $1/2$. Such convolution preserves (6) and gives smooth probabilities supported well inside $K$.

As in Section 7, every derivative of order less than $m$ of the smoothed scan vanishes at every annual point. Derivatives of order $m$ in the boost have size bounded by
$$
               m! C^m\int_{|y|\le D}|y|^{-1}\,dy .
$$
Taylor's formula along the daily displacement gives the second assertion of (7), after increasing $C$. This holds for arbitrarily narrow smoothing. It remains to bound the separation in velocity, since extensive cancellation could make the two signs close.

\newpage

## 10. Separation of the two signs

We first prove $\|\nabla G\|_1\le C m\|G\|_1$. Fix two coordinates. In the remaining variable the section on $[-1,1]$ has the form
$$
               p(t)=(1-t^2)^{2m}q(t),\qquad \deg q\le4m ,
$$
since there were at most $2m$ derivatives in that coordinate. On $[-1/2,1/2]$ the integral of $|q|$ is at most $(4/3)^{2m}\|p\|_1$. The polynomial estimate of Section 9 gives $\sup_{[-1,1]}|q|\le C^m\|p\|_1$. Thus
$$
                \int_0^\pi |p(\cos u)|\,du\le C'\|p\|_1 .
$$
Indeed on $\sin u<\kappa$ use $\kappa^{4m} C^m\le1$ for a small fixed $\kappa>0$. Elsewhere insert the Jacobian at cost $1/\kappa$.

### Differentiating on the circle

The trigonometric polynomial $P(u)=p(\cos u)$ has degree at most $N=8m$. For clarity, use convolution with normalized circle measure and put
$$
        F_N(u)=\frac1N\left|\sum_{j=0}^{N-1}e^{iju}\right|^2 .
$$
The Fourier coefficients of $F_N$ are $(1-|k|/N)_+$. Thus $P=P*(2F_{2N}-F_N)$. If $S_N$ denotes the sum in $F_N$, then Cauchy and orthogonality give
$$
            \|F_N'\|_1\le(2/N)\|S_N\|_2\|S_N'\|_2\le2N .
$$
Consequently $\|P'\|_1\le10N\|P\|_1$. By symmetry this inequality holds on $[0,\pi]$ with the same constant. On this half circle the derivative integral is exactly $\int_{-1}^1|p'(t)|\,dt$ by substitution. The preceding estimate for $P$ proves the section bound. Integrating the other two variables and summing proves the gradient bound.

\newpage

### Testing the transport distance

Take a nonnegative even smooth probability kernel $\psi_h$ in the $t$ coordinates obtained by scaling a fixed unit ball kernel to radius $h=\kappa_0/m$. Set
$$
              \varphi=\psi_h*\operatorname{sgn} G .
$$
This function has Lipschitz constant at most $C/h$ by differentiating the kernel. Translation by a vector of length at most $h$ changes $G$ in $L^1$ by at most $h\|\nabla G\|_1$. Thus for a sufficiently small fixed $\kappa_0$,
$$
       \int \varphi G=\int (\operatorname{sgn}G)(\psi_h*G)
             \ge1-h\|\nabla G\|_1\ge1/2 .
$$
The function $v\mapsto\varphi(2w_1,2w_2,T-4)$ on $K$ has Lipschitz constant at most $C m$. Its expectation gap for the two preliminary probabilities is at least one by construction. Every coupling must therefore have mean distance at least $1/(Cm)$ and root mean squared distance at least as large. Smoothing in velocity at radius sufficiently small compared with $1/m$ reduces the expectation gap by at most one half. This proves (7).

### Choosing the order

Take the constant $C>1$ in the data estimate of (7). For $\ell>\log C$ choose
$$
                    m=\left\lceil\frac{B\ell}{\ell-\log C}\right\rceil .
$$
Then $(C\epsilon)^m\le\epsilon^B$ and $m/B\to1$ in the unrestricted joint limit. The first inequality of (7) gives the positive lower limit in (1). This completes the proof of Theorem 1.

### Scope

The lower construction uses no atoms in the final pair, and it works uniformly over thresholds, including zero. The upper argument handles densities without common smoothness bounds. The scale $1/B$ comes from the daily speed and the measurement precision together. We do not know whether a different sequence of pairs, or the same pairs measured in a different joint regime, changes the leading constant.

\newpage

## 11. Exact tests for the hierarchy

The annual problem (2) permits a useful reformulation. Use the map $t=(2w_1,2w_2,T-4)$ globally on $K$. Denote the pushforwards of $f$ and $zf$ by $\sigma_0,\sigma_1$. Define
$$
       D(\xi)=\xi_3^2-\xi_1^2-\xi_2^2,\qquad
       P_{i,k}(\xi)=\int(\xi\cdot t)^k\,d\sigma_i(t).
$$
Then (2) is equivalent to the polynomial divisibilities
$$
              D^{m-i}\ \text{divides } P_{i,k}
                  \qquad(i=0,1,\ k=0,1,\ldots).                    \tag{8}
$$

Indeed fix $\omega=(-\cos a,-\sin a,1)$. The even and odd height constraints in (2) become, respectively,
$$
  \int t^\alpha \phi(\omega\cdot t)\,d\sigma_i(t)=0
                  \qquad |\alpha|<m-i .
$$
One direction uses $z^2=4+t_3-(t_1^2+t_2^2)/4$. Conversely, replace $t_3$ by $\omega\cdot t+t_1\cos a+t_2\sin a$ and absorb powers of $\omega\cdot t$ into $\phi$. Differentiating the homogeneous polynomials shows these are exactly the conditions that derivatives of $P_{i,k}$ of order less than $m-i$ vanish on the real cone $D=0$ away from zero. Homogeneity supplies all real multiples of $\omega$.

For any polynomial vanishing there, divide in $\xi_3$ by $D$. The remainder is at most linear in $\xi_3$ and vanishes at both roots for each nonzero horizontal argument. It is identically zero. Since $\partial_3 D\ne0$ on the nonzero cone, vanishing through order $r-1$ gives vanishing of the quotient through order $r-2$ by the product rule or Taylor expansion. This proves (8), including its immediate converse.

### A finite bound

In particular $P_{i,k}$ vanishes identically for $k<2(m-i)$. Expanding physical monomials as in Section 4, all ordinary moments through degree $2m-2$ agree. For $m\ge2$ use Section 5 with $d=m-2$ and zero error. This yields
$$
                        A_m\le\sqrt2 R\sin(\pi/m).
$$

\newpage

## 12. A tool for constructing examples

For $m\ge2$ a finite atomic search with (2) imposed exactly cannot find a nontrivial pair. In fact for finitely many distinct values of $t$, some angle $a$ makes their projections $\omega\cdot t$ all distinct. Each equality of two projections excludes only finitely many angles. Polynomial interpolation at the chosen angle with weights $1,z$ forces $\sigma_0=\sigma_1=0$. These determine $f$ because every preimage has at most two opposite heights.

### Differential operators on a cube

Instead take a smooth nonnegative bump $\psi$ of integral one supported inside the cube of Section 8. For polynomials $P,Q$ not both zero let
$$
             g=P(\partial_t)\psi,\qquad h=Q(\partial_t)\psi.
$$
At each $t$ assign weights $(g\pm h/z_+)/2$ relative to $dt$ on the two preimages with heights $\pm z_+$, where $z_+>0$. This defines a signed measure with pushforwards $\sigma_0=g\,dt$ and $\sigma_1=h\,dt$. The exact test for (2) is
$$
                            D^m\mid P,\qquad D^{m-1}\mid Q.          \tag{9}
$$
To see this, the Laplace transforms of the pushforwards equal $P(-\xi)$ or $Q(-\xi)$ times $\int e^{\xi\cdot t}\psi(t)\,dt$, strictly positive as a common factor for real $\xi$. Vanishing of the required derivatives on the cone is equivalent for each polynomial and its transform product. For the transforms this is precisely (2), by the weighted projection argument of Section 11 and the convergent exponential series in the real scale along each generator. For the polynomials use the division argument there. A nonzero symbol gives a nonzero transform. Passing (9) gives zero total mass, so the signed measure can be split and renormalized to a probability pair in (2).

The program **cone.py** tests (9) for integer coefficients by exact polynomial division. The supplied example is $(P,Q)=(D^2,D)$ with $m=2$. This checks a candidate's membership in the hierarchy. A lower bound on $A_m$ also needs a transport estimate, as in Section 10. Upper bounds for the hierarchy alone would still need a uniform estimate connecting it to noisy data in the joint limit.

\newpage

## 13. Related work and checks

1. S. K. Lee, M. Lisanti and B. R. Safdi, [Dark-Matter Harmonics Beyond Annual Modulation](https://arxiv.org/abs/1307.5323v3), Eq. (1.1), Fig. 4 and Section 4. These give the physical mean inverse speed observable and the contributions from orbital and rotational motion. We idealize the motion and assume full coverage of both phases.

2. X. Zhang and Z. Cui, [our question on the first differing speed moment](https://github.com/OpenRSI-Foundation/physics-commons/issues/14127), [technical note](https://github.com/DelicateNorman/daily-speed-moments/blob/65cc8cde383cd3a6b925e82caf0b9b2d78ed7017/proof.md), Sections 1 and 2. We use its scan geometry. That problem assumes exact cancellation of all lower speed moments, and normalizes the first nonzero one by a reference scan. Here no exact cancellations are imposed in the experiment. We ask for an absolute error in the velocity law consistent with the full threshold curve.

3. P. Kuchment and L. Kunyansky, [Mathematics of thermoacoustic tomography](https://arxiv.org/abs/0704.0286v2), Lemma 1, Corollary 2 and Section 6. These cover the role of moment polynomials, exact uniqueness on closed surfaces and limitations of partial observations. Here we need quantitative stability as the observed surface collapses to a curve.

4. M. Isaev and R. G. Novikov, [Stability estimates for reconstruction from the Fourier transform on the ball](https://arxiv.org/abs/2007.12013v1). Polynomial extrapolation in inverse problems has a substantial literature. The available data in the present experiment are spherical integrals in velocity space.

5. B. Borda and J.-C. Cuenin, [Smoothing inequalities for transport metrics in compact spaces](https://arxiv.org/abs/2510.21380v1), Theorem 7. Their sphere estimate at $p=2$ assumes a positive lower density bound for one law. Section 5 here gives a direct conditional coupling for our moment estimates with no such assumption.

We found no resolution of the joint constant question in the sources checked.

### Reproduction

The proofs of (1) and (3) do not depend on computation. In addition to the exact candidate test, **audit.py** checks derivatives on a rational parametrization of the cone, applies the wave operator to weighted powers directly, tests changes in a certificate and compares the sphere kernel moments with a matrix calculation. The angular quadrature and checks of the observation region use floating point. See the guide for commands and limitations.

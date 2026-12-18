# Seven harmonics are necessary and sufficient in the LSCO probe test

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90275 / Solution / 18 December 2026

## 1. Result and guide to the proof

**The minimum cutoff in Jiewen Wang's question [1] is $m=7$.**
We use all bounds and decimal inputs of that question, including
the repeated temperature 4.6121. Our exclusion for $m\le6$ needs
only the envelope and node requirements, the upper heat limit,
the upper seven-point London limit, and the 1 T upper and 12 T
lower limits. The construction is **Wang's** seven-term candidate;
we give a certified verification of its extrema and all eleven tests.

The result is about the stated clean circular model. It is not a
determination of the node count of a material. For the motivation
see [2] on extra nodes in cluster calculations, [3] on the
quasiparticle response and [4] on comparison with dirty d-wave
models. We use the mathematical inputs of [1] directly; no data
refitting or re-extraction from plots enters the proof.

The proof includes finite certificates. In the submission directory
run heat.py, london.py, field.py and seven.py in that order or
independently, with assertions enabled. The two JSON trees are
witnesses for linear bounds. The verifier uses no optimizer. Floating
point search in generate.py is outside the proof. See the README
for commands; check_output.txt gives the outputs. All intervals
used in deductions are outward enclosures (Arb [5]) or exact
integer/rational calculations. We detail the relaxations, errors
and replay below.

## 2. Polynomial reduction and heat constraint

Write $x=\cos(2\theta)$ and $t=x^2$. Each harmonic is the odd
Chebyshev polynomial $T_{2r+1}(x)$. Hence $m\le6$ gives
$$
 g=x P(t)=x(t-R)Q(t),\qquad R=\sin^2(2\delta)\in(0,1/4],
 \quad\deg P\le5,\quad\deg Q\le4 .
$$
The only roots on $[-1,1]$ are $0,\pm\sqrt R$ and are simple;
$P(1)\ge4$. Thus $Q>0$ on $[0,1]$. We will use
$$
 \sqrt t\,|P(t)|\le
 \begin{cases}1&0\le t\le R,\\15&R<t\le1.\end{cases}          \tag{1}
$$
An even function of the gap has uniform angular mean equal to
its mean on $0\le\varphi\le\pi/2$ with $x=\sin\varphi$.
In this variable $g=\sum_r(-1)^r a_r\sin((2r+1)\varphi)$.

There are four slopes $s_0=2R Q(0)$ and eight slopes
$s_1=4R\sqrt{1-R}\,Q(R)$, in absolute value with respect to
$\theta$. Put
$$
 H=700u(1/s_0+2/s_1),\qquad S=s_0+\tfrac23 s_1 .
$$
The heat value is
$9.074047957[H+(s_0+2s_1)/(700u)]\ge9.074047957(H+9/H)$
by Cauchy–Schwarz. At $H=44.984$ the latter exceeds 410 and
is increasing thereafter. Therefore $H<44.984$. Another use
of Cauchy–Schwarz yields
$$
 S\ge \frac{700u(1+2/\sqrt3)^2}{H}
    >79.46\,u/1.1\ge79.46 .                                \tag{2}
$$

**Range reduction (heat.py).** For a panel $l\le R\le h$ use
five distinct interpolation knots $v$ outside the panel, with
Lagrange polynomials $\ell_v$. For each such knot use
$$
 0<Q(v)\le
 \begin{cases}
 1/[\sqrt v(l-v)] & v<l,\\
 15/[\sqrt v(v-h)] & v>h .
 \end{cases}
$$
Enclose $\ell_v(0)+(4/3)\sqrt{1-R}\ell_v(R)$ by interval
evaluation. Bound its positive part from above, multiply by the
bound on $Q(v)$, sum and multiply by $2h$. This bounds $S$ from
above. The ten knot lists in heat.py are in units of $10^{-4}$.
A panel is bisected unless some usable list proves its threshold;
the depth limit is a failure condition, not a sampling stop.
The verified strict bounds are:

| Closed range of $R$ | $S$ less than | Leaves | Consequence |
|:---|---:|---:|:---|
| $[0,.018]$ | 79.46 | 6 | excluded |
| $[.018,.0205]$ | 85.22 | 7 | $u<1.18$ |
| $[.0205,.0217]$ | 82.34 | 5 | $u<1.14$ |
| $[.0217,.25]$ | 79.46 | 26 | excluded |

In particular, (2) gives the speed bounds in the last column.
We keep the two central **closed** panels, labeled I and II.

**Near the small roots.** We also certify
$$
 Q(0)>780,\qquad 1-8t\le Q(t)/Q(0)\le1-5t\quad(0\le t\le.041),
 \qquad s_0>36 .                                          \tag{3}
$$
Here are the details to avoid a circular assumption on $Q(0)$.
First put $q_0=\max(Q(0),780)$. Interpolate at zero and four
other knots, using $.21,.51,.80,1$ for the upper test and
$.34,.59,.86,1$ for the lower. Temporarily use the value $q_0$
at zero. At the other knots $v$ the normalized values are
between zero and $15/[780\sqrt v(v-.022)]$. For the normalized
interpolant minus one divided by $t$, the coefficient from zero
is $(\prod_v(1-t/v)-1)/t$ with the removable factor canceled.
The other coefficients are $\ell_v(t)/t$ with the factor from
the zero knot canceled. Interval evaluation on 41 consecutive
bins of width .001 gives upper bound $-5$ for the first test
and lower bound $-8$ for the second. If $Q(0)\le780$, changing
its value to 780 only raises the upper interpolant in this range
since $\ell_0>0$. This would give $Q(R)\le780$ and
$S\le2(.0217)780(1+4/3)<79.46$, impossible. Thus both tests
indeed give (3). For $s_0$ use $Q(R)/Q(0)\le.91$ and
$S\le s_0(1+(4/3)\sqrt{.982}\cdot.91)$.

Using the second list including zero and the same knot bounds,
interval differentiation of the product factors also gives
$P''/Q(0)=(2Q'+(t-R)Q'')/Q(0)<0$ on $[.018,.0217]$.
Consequently on **either** panel $[l,h]$,
$$
 -2P(0)+\tfrac83\sqrt{1-l}\left(lP'(l)-P(l)\right)
 \ge S>79.46 .                                            \tag{4}
$$
In fact $tP'(t)-P(t)$ has derivative $tP''(t)<0$ there,
and at $R$ its value is $RQ(R)>0$. Equation (4) is linear in
$P$ with no unknown root in its coefficients.

## 3. Quadrature estimates

We give common error estimates before using either probe.
Write $b=0.08617333262$ as in [1], and define
$$
 k(w)=\frac1{1+\cosh w},\qquad
 I(r)=\int_0^\infty k\left(\sqrt{x^2+r^2}\right)\,dx .
$$
The kernel is even, so the composition with a square root is
single valued, analytic wherever the denominator does not vanish.
For a real constant $c$ and $z=X+iY$, if
$\sqrt{z^2+c^2}=u+iv$, then $|v|\le|Y|$ and $|u|\ge|X|$
by squaring or by $|z^2+c^2|\le |z|^2+c^2$. Also
$$
 |1+\cosh(u+iv)|=\cosh u+\cos v.
$$
For real $r$ and $|\operatorname{Im}x|\le1.5$ the absolute
integrand is thus at most $\operatorname{sech}(\operatorname{Re}x)$.

Use mesh $h=1/4$ for $x$, summing nodes 0 through 120, with
half weight at zero only and the full weight at 30. Uniform
absolute error is less than $10^{-10}$. Indeed periodize the
even integrand with period $h$, with absolute convergence by
the strip bound. A shift to height $\pm1.5$ bounds the absolute
Fourier coefficient at index $j\ne0$ by
$(\pi/h)\exp(-2\pi\cdot1.5 |j|/h)$, using the integral of
sech. Summing at zero and multiplying by $h/2$ gives full
quadrature error at most $\pi/(\exp(12\pi)-1)$. The discarded
tail is at most $2h e^{-30-h}/(1-e^{-h})$ by $k(w)\le2e^{-w}$
for real $w\ge0$.

For an angular function of period $\pi$ analytic and bounded by
$M_0$ on $|\operatorname{Im}\varphi|\le a$, the error in its
mean on a shifted grid of $2N$ equidistant points is at most
$$
 \frac{2M_0}{e^{4Na}-1}\le \frac{2M_0}{e^{2Na}-1}.          \tag{5}
$$
Shift the Fourier integrals to bound coefficient $j$ by
$M_0 e^{-2a|j|}$; only nonzero multiples of $2N$ contribute to
the error. We use the weaker right-hand bound throughout.
Reflection about $\pi/2$ reduces the midpoint grid to
$\varphi_i=(2i+1)\pi/(4N)$, $0\le i<N$, with equal weights.

For degree $d$ and real-axis bound $M_1$ on a real trigonometric
polynomial $g$, we use
$|\operatorname{Im}g(\varphi+ia)|\le M_1\sinh(d|a|)$.
Indeed $\|g'\|_\infty\le d M_1$: if violated at some point,
choose a translated cosine of frequency $d$ and amplitude
just above $M_1$, agreeing in value and with same derivative
sign but smaller absolute slope there. The difference alternates
sign at consecutive cosine extrema, but has at least three
zeros in the interval with the specified crossing, giving more
than $2d$ zeros in a period, impossible by the polynomial root
bound. Iterate on real derivatives and sum the odd Taylor terms.
The constant case is immediate.

## 4. Current bounds from London response

For the first $n$ temperatures let
$c_i=(T_i-\overline T)/\sum_j(T_j-\overline T)^2$ and
$D_n(w)=\sum_i c_i I(w/(bT_i))$. Then $d_n$ in [1] is the
angular mean of $D_n(|g|)$. This function is nonnegative for
$w\ge0$ because $I(w/(bT))$ is nondecreasing in $T$; pair the
differences in the covariance formula.

**Kernel table (london.py).** On $w\ge0$,
$|D_7''(w)|\le\sum_{i=1}^7|c_i|/(bT_i)^2<60$.
Indeed the radial Hessian of $k(\sqrt{x^2+r^2})$ has eigenvalues
$k''(s)$ and $k'(s)/s$ at radius $s$, with limits at zero.
Both are bounded in modulus by $k(s)$ since
$k'=-k\tanh(s/2)$ and $k''=k(1-\tfrac32\operatorname{sech}^2(s/2))$.
Use $k(s)\le k(x)$ for $x\ge0$ and $\int_0^\infty k(x)dx=1$.
The code encloses $D_7$ at $w=i/400$, $0\le i\le1200$,
subtracts $60/(8\cdot400^2)$ for linear interpolation, and
rounds down in units of $10^{-8}$, clipping below at zero.
The minimum over the knots covering an interval (including
the two outer bracketing knots) bounds $D_7$ from below by
the interpolation error formula and nonnegativity.

**Scaling to the moving root.** Put $x=\sqrt R\,z$ on the
positive arc. Then
$$
 |g|=C z|1-z^2|\frac{Q(Rz^2)}{Q(0)},\qquad
 18\sqrt R\le C=R^{3/2}Q(0)\le
 \frac{3\sqrt3}{2(1-8R/3)}.                                \tag{6}
$$
The first bound is (3); the last uses (1), (3) at
$z=1/\sqrt3$. For $0\le z\le1.32$ we have $Rz^2<.041$.
Divide $R$ into bins of width .0001 and $z$ into bins of width
.001. Use (3), (6) with interval arithmetic, also capping
$|g|$ by one for $z\le1$. For each $R$ bin the program sums
the lower table bounds on all 1320 $z$ bins with weights
$$
 \frac{2\sqrt{R_{\rm left}}}{1000\pi}
$$
since $d\varphi=\sqrt R\,dz/\sqrt{1-Rz^2}$. The unused arc
contributes nonnegatively. The resulting lower bounds for
$d_7$ are 0.01417772 and 0.01535949 on I and II, respectively.
At $s=.85$, using the upper bounds on $u$ in Section 2, the
London formula gives $L_7>0.5361$ at $j=.89$ on I and
$L_7>0.5355$ at $j=.84$ on II. Both exceed
$1.1\cdot0.47478=0.522258$. Monotonicity in $j^2 s^2/u$ and
$j=\alpha u\ge.33$ imply
$$
 \text{I: } .33\le j<.89,\qquad \text{II: } .33\le j<.84 .  \tag{7}
$$

## 5. Two field measurements give a contradiction

Set $c=\pi\cdot1.153852226^2$, $F=0.02511452055\cdot700/
(2\cdot1.153852226)$ and
$$
 W(z)=e^{-z^2/(12c)}-.64 e^{-z^2/c}.
$$
The lower 12 T and upper 1 T bounds give
$$
 \langle W(g/j)\rangle\ge
 (4.424\cdot.9-.64\cdot1.249\cdot1.1)\frac{1.1}{F}
 >0.447954.                                               \tag{8}
$$
Indeed $G(B)=(F/u)\langle e^{-(g/j)^2/(cB)}\rangle$ and
the combined target is positive.

**Linear relaxation (field.py).** For one panel $[l,h]$, set
$$
 (t_1,\ldots,t_6)=(.0066,.172,.470,.735,.940,1),
 \qquad y_i=\sqrt{t_i}|P(t_i)|/j,\quad y_7=1/j.
$$
All variables are nonnegative. Equation (7) and (1) allow
$y_1,y_7\le3.03031$, $y_2,\ldots,y_6\le46$,
and $y_7\ge1/j_{\max}$. Define the linear forms
$$
 p(t)=\sum_{i=1}^6 \frac{e_i y_i}{\sqrt{t_i}}
       \prod_{a\ne i}\frac{t-t_a}{t_i-t_a},\qquad
 z(t)=\sqrt t\,p(t),\qquad e_1=-1,\quad e_i=1\ (i>1).
$$
The signs follow from the location of $R$, so
$p(t)=P(t)/j$ and $z(t)=g/j$ on the positive arc.

Use the following necessary inequalities:
$$
 \begin{aligned}
 -y_7\le z(t)&\le15 y_7,\qquad z(t)\ge0\text{ if }t>.022,\\
 z(1)&\ge4 y_7,\qquad -2p(0)\ge36y_7,\\
 -2p(0)+\tfrac83\sqrt{1-l}\,(lp'(l)-p(l))&\ge79.46 y_7,\\
 p(l)&\le0,\qquad p(h)\ge0 .
 \end{aligned}                                             \tag{9}
$$
In the first line we only impose the tests at
$\sin^2(\pi i/200)$ for $1\le i\le100$, at
$.006,.0063,.0069,.0072$ and at the six knots. Dropping tests
enlarges the allowed set; these samples are not being used to
certify the continuous envelope of a candidate. The next two
lines follow from (3)–(4) and the axial bound. The last follows
from the sign change.

Write each inequality as a row times $y$ at most zero. The
function rows also adds nonnegative combinations that cancel
the first coordinate, using opposite signs in that column.
It may drop near-zero rows and rescale by a positive number.
Only these choices use floating point. In all cases a row is
evaluated by balls, then multiplied by $M=10^7$ and rounded
down componentwise to integer lower bounds. Since $y\ge0$ the
resulting system $Ay\le0$ is necessary regardless of the choices.

**Replacing the integral and the nonlinear terms.** Use $N=1024$
angular nodes as in (5). On the strip $a=.016$,
$|\operatorname{Im}(g/j)|\le(15/.33)\sinh(11a)$, so the
bound $M_0=1.64e^{16}$ is valid for $W(g/j)$: the square
of the last imaginary-part bound divided by $c$ is less
than 16. The error in (5) is below $10^{-6}$.
For each node $i$ take the row for $z(\sin^2\varphi_i)$.
Multiply by $M$ and round each of the first six entries down
with error less than one (checked in tables); the seventh is
zero. Write $P_i$ for the resulting integer row, distinct from
the polynomial $P$. We use $\tilde z_i=P_i y/M$ in the sum.
The change in each argument is below $6\cdot46/M$, and
$|\tilde z_i|\le46$ since $|g/j|\le15/.33$. Each Gaussian
$e^{-v^2/d}$ has derivative bounded by $\sqrt{2/(ed)}$
and second derivative bounded by $2/d$ on the real line.
Thus $|W'|<1$ and $|W''|\le 2(.64+1/12)/c<.36$.

Take the grid $r/H_g$ for $H_g=64$, integers
$-46H_g\le r\le46H_g$. Tabulate integer upper bounds
$V_r\ge B W(r/H_g)$ with $B=2^{28}$ by upward rounding.
Linear interpolation costs at most $.36/(8H_g^2)$ before
scaling. If $W_+$ is the piecewise linear interpolant of
$V_r/B$, then
$$
 \langle W(g/j)\rangle\le\frac1N\sum_i W_+(\tilde z_i)+.000050
                                                               \tag{10}
$$
by adding the three errors $10^{-6}+6\cdot46/M+.36/(8H_g^2)$.
All numerical comparisons here are covered by tables in field.py.

**Covering the continuous box.** Use integer endpoints $L,U$ in
units $1/Z$, $Z=10^5$, enclosing real vectors $y$; no quantization
of $y$ is assumed. In each of seven sweeps of tighten, for every
row $a$ compute $s=-\min_{L\le x\le U}a x$ by endpoint choices.
If $s<0$ the box is empty. For $a_i>0$ the upper endpoint may
be reduced to $L_i+\lceil s/a_i\rceil$ if smaller, and for
$a_i<0$ the lower endpoint increased to
$U_i-\lceil s/|a_i|\rceil$ if larger. Indeed each term can
increase from its minimum by at most $s$. Apply these bounds
simultaneously; crossed endpoints prove emptiness.
A tree node can then split one coordinate at its integer
midpoint, retaining both **closed** children. The recursion visits
both. An empty list leaf must be excluded by contraction.

**Other leaves.** At a nonempty box the certificate may supply
integers $d_i$ with $|d_i|\le D=2048$, one per angle (an empty
slope list encodes zeros). Enclose each $\tilde z_i$ by its linear
extrema on the box, round outward to grid endpoints, and intersect
with $[-46,46]$. On the resulting grid index interval $I_i$ put
$$
 b_i=\max_{r\in I_i}\left(V_r-\frac{B d_i r}{H_g D}\right).
$$
This is integer arithmetic. By linear interpolation,
$W_+(\tilde z_i)\le b_i/B+(d_i/D)\tilde z_i$.
For any nonnegative integer row multipliers $m$ supplied at
this leaf, (10) therefore gives the upper bound
$$
 .000050+\frac{\sum_i b_i}{BN}+
 \frac{\max_{L\le x\le U}(\sum_i d_i P_i-m^t A)x}{ZMDN}.
                                                               \tag{11}
$$
We used $-m^t A y\ge0$, not equality at an optimizer. This
prices any residual coefficients on the whole box. An alternative
leaf (null slopes) proves linear infeasibility if the maximum of
$-m^t A x$ on the box is negative.

The fast verifier checks the interval ends and possible local
maxima of the grid expression. An interior leftmost maximum has
strictly positive incoming difference and nonpositive outgoing
difference. With zero slope one may skip a flat stretch between
a rise and a fall if an interval endpoint attains that value;
otherwise one end of the plateau suffices. The alternative
audit.py just scans the index intervals. It reuses the input
matrices and tables but separately implements box arithmetic,
traversal and comparisons using Python integers and fractions.

The fixed-width arrays in field.py have ample headroom: entries
of $A,P_i$ are checked at most $2M$ in modulus, box coordinates
at most $46Z$, so even the grid-scaled box products are at most
$7\cdot2M\cdot46Z\cdot H_g<2^{56}$. Slope dot products are at
most $2MDN$ and the absolute grid-intercept sum at most
$N(2+46)B$. Products with multipliers, residual supports and final
comparisons use arbitrary precision integers.

| Panel | Nodes | Depth | Empty | Linear exclusion | Field exclusion | Upper in (11), rounded up |
|:---|---:|---:|---:|---:|---:|---:|
| I | 207 | 16 | 7 | 9 | 88 | 0.447668 |
| II | 409 | 20 | 6 | 26 | 173 | 0.447952 |

The trees are field-180.json and field-205.json. In the audit,
the largest upper numerators over a common denominator
$33554432000000000000$ are $15021219642487883427$ and
$15030765755581090409$, respectively. These comparisons include
the error in (10). Both violate (8). This finishes the exclusion
for **every** $m\le6$.

## 6. Existence at seven

For reproducibility the witness of [1] is $u=1.1$,
$\alpha=.502769658581$, $s=.85$ and the following exact
coefficients in order:
$$
 \begin{aligned}
 (&4.137346734637,\ -3.211254001193,\ 3.542413039406,\\
  &-.794748274632,\ -1.056177124160,\ 2.688818881404,\
     -1.306299253815).
 \end{aligned}
$$
The script seven.py forms the odd polynomial in $x$ over the
rationals. SymPy real root isolation [6] with widths at most
$10^{-26}$ yields just zero and a root near $0.14370077883272$
on $[0,1]$, both simple. Reflection gives the negative root and
the required twelve simple angular zeros since none is at an
endpoint $x=\pm1$. The angle $\delta$ is between $4.1310$ and
$4.1311$ degrees. Isolating the roots of the derivative separately
gives five interior critical points on $[0,1]$, only the first
before the positive zero. Ball evaluations give intervening peak
in $(.99977,.99978)$, global peak in $(12.2858,12.2859)$ and
axial value in $(4.00010,4.00011)$.
The two absolute root slopes are twice the absolute polynomial
derivatives times $\sqrt{1-x^2}$. Substituting into the exact
heat formula gives $403.45<K<403.46$.

For the angular quadrature take $N=2500$ and $a=.004$ in (5).
On the strip, $|\operatorname{Im}g|\le
w=\sum_r|a_r|\sinh((2r+1)a)$. Direct substitution gives
$w/(bT_1)<2.5$ and $w^2/(\pi h_{0.5}^2)<1$.
For each real radial quadrature node the square root estimate
of Section 3 now applies to the complex **gap** argument, so
the absolute kernel is at most $1/(1+\cos(2.5))<6$.
The finite radial sum has absolute bound $31\cdot6=186$.
The field kernel is bounded by $e<186$ too. Thus the angular
error is below $10^{-6}$ for each such mean. For depletion
add the real-axis radial error $10^{-10}$ from Section 3.
Compute all 17 values, including both occurrences of 4.6121,
then both slopes. The same $j=\alpha u$ is used in both probes.

The following rounded displays enclose the results:

| Quantity | Enclosure | Quantity | Enclosure |
|:---|:---|:---|:---|
| $L_7$ | $(.5140,.5142)$ | $L_{17}$ | $(.5268,.5270)$ |
| $G(.5)$ | $(.9625,.9627)$ | $G(1)$ | $(1.3387,1.3389)$ |
| $G(2)$ | $(1.9057,1.9060)$ | $G(4)$ | $(2.6731,2.6733)$ |
| $G(6)$ | $(3.1770,3.1772)$ | $G(8)$ | $(3.5348,3.5350)$ |
| $G(10)$ | $(3.8035,3.8037)$ | $G(12)$ | $(4.0142,4.0144)$ |

Using the internal enclosures, the maximum of all eleven
normalized errors is less than 0.93. Thus the witness works,
and the exclusion proves minimality.

## Sources

1. J. Wang, [Physics Commons PC-90275, proposal #2666](https://github.com/OpenRSI-Foundation/physics-commons/issues/2666), statement, formulas, five-term interpolation method and seven-harmonic witness. We use the stipulated model and exact decimals.
2. S. Verret et al., [Intrinsic Cluster-Shaped Density Waves in Cellular Dynamical Mean-Field Theory](https://arxiv.org/pdf/1909.10141v3), Figure 3 and discussion of extra nodes.
3. L. B. Ioffe and A. J. Millis, [D-wave superconductivity in doped Mott insulators](https://arxiv.org/pdf/cond-mat/0112509v1), for the quasiparticle response context.
4. N. R. Lee-Hone et al., [Low energy phenomenology of the overdoped cuprates: Viability of the Landau-BCS paradigm](https://doi.org/10.1103/PhysRevResearch.2.013228), for the dirty d-wave context.
5. [python-flint 0.9.0: real balls](https://python-flint.readthedocs.io/en/latest/arb.html).
6. [SymPy polynomial reference, root isolation](https://docs.sympy.org/latest/modules/polys/reference.html#sympy.polys.polytools.intervals).

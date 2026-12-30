# Mathematical review of the manuscript

**Manuscript:** *Unified Exact Algorithms and Improved Fast Approximations for Kolmogorov-Smirnov and Kuiper Tail Probabilities*

I have worked through the mathematical content of `main.tex`, including the large-deviation rate function, the finite-$n$ expansions, the cyclic reduction of Kuiper's statistic, the transfer-matrix recursion, and the construction of the fitted approximations.

The central mathematical development appears sound. In particular, I find no algebraic error in the derivation of the rate function or its small-$s$ expansion, and the Poisson-embedded transfer-matrix recursion appears mathematically correct.

I do, however, find several errors requiring correction, two gaps in the analytical justification, and some asymptotic claims that are stronger than the derivations support.

Line numbers below refer to the original `main.tex` in the supplied ZIP archive. Equation labels are the LaTeX source labels, for unambiguous identification.

## 1. Definite mathematical errors

### 1.1. Wrong sign in the interpretation of the first-order shift

**Lines 312–320, Section 4, “Shifting the Argument.”**

This is the most conspicuous mathematical error in the paper.

The manuscript correctly obtains the one-sided expansion

$$
P(\sqrt n D_n^+\ge c)
=
e^{-2(c+1/(6\sqrt n))^2}
\bigl(1+O(n^{-1})\bigr).
$$

But it subsequently states that

$$
(\sqrt n D_n^+,\sqrt n D_n^-)
\approx
(M^++\varepsilon,M^-+\varepsilon),
$$

where $\varepsilon=1/(6\sqrt n)$.

The signs in this expression are wrong. If a random variable $X$ has upper-tail function $Q(c)$, then

$$
P(X-\varepsilon\ge c)=Q(c+\varepsilon),
$$

whereas

$$
P(X+\varepsilon\ge c)=Q(c-\varepsilon).
$$

Consequently, the intended approximation is

$$
\boxed{
(\sqrt n D_n^+,\sqrt n D_n^-)
\approx
(M^+-\varepsilon,M^--\varepsilon).
}
$$

The effective *threshold* increases, but the approximated random variable decreases.

The final values

$$
\alpha_{\mathrm{KS}}=\frac16,\qquad
\alpha_{\mathrm{KP}}=\frac13
$$

have the correct signs and do not need changing. The error is in the intervening explanation.

There is also a related error in line 312: $nF_n(u)$ does not decrease continuously between observations. It is constant between observations. The process that decreases is $n(F_n(u)-u)$.

### 1.2. Exceptional endpoint error in Stephens' exact Kuiper formula

**Lines 116–129, equation `eq:kpexact`.**

The stated range of applicability for odd $n$ includes equality:

$$
V\ge\frac{n-1}{2n}.
$$

As written, the formula fails at the particular endpoint $n=3,\ V=1/3$.

Since Kuiper's statistic satisfies

$$
V_n\ge \frac1n,
$$

the exact upper-tail probability there must be

$$
P(V_3\ge 1/3)=1.
$$

However, direct symbolic substitution into the finite sum, interpreting a zero raised to the zeroth power by the polynomial convention, gives the following three terms:

$$
\begin{aligned}
t=0 &: \quad \frac43,\\
t=1 &: \quad -\frac13,\\
t=2 &: \quad -\frac13.
\end{aligned}
$$

Their sum is $2/3$, rather than $1$. Without that convention, the last term contains the undefined expression $0^0$.

The problem is the inclusion of the final summand at this particular endpoint. The right-hand limit as $V\downarrow1/3$ is correct.

**Suggested correction:** explicitly handle the lower support boundaries before applying any finite sum or recursion:

$$
\begin{aligned}
P(V_n\ge V)&=1,\quad V\le 1/n,\\
P(D_n\ge d)&=1,\quad d\le 1/(2n).
\end{aligned}
$$

This also clarifies the complete mathematical specification of the proposed algorithms. Alternatively, use strict inequality in the statement of Stephens' threshold.

### 1.3. Incorrect probability interpretation of the $t=0$ Kuiper summand

**Lines 128–129.**

The manuscript correctly identifies the $t=0$ term as

$$
n(1-V)^{n-1}.
$$

However, this is in general the **expected number of circular spacings exceeding $V$**, not the probability that at least one spacing exceeds $V$.

If $G_1,\ldots,G_n$ are the circular spacings, each has marginal distribution $\operatorname{Beta}(1,n-1)$. Hence

$$
E\left[\sum_{i=1}^n
\mathbf 1_{\{G_i>V\}}\right]
=n(1-V)^{n-1}.
$$

For $V\ge1/2$, the events are mutually exclusive, up to null events, and the expectation equals the union probability. But the range of the stated odd-$n$ formula extends below $1/2$, where multiple spacings can exceed $V$.

The qualification “counted once per spacing” suggests the intended meaning, but the word *probability* should be replaced by *expected number*.

## 2. Gaps in the mathematical derivations

### 2.1. The large-deviation argument needs a discretization step

**Lines 198–210, equation `eq:rate`.**

The manuscript argues that $V_n\ge s$ is a union over all arcs and then invokes the fact that a union of polynomially many events has, to logarithmic accuracy, the probability of the most probable event.

The resulting rate function,

$$
K(s)=\min_{0<\ell<1-s}
\operatorname{KL}(\ell+s\|\ell),
$$

is correct. But the argument as presented skips a necessary step: there are uncountably many arcs.

One might be tempted to restrict attention to arcs with endpoints at observations, of which there are $O(n^2)$. However, these arcs are data-dependent, and the preceding binomial probability calculation applies to fixed, nonrandom arcs.

Fortunately, the gap is easily repaired. Here is a rigorous elementary argument:

1. Introduce a deterministic grid on the circle with spacing $1/n$.
2. Enlarge any arc exhibiting an excess of at least $s$ to an arc with both endpoints on the grid.
3. The empirical mass cannot decrease, and the length increases by at most $2/n$. The enlarged arc therefore exhibits an excess of at least $s-2/n$.
4. There are only $O(n^2)$ such deterministic arcs, so Chernoff's bound and the union bound give
   $$
   P(V_n\ge s)
   \le O(n^2)\exp[-nK(s-2/n)].
   $$
5. For fixed $0<s<1$, smoothness of $K$ implies
   $$
   nK(s-2/n)=nK(s)+O(1).
   $$
6. The complementary lower bound follows by considering just one fixed arc whose length minimizes the KL divergence and applying Stirling's formula.

Together, these establish

$$
\boxed{
\ln P(V_n\ge s)=-nK(s)+O(\ln n).
}
$$

The argument for the Kolmogorov–Smirnov statistic is analogous, requiring only $O(n)$ grid intervals.

I recommend incorporating this argument. It establishes the claimed $O(\ln n)$ remainder, not merely the logarithmic large-deviation limit.

### 2.2. The joint first-order shift does not follow from the marginal shifts

**Lines 304–339, Section 4.**

Even after correcting the signs identified in item 1.1, the argument that

$$
(\sqrt n D_n^+,\sqrt n D_n^-)
\approx
(M^+-\varepsilon,M^--\varepsilon)
$$

to first order is not established by the one-sided expansion.

Knowing the marginal distributions of two random variables to a given asymptotic order does not determine their joint distribution to that order. An additional first-order correction to their dependence structure could change the distributions of both their sum and their maximum.

The statement that the corrections are local and that the extrema occur at well-separated points is plausible motivation, but it is not a sufficient mathematical proof.

**The good news is that the claimed first-order shifts can both be established directly from known asymptotic expansions.**

For Kuiper, the manuscript already does this correctly:

$$
B_1^{\mathrm{KP}}(c)
=-\frac13 Q_{\mathrm{KP}}'(c).
$$

For Kolmogorov–Smirnov, the Pelz–Good expansion provides an equally direct demonstration. Write its limiting CDF as

$$
H_0(c)=1-Q_{\mathrm{KS}}(c)
=\frac{\sqrt{2\pi}}{c}
\sum_{k=1}^{\infty}
e^{-r_k/c^2},
$$

where

$$
r_k=\frac{(2k-1)^2\pi^2}{8}.
$$

The coefficient of $n^{-1/2}$ in the CDF expansion is

$$
H_1(c)=
\frac{\sqrt{2\pi}}{6c^4}
\sum_{k=1}^{\infty}
(2r_k-c^2)e^{-r_k/c^2}.
$$

[Original citations: Pelz–Good expansion (two sources cited in the chat report).]

Differentiating $H_0$ immediately gives

$$
H_1(c)=\frac16H_0'(c),
$$

and consequently

$$
B_1^{\mathrm{KS}}(c)
=-\frac16Q_{\mathrm{KS}}'(c).
$$

This establishes the desired result without any assumption about the joint distribution of the extrema.

I would retain the manuscript's physical interpretation as a heuristic explanation, but use the two known expansions as the actual mathematical justification.

## 3. Problems with the asymptotic order claims

These concern the distinction between two different ways of taking the large-$n$ limit:

- **Central-limit scaling:** $c=\sqrt n\,s$ is held fixed as $n\to\infty$.
- **Large-deviation scaling:** $s>0$ is held fixed as $n\to\infty$, so $c$ grows as $\sqrt n$.

The manuscript occasionally conflates the two.

### 3.1. The error in the Brownian-bridge exponent is not uniformly $O(1/n)$

**Lines 169–172.**

The manuscript states that

$$
n[K(s)-2s^2]\propto c^4/n
$$

is formally $O(1/n)$, but large in the far tail.

More precisely, the expansion derived later in the manuscript gives

$$
n[K(s)-2s^2]
=\frac{4c^4}{9n}
+O\left(\frac{c^6}{n^2}\right).
$$

This is $O(1/n)$ **at fixed $c$**.

At fixed $s$, the same leading correction is

$$
\frac49ns^4,
$$

which grows linearly with $n$.

Also, the introductory statement that at fixed $s$ and large $n$ the probability decays as $e^{-2ns^2}$ is technically incorrect, as the paper subsequently explains.

Suggested replacement:

> The Brownian-bridge approximation predicts a tail proportional to $e^{-2ns^2}$. However, at fixed $s$ the true exponential decay rate is $K(s)$, of which $2s^2$ is only the leading small-$s$ term.

### 3.2. The $O(1/n)$ accuracy claim is not established everywhere

**Lines 353–364, particularly line 361.**

The manuscript claims that the first-order approximation has

> the exponent exact for the far tail and the error everywhere of order $1/n$.

The derivation establishes an $O(1/n)$ error at fixed scaled statistic $c$. It does not establish a uniformly $O(1/n)$ relative error over the full range of $s$.

Getting the large-deviation rate correct does not imply getting the large-deviation prefactor correct.

For example, two distributions with tails

$$
P_1(s)=A(s)e^{-nK(s)}
$$

and

$$
P_2(s)=B(s)e^{-nK(s)}
$$

have identical exponential rates, but their relative discrepancy does not necessarily decrease at all with $n$.

I suggest replacing “everywhere” with “at fixed $c$, in the large-$n$ limit.” The broader practical accuracy can be established empirically, as the manuscript proceeds to do.

### 3.3. The fitted polynomial formally changes the large-deviation rate

**Lines 243–265 and 575–587, equations `eq:ninecoff` and `eq:yexp`.**

This is a somewhat subtle issue with the conceptual basis of the approximation.

Consider the final fitted expression

$$
\widehat P=
Q\left(\tilde c+\frac{\alpha}{\sqrt n}\right)
\exp\left[\frac{y(n,\tilde c)}n\right].
$$

The leading correction contains the term

$$
\frac{a_{02}\tilde c^4}{n}.
$$

At fixed $s$, since

$$
\tilde c^2=\frac{nK(s)}2,
$$

this becomes

$$
\frac{a_{02}\tilde c^4}{n}
=\frac{a_{02}}4nK(s)^2.
$$

It is therefore itself a large-deviation contribution to the exponent, rather than a subleading prefactor correction.

With the fitted correction included, the effective large-deviation rate is

$$
\boxed{
K_{\mathrm{eff}}(s)
=K(s)-\frac{a_{02}}4K(s)^2
}
$$

and analogously for Kuiper with $b_{02}$.

Since both fitted quartic coefficients are nonzero, the final approximation does not formally preserve the exact large-deviation rate in the fixed-$s$, $n\to\infty$ limit.

A separate, much smaller discrepancy arises from replacing the exact $K(s)$ with its nine-coefficient polynomial approximation.

**I do not regard this as a reason to change the practical fitted formula.** The discrepancy may be entirely negligible in the intended probability range. But it does mean that the final formula should not be described as possessing an analytically exact large-deviation exponent. That property belongs to the initial transformation using the exact $K(s)$, before the fitted corrections are applied.

### 3.4. The fitted approximation does not strictly have the stated asymptotic order

**Lines 176, 243–281.**

The polynomial approximation to $K(s)$ is written

$$
K_{\mathrm{poly}}(s)
=h_0s^2+h_1s^4+\cdots.
$$

The fitted $h_0$ in Table 2 differs slightly from the analytically exact value of 2.

Consequently, at fixed $c$,

$$
\tilde c_{\mathrm{poly}}
=c\sqrt{\frac{h_0}{2}}+O(n^{-1}),
$$

rather than

$$
\tilde c=c+O(n^{-1}).
$$

The discrepancy persists as $n\to\infty$.

This is practically insignificant given the quoted coefficients, but strictly inconsistent with a formal claim that the error decreases as a specified inverse power of $n$, unless approximation errors are explicitly excluded from that claim.

I would use the approximation sign $\approx$, rather than equality, in equation `eq:ninecoff`, and distinguish $K_{\mathrm{poly}}$ from $K$. Alternatively, in a future fit, one could constrain $h_0=2$ and possibly $h_1=4/9$.

### 3.5. Boundedness of $y(n,\tilde c)$ does not prove its convergence

**Lines 379–385, equation `eq:y`.**

The manuscript states that if the remaining error is genuinely $O(1/n)$, then

$$
y(n,\tilde c)=
n\ln\frac{P_{\mathrm{exact}}}
{Q(\tilde c+\alpha/\sqrt n)}
$$

should tend to a function $\phi(\tilde c)$.

An $O(1/n)$ remainder by itself establishes only that $y$ remains bounded at fixed $\tilde c$, not that it converges.

Convergence follows if one assumes the existence of a second-order asymptotic expansion. In fact, one can give an explicit expression for the limiting function.

Suppose that

$$
P=Q(c)+\frac{\alpha Q'(c)}{\sqrt n}
+\frac{C_2(c)}n+O(n^{-3/2}).
$$

Using the manuscript's expansion

$$
\tilde c=c+\frac{c^3}{9n}+O(n^{-2}),
$$

Taylor expansion then gives

$$
\begin{aligned}
Q\left(\tilde c+\frac{\alpha}{\sqrt n}\right)
={}&Q(c)+\frac{\alpha Q'(c)}{\sqrt n}\\
&+\frac1n\left[
\frac{c^3}{9}Q'(c)
+\frac{\alpha^2}{2}Q''(c)
\right]+O(n^{-3/2}).
\end{aligned}
$$

It follows that

$$
\boxed{
\phi(c)=
\frac{
C_2(c)-\dfrac{c^3}{9}Q'(c)
-\dfrac{\alpha^2}{2}Q''(c)
}{Q(c)}.
}
$$

This expression might actually be worth including in the paper. It identifies precisely what function is being approximated by the empirical polynomial.

It also makes clear that the leading fitted correction is not necessarily a polynomial in $c^2$; the polynomial remains a useful empirical approximation.

---

## 4. Mathematical issues in the reference algorithm

### 4.1. One of the boundary-crossing equivalences is only almost surely true

**Lines 458–467, equation `eq:ref-ks-events`.**

The manuscript writes

$$
U_{(i)}\ge t
\quad\Longleftrightarrow\quad
N(t)\le i-1.
$$

Because $N(t)$ counts observations in the closed interval $[0,t]$, the exact equivalence is

$$
U_{(i)}>t
\quad\Longleftrightarrow\quad
N(t)\le i-1.
$$

Alternatively, preserving the non-strict inequality on the left requires

$$
U_{(i)}\ge t
\quad\Longleftrightarrow\quad
N(t^-)\le i-1.
$$

Since all checkpoint times are deterministic and the sampling distribution is continuous, the distinction has probability zero and does not affect the resulting probabilities.

The simplest correction is to qualify the equivalences in `eq:ref-ks-events` as holding almost surely.

Similarly, $D_n^-$ is generally approached just before a jump rather than literally attained by the right-continuous empirical process.

### 4.2. Checkpoints outside the unit interval must be discarded

**Lines 461–466, 491–496 and 523–537.**

Some of the checkpoint times in the exact algorithm can be negative or greater than one. Examples are

$$
\frac in-d,\qquad
\frac{i-1}{n}+d,\qquad
\frac{i+1}{n}-V.
$$

The Poisson propagation is defined only on $[0,1]$, so the algorithm as described needs an additional instruction.

For the positive, nontrivial thresholds under consideration, crossing tests outside $[0,1]$ are impossible events and can simply be discarded.

Otherwise, the written instructions to sort all checkpoints and propagate to each of them could lead to negative elapsed times.

This is a small omission in the mathematical specification, not a fundamental error in the recursion.

### 4.3. The fixed-uniform counting process is already Markovian

**Lines 514–516.**

The manuscript says that the counting process for $m$ fixed uniforms is not Markov “in a convenient way.”

It is in fact a time-inhomogeneous Markov pure-birth process with an elementary transition probability. For $0\le u<v\le1$,

$$
N(v)-N(u)\mid N(u)=j
\sim
\operatorname{Binomial}
\left(m-j,\frac{v-u}{1-u}\right).
$$

The advantage of the Poisson embedding is not that it makes the process Markovian, but that it makes its increments **independent and dependent only on the elapsed time**, allowing the transition to be computed as a convolution.

I would state that explicitly. It provides a stronger justification for the elegant Poisson-embedding construction.

### 4.4. The claimed computational complexity does not follow from the stated recursion

**Lines 561–565.**

The manuscript claims a cost of order $n^{3/2}$, arising from $O(n)$ checkpoints and a window of $O(\sqrt n)$ counts.

As described, however, the recursion uses two vectors of length $m+1=O(n)$, and propagation consists of convolutions.

A direct convolution of two such vectors has cost $O(n^2)$, giving an overall cost of $O(n^3)$ for the unoptimized algorithm. The stated $O(n^{3/2})$ complexity must therefore depend on additional properties or optimizations not described.

Moreover, a window of width $O(\sqrt n)$ describes the typical fluctuations of an unconditioned counting process. It does not automatically justify discarding other states, especially when computing rare-event probabilities.

If the implementation truncates or prunes the count vectors or convolution kernels, the paper should explain the truncation criterion and why it preserves relative accuracy in the tail.

I am not asserting that the reported computational timings are wrong. I am flagging the absence of an analytical justification for the claimed complexity.

### 4.5. Nonnegative arithmetic does not by itself guarantee relative accuracy

**Lines 542–545.**

The manuscript argues that because nothing is subtracted, rounding errors remain relative, and the tail is obtained to nearly full double precision “however small it is.”

Avoidance of subtractive cancellation is indeed a major advantage of the method. But nonnegative arithmetic alone does not prevent:

- Underflow of intermediate weights.
- Overflow of intermediate weights or normalization factors.
- Accumulation of relative rounding error.
- Loss of contributions through truncation.

This matters analytically because the unnormalized total weight is $\lambda^m/m!$, which can itself become extremely large or small depending on the choice of $\lambda$.

The paper should specify any rescaling or normalization procedure required by the actual algorithm and qualify “however small it is” by the representable range and control of intermediate weights.

The underlying recurrence remains exact in exact arithmetic.

---

## 5. Additional mathematical corrections and qualifications

### 5.1. The fitted expression can produce probabilities exceeding one

**Equations `eq:newks` and `eq:yexp`, and Table 3.**

The exponential correction ensures positivity but does not ensure that the result is at most one.

This is not merely a hypothetical possibility. The leading constant in the KS correction is positive:

$$
a_{00}>0.
$$

Consider a sequence of thresholds $d=1/n$, for which $\tilde c=O(n^{-1/2})$. The small-argument theta expansion implies that

$$
Q_{\mathrm{KS}}\left(
\tilde c+\frac{\alpha}{\sqrt n}
\right)
=1-O(\sqrt n\,e^{-\kappa n})
$$

for some $\kappa>0$.

Meanwhile, the fitted correction factor is

$$
\exp\left[\frac{y(n,\tilde c)}n\right]
=1+\frac{a_{00}}n+O(n^{-3/2}).
$$

Thus, for sufficiently large $n$, the product exceeds one.

This is outside the principal probability range of interest, but the manuscript also discusses probabilities approaching one.

The final algorithm should explicitly cap its output at 1, in addition to handling the exact support boundaries. The source manuscript does not say whether the implementation already does this.

### 5.2. The least-squares weighting terminology is ambiguous

**Lines 598–602.**

The manuscript says to weight each residual by $1/n_i$.

Its subsequent objective function is correct:

$$
\sum_i
(\ln P_i-\ln\widehat P_i)^2
=
\sum_i\frac{(y_i-\widehat y_i)^2}{n_i^2}.
$$

Thus the residual vector is multiplied by $1/n_i$, but in conventional weighted least-squares terminology the statistical weights are

$$
w_i=\frac1{n_i^2}.
$$

This is not an algebraic error, because the intended objective function is explicitly given. Nevertheless, I would clarify the distinction to avoid an incorrect independent implementation.

### 5.3. The second derivative proves uniqueness but not Newton convergence

**Lines 255–265.**

The manuscript correctly obtains

$$
\frac{\partial^2\mathrm{KL}}{\partial\ell^2}
=s^2\left[
\frac1{a\ell^2}
+\frac1{(1-a)(1-\ell)^2}
\right]>0.
$$

This proves strict convexity and hence that there is at most one minimizer.

Existence of the interior minimizer can also be shown directly from the first derivative:

$$
\lim_{\ell\downarrow0}
\frac{\partial\mathrm{KL}}{\partial\ell}
=-\infty,
$$

and

$$
\lim_{\ell\uparrow1-s}
\frac{\partial\mathrm{KL}}{\partial\ell}
=+\infty.
$$

Together, these establish existence and uniqueness for $0<s<1$.

However, strict convexity alone does not guarantee global convergence of undamped Newton iteration. The reported convergence in two to four steps should remain an empirical observation, rather than be understood as a consequence of convexity.

### 5.4. The $O(s^6)$ remainder in the rate expansion deserves a short explanation

**Lines 219–229, equation `eq:kseries`.**

The derived coefficient is correct:

$$
K(s)=2s^2+\frac49s^4+O(s^6).
$$

But since the calculation explicitly retains terms only through $s^4$, it would superficially appear to establish an $O(s^5)$ remainder.

The stronger remainder follows from the even symmetry of the optimized rate function under a signed extension to negative $s$. In particular,

$$
\operatorname{KL}(\ell+s\|\ell)
=
\operatorname{KL}(1-\ell-s\|1-\ell).
$$

Minimizing both sides establishes $K(s)=K(-s)$. The smooth analytic extension near zero follows by minimizing $\mathrm{KL}/s^2$, which has a nondegenerate minimum at $\ell=1/2$ when $s=0$.

The odd powers therefore vanish.

I would add a sentence explaining this symmetry. The equation itself does not need correction.

### 5.5. The one-sided KS finite sum is not restricted to the far tail

**Line 133.**

The manuscript says that equations `eq:bt` and `eq:kpexact` apply only in the far tail.

In fact, the Birnbaum–Tingey one-sided sum `eq:bt` is valid throughout $0<d<1$. It is the doubling formula `eq:ksdouble` for the **two-sided** probability that is restricted to $d\ge1/2$.

The reference here should be to equations `eq:ksdouble` and `eq:kpexact`.

---

## 6. Derivations independently checked and found correct

For completeness, the following are the principal mathematical results that I checked and for which I found no algebraic errors.

| Mathematical result | Assessment |
|---|---|
| Probability integral transformation | Correct |
| Representation of Kuiper's statistic as the supremum of excess arc mass | Correct |
| Rotational invariance of Kuiper's statistic | Correct |
| Brownian-bridge limiting distributions | Correct |
| Both Jacobi theta transformations | Correct |
| Birnbaum–Tingey finite sum | Correct |
| Exact doubling of the one-sided KS tail for $d\ge1/2$ | Correct |
| Stephens' Kuiper finite sum | Correct apart from the endpoint qualification |
| Common KL rate function for both statistics | Correct, with proof gap noted above |
| Taylor expansion of the Bernoulli KL divergence | Correct |
| Minimizing displacement $\delta=-s/3$ | Correct |
| Quartic rate coefficient $4/9$ | Correct |
| Transformation $\tilde c=\sqrt{nK(s)/2}$ | Correct |
| All three KL derivative and rearrangement formulas | Correct |
| First-order one-sided KS shift | Correct |
| Differentiation of the limiting Kuiper tail | Correct |
| First-order shift constants $1/6$ and $1/3$ | Correct |
| Cyclic reduction of the Kuiper statistic | Correct |
| Probability $1/n$ of selecting the minimizing origin | Correct |
| Hard constraints in the Kuiper checkpoint formulation | Correct |
| Poisson embedding and cancellation of exponential factors | Correct |
| Final normalization factors for both recursions | Correct |
| Logarithmic least-squares fitting objective | Correct |
| DKW upper bound for the Kuiper tail | Correct |

I give some details of my independent algebraic checks for the particularly important results below.

### 6.1. The KL minimization

The manuscript's expansion around $\ell=1/2+\delta$ is

$$
\mathrm{KL}
=2s^2+8s^2\delta^2
+\frac{16}{3}s^3\delta
+\frac43s^4+\cdots.
$$

Differentiating with respect to $\delta$ gives

$$
16s^2\delta+\frac{16}{3}s^3=0,
$$

hence $\delta=-s/3$.

Substitution gives the quartic coefficient

$$
\frac89-\frac{16}{9}+\frac{12}{9}
=\frac49.
$$

The subsequent square-root expansion also checks:

$$
\sqrt{\frac{nK(s)}2}
=\sqrt n\,s
\sqrt{1+\frac29s^2+O(s^4)}
=\sqrt n\,s
\left[1+\frac19s^2+O(s^4)\right].
$$

There are no missing factors or sign errors here.

### 6.2. The KL derivative formulas

Writing $a=\ell+s$, direct differentiation at fixed $s$ gives

$$
\frac{d}{d\ell}\mathrm{KL}
=
\ln\frac{a}{\ell}
-\ln\frac{1-a}{1-\ell}
-\frac{s}{\ell}
-\frac{s}{1-\ell}.
$$

This is exactly

$$
h(s/\ell)-h(-s/(1-\ell))
$$

with the manuscript's definition $h(x)=\ln(1+x)-x$.

Differentiating once more gives

$$
\frac{s^2}{a\ell^2}
+\frac{s^2}{(1-a)(1-\ell)^2},
$$

confirming the second derivative.

The rearrangement of the KL divergence itself in terms of $h(x)$ is also algebraically exact.

### 6.3. The Jacobi transformation for Kuiper

This is a place where factors of two and powers of $\pi$ could easily be wrong. They are not.

Define

$$
\Theta(c)=
\sum_{j=-\infty}^{\infty}e^{-2j^2c^2}.
$$

The limiting Kuiper tail can be written

$$
Q_{\mathrm{KP}}(c)
=1-\Theta(c)-c\Theta'(c).
$$

Poisson summation gives

$$
\Theta(c)=
\frac{\sqrt{\pi/2}}c
\sum_{k=-\infty}^{\infty}
e^{-k^2\pi^2/(2c^2)}.
$$

Taking the derivative and pairing positive and negative indices yields

$$
Q_{\mathrm{KP}}(c)
=1-\frac{\sqrt2\,\pi^{5/2}}{c^3}
\sum_{k=1}^{\infty}
k^2e^{-k^2\pi^2/(2c^2)}.
$$

This agrees exactly with `eq:kpxform`.

### 6.4. The cyclic reduction and its normalization

I checked the cyclic argument especially carefully, since it is central to the unified exact algorithm.

Choosing a sample point uniformly as the origin leaves $n-1$ independent uniform observations relative to that origin. Exactly one of the $n$ possible origins is the minimizing origin, almost surely.

At that origin, the hard constraints are indeed

$$
U_{(i)}\le\frac in,
\qquad i=1,\ldots,n-1.
$$

The heights immediately following the jumps are

$$
\frac{i+1}{n}-U_{(i)}.
$$

The jump at the origin has height $1/n$, which can be omitted from the crossing tests when $V>1/n$.

Thus the manuscript's exact result

$$
\begin{aligned}
P(V_n\ge V)=n\,P\Bigl(
&N(i/n)\ge i\quad\forall i,\\
&N((i+1)/n-V)\ge i
\quad\text{for some }i
\Bigr)
\end{aligned}
$$

has the correct inequalities, indices, and factor of $n$.

I find no substantive error in this derivation.

### 6.5. The Poisson-embedded transfer matrix

For a partition of the time interval into lengths $L_r$, with corresponding count increments $d_r$, the joint Poisson weight is

$$
\prod_r
e^{-\lambda L_r}
\frac{(\lambda L_r)^{d_r}}{d_r!}.
$$

Since

$$
\sum_r L_r=1,\qquad
\sum_r d_r=m,
$$

conditioning on the terminal count $m$ gives

$$
\begin{aligned}
&\frac{
e^{-\lambda}\lambda^m
\displaystyle\prod_r L_r^{d_r}/d_r!
}{
e^{-\lambda}\lambda^m/m!
}\\[4pt]
&\hspace{2cm}
=m!\prod_r\frac{L_r^{d_r}}{d_r!}.
\end{aligned}
$$

This is exactly the multinomial probability required for $m$ independent uniforms.

Consequently, the normalization factors

$$
P_{\mathrm{KS}}=\frac{m!}{\lambda^m}b_m
$$

and

$$
P_{\mathrm{KP}}=
n\frac{m!}{\lambda^m}b_m
$$

are both correct.

I also verified that transferring crossed paths from $a$ to $b$, while applying the Kuiper hard constraints to both vectors, counts the union of crossing events without double counting.

### 6.6. The DKW bound for Kuiper

**Lines 708–709.**

This bound might at first appear questionable because the remaining $n-1$ points must satisfy the hard constraint. However, dropping that constraint is legitimate for an upper bound.

Put $m=n-1$. Then, for the crossing heights,

$$
\begin{aligned}
\frac{i+1}{n}-U_{(i)}
&=\frac mn\left(\frac im-U_{(i)}\right)
+\frac{1-U_{(i)}}n\\
&\le\frac mnD_m^++\frac1n.
\end{aligned}
$$

Therefore, crossing $V$ requires

$$
D_m^+\ge\frac{nV-1}{n-1}.
$$

Applying DKW and multiplying by the cyclic normalization factor $n$ indeed yields

$$
\boxed{
P(V_n\ge V)
\le
2n\exp\left[
-\frac{2(nV-1)^2}{n-1}
\right]
}
$$

for $V\ge1/n$.

The bound in the manuscript is correct.

---

## 7. Minor mathematical wording and typographical errors

I have generally ignored ordinary prose and stylistic issues, but noticed the following in or immediately adjacent to mathematical discussions.

| Source line | Correction |
|---|---|
| 170 | “the the true so-called” → “the true so-called” |
| 181 | “$K(s)$ the the Kullback–Leibler divergence” → “$K(s)$ and the Kullback–Leibler divergence” |
| 428 | “for $N$ sample” → “for $N$ independent samples” |
| 452 | “Durbin's reduction has makes it possible” → “Durbin's reduction makes it possible” |
| 604 | “would equalizes” → “would equalize” |
| 699 | “Approximate anges” → “Approximate ranges” |
| 767 | Duplicate `\end{document}` |

In addition, the exact relative standard error for a Monte Carlo estimate of a probability $p$, based on $N$ independent realizations, is

$$
\sqrt{\frac{1-p}{Np}},
$$

rather than simply $(Np)^{-1/2}$. The latter is a perfectly appropriate small-$p$ approximation, so this is only a minor qualification.

---

## 8. Overall referee assessment of the mathematics

**I find no fatal mathematical flaw in the manuscript.** In particular, the two most important analytical developments—the common large-deviation transformation and the unified exact, non-subtractive transfer-matrix recursion—survive independent scrutiny.

My principal recommendations, in order of importance, are:

1. Correct the sign error in the interpretation of the first-order shifts.
2. Establish the KS and Kuiper shifts from their known expansions rather than infer them from the one-sided marginal distributions.
3. Complete the proof of the large-deviation rate by adding the deterministic grid argument.
4. Distinguish carefully between fixed-$c$ and fixed-$s$ asymptotics, and qualify the claimed exactness of the final fitted exponent.
5. Correct the endpoint exception in Stephens' finite sum and specify the support boundaries.
6. Explain the truncation, normalization, and computational complexity of the reference recursion.

The remaining items are relatively minor.

**Scope of this review:** I inspected the entire LaTeX manuscript and performed analytical derivations and symbolic checks only. I did not run any numerical tests, reproduce any fitted coefficients, examine the accuracy plots, or assess the reported numerical performance. I cross-checked selected inherited formulas against external mathematical sources, including the strict threshold convention used in the [Astropy implementation](https://docs.astropy.org/en/stable/_modules/astropy/stats/funcs.html#kuiper_false_positive_probability), but have not yet performed a systematic bibliography audit or rederived every classical distribution theorem from first principles.

From the mathematical standpoint, I would recommend revision rather than rejection. The corrections identified above should not require a redesign of the proposed method.

# Reply to reviewer

I've gone through all of the reviewer's items against your `main.tex` and the code. Below are the ones I agree are real errors, plus one more that the reviewer missed. Each "Change from" text is copied from your file, so you can search for it.

## 1. Wrong sign in the shift argument (review 1.1)

I agree. P(√n D⁺ ≥ c) = Q(c + ε) means √n D⁺ behaves like M⁺ − ε, not M⁺ + ε. The process that decreases between observations is n(F_n − u), not nF_n. Your final values α = 1/6 and 1/3 are unaffected.

Change from:
```latex
The process $nF_n(u)$ jumps up by one at each observation and decreases continuously in between,
and this discreteness raises the effective level of the supremum by one sixth of an observation:
```
Change to:
```latex
The process $n\bigl(F_n(u)-u\bigr)$ jumps up by one at each observation and decreases continuously in between,
and this discreteness raises the effective threshold for the supremum by one sixth of an observation:
```
Change from:
```latex
$(\sqrt n\, D_n^+,\ \sqrt n\, D_n^-) \approx (M^+ + \varepsilon,\ M^- + \varepsilon)$, where
```
Change to:
```latex
$(\sqrt n\, D_n^+,\ \sqrt n\, D_n^-) \approx (M^+ - \varepsilon,\ M^- - \varepsilon)$ in distribution, where
```

## 2. The point where P = 1 exactly, and a related bug in your code (review 1.2 and 5.1)

I agree, and it's a real bug in your fast code: `p_KP(1/3, 3)` returns 0.667, though the true value (and `p_KS_KP_reference`) is 1. In floating point, 1 − 1/3 − 2/3 comes out as about 5.6×10⁻¹⁷ instead of 0. The `b > 0` test therefore keeps a term with 0⁰ that should be dropped. This happens only at V = 1/n, and only n = 3 has that value inside Stephens' range.

Change from:
```latex
\paragraph{Kuiper, above Stephens' threshold.}  For $V \ge \tfrac12$ ($n$ even) or
$V \ge (n-1)/(2n)$ ($n$ odd), Stephens \cite{Stephens1965} gives
```
Change to:
```latex
\paragraph{Kuiper, above Stephens' threshold.}  Since $V_n \ge 1/n$ always, $P(V_n \ge V) = 1$ for
$V \le 1/n$ (likewise $P(D_n \ge d) = 1$ for $d \le 1/(2n)$).  For $V > 1/n$ and $V \ge \tfrac12$
($n$ even) or $V \ge (n-1)/(2n)$ ($n$ odd), Stephens \cite{Stephens1965} gives
```
Change from:
```latex
library. Each one chooses among four regimes, summarized in Table~\ref{tab:regimes}. Write $s$ for
```
Change to:
```latex
library. Each one first returns $1$ when $d \le 1/(2n)$ or $V \le 1/n$, where the tail probability is
exactly one; otherwise it chooses among four regimes, summarized in Table~\ref{tab:regimes}, with the
fitted formula capped at $1$. Write $s$ for
```
Your code already caps the fitted formula at 1 (`min(1.0, …)`). The code change is one line in each function:
```python
# in p_KS, replace   if d <= 0: return 1.0   with
    if d <= 0.5 / n: return 1.0
# in p_KP, replace   if V <= 0: return 1.0   with
    if V <= 1.0 / n: return 1.0
```

## 3. The t = 0 term is an expected number, not a probability (review 1.3)

I agree. Two spacings can both exceed V when V < ½, which is inside the odd-n range.

Change from:
```latex
The $t = 0$ term is $n(1-V)^{n-1}$, the probability that some spacing between consecutive points on
the circle exceeds $V$, counted once per spacing.
```
Change to:
```latex
The $t = 0$ term is $n(1-V)^{n-1}$, the expected number of spacings between consecutive points on
the circle that exceed $V$ (for $V \ge \tfrac12$, at most one can, so it is the probability that one does).
```

## 4. "The probability decays as e^{−2ns²}" (review 3.1)

I agree; as written the sentence says the opposite of what it means.

Change from:
```latex
First, In the far tail, at fixed $s$ and large $n$, the probability decays as
$e^{-2ns^2}.$ But this is only the leading order in $s$ of the the true so-called rate function $K(s)$ such that the tail decays as $e^{-nK(s)}$. Using
$e^{-2c^2} = e^{-2ns^2}$ therefore makes an error $n\,[K(s) - 2s^2] \propto c^4/n$ in the
exponent: formally $O(1/n)$, but large in the far tail.
```
Change to:
```latex
First, the Brownian-bridge limit predicts a tail proportional to $e^{-2ns^2}$.  But in the far tail,
at fixed $s$ and large $n$, the true decay is $e^{-nK(s)}$, where $K(s)$ is the so-called rate function,
of which $2s^2$ is only the leading small-$s$ term.  Using
$e^{-2c^2} = e^{-2ns^2}$ therefore makes an error $n\,[K(s) - 2s^2] \approx \tfrac49 c^4/n$ in the
exponent: $O(1/n)$ at fixed $c$, but growing like $n s^4$ at fixed $s$.
```

## 5. "The error everywhere of order 1/n" (review 3.2)

I agree. That order of error is shown only at fixed c.

Change from:
```latex
with the exponent exact for the far tail and the error everywhere of order $1/n$.
```
Change to:
```latex
with the exponent exact for the far tail and, at fixed $c$, an error of order $1/n$.
```
Change from:
```latex
The error in our final formulas will then be $O(n^{-3/2})$ plus any fitting error.
```
Change to:
```latex
At fixed $c$, the error in our final formulas will then be $O(n^{-3/2})$ plus any fitting error.
```

## 6. Wrong equation cited for "only in the far tail" (review 5.5)

I agree. The one-sided sum (eq:bt) holds for all d; it's the doubling formula that needs d ≥ ½.

Change from:
```latex
while equations \eqref{eq:bt} and \eqref{eq:kpexact} apply only in the far tail.
```
Change to:
```latex
while equations \eqref{eq:ksdouble} and \eqref{eq:kpexact} apply only in the far tail.
```

## 7. Checkpoints outside (0, 1) (review 4.2)

I agree; following the instructions literally would give negative elapsed times. The code already discards these checkpoints.

Change from:
```latex
We can thus construct the recursion. First merge all the checkpoint times into one sorted list.
```
Change to:
```latex
We can thus construct the recursion. First merge all the checkpoint times that lie in $(0,1)$ into
one sorted list (a crossing test outside that interval can never be passed, so it is simply dropped).
```

## 8. "Not Markov" (review 4.3)

I agree. The fixed-m counting process is already Markov. What the Poisson embedding gains is increments that don't depend on the current count, which turns each step into a convolution.

Change from:
```latex
We make use of a Poisson embedding. $N(t)$ for $m$ fixed uniforms is not Markov in a convenient way,
but it becomes so after a standard trick.
```
Change to:
```latex
We make use of a Poisson embedding. $N(t)$ for $m$ fixed uniforms is already Markov, but its
increments are binomial with parameters that depend on the current count.  A standard trick makes them
independent of the count, so that each propagation step becomes a convolution.
```

## 9. The n^{3/2} cost and "however small it is" (review 4.4 and 4.5)

I agree that these claims aren't supported as written. The windowing, kernel cutoff, truncation bound and scaling they depend on are in the reference code, but the paper doesn't describe them. Without them, the recursion as written costs O(n³).

Change from:
```latex
nonnegative and nothing is ever subtracted, rounding errors stay relative. The tail is obtained
directly, to nearly full double precision, however small it is. This is the essential difference
```
Change to:
```latex
nonnegative and nothing is ever subtracted, rounding errors stay relative.  With each vector
renormalized after every step and its logarithmic scale carried separately, the tail is obtained
directly, to nearly full double precision, down to the floating-point underflow limit near
$10^{-308}$. This is the essential difference
```
Change from:
```latex
The computational cost is about $2n$ checkpoints, each a short convolution over a window of order
        $\sqrt n$ counts, give a cost of order $n^{3/2}$ per value of $(n, s)$. In single-threaded
```
Change to:
```latex
As written above, the vectors have length $m+1$ and the cost would be $O(n^3)$.  The reference
implementation reduces this in two ways that do not affect the accuracy.  First, since $\lambda L = O(1)$
between checkpoints, the kernel $\phi_L$ is cut off where its terms fall below the double-precision
underflow level, leaving a few dozen terms.  Second, the vector $a$ is nonzero only between the two
boundaries, a window of about $ns$ counts.  The vector $b$ has only a lower boundary.  For
Kolmogorov--Smirnov it is summed in closed form after crossing; for Kuiper it is truncated about
$12/s$ counts above the crossing level, the discarded weight is bounded rigorously by its
unconstrained continuation weight, and the cutoff is raised until that bound is below $10^{-12}$ of the
answer.  With $s = c/\sqrt n$ both windows are $O(\sqrt n)$ counts, so the cost is about $2n$
checkpoints, each a short convolution over $O(\sqrt n)$ counts, or order $n^{3/2}$ per value of
$(n, s)$. In single-threaded
```

## 10. Not from the reviewer: the accuracy sentence is now wrong

I re-checked §Accuracy with the refit coefficients now in your Table `tab:coeff` and Table `tab:Kpoly`. For 10⁻⁸ ≤ p < 0.5:

- Kuiper's largest errors are at n ≈ 20–60, up to 8.9×10⁻⁴ at n = 40. K–S's largest is 8.3×10⁻⁴ at n = 13.
- For n ≥ 200, Kuiper reaches 2.3×10⁻⁴ at n = 400–700, with p ≈ 10⁻⁸. K–S stays at or below 1.0×10⁻⁴ there.

The 0.5 ≤ p < 1 and p < 10⁻⁸ statements still hold: 0.78% and 1.38%; 6.6×10⁻³ at n = 140 and 1.9×10⁻³ at n = 200.

Change from:
```latex
at $n = 13$--$25$. Figures \ref{fig:KSacc} and \ref{fig:KPacc} plot the relative error for representative values of $n$, for $p$ in this range.  For $n \ge 200$ the error is below $2\times10^{-4}$.
```
Change to:
```latex
at $n = 13$--$60$. Figures \ref{fig:KSacc} and \ref{fig:KPacc} plot the relative error for representative values of $n$, for $p$ in this range.  For $n \ge 200$ the error is below $2.5\times10^{-4}$.
```

## Items not treated as errors

These are proof-level refinements or nuances, and none makes a statement in the paper false at the level of a practical statistics paper:

- 2.1: the grid argument for the rate function;
- 2.2: proving the joint shift (a few words citing Pelz–Good would be the cheap option, if you want one);
- 3.3: the a₀₂ term slightly changing the effective rate, which isn't claimed anywhere;
- 3.4: h₀ ≠ 2 by 10⁻¹¹;
- 3.5: boundedness versus convergence of y;
- 4.1: "almost surely";
- 5.2: what "weight" means in least squares;
- 5.3: Newton convergence;
- 5.4: the s⁶ remainder;
- the Monte Carlo standard error √((1−p)/(Np)).

## Typos to fix in passing

The reviewer also found these: "the the" (twice), "has makes", "would equalizes", "for $N$ sample", "anges", and the duplicate `\end{document}` at the end.

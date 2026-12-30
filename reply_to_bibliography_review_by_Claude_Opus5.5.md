# Reply to bibliography review

I've checked the review's factual claims myself: SciPy's code, Astropy's code, Durbin §5.3, and the bibliographic details of every reference I suggest adding. I agree with most of the review. Below are the changes, each with its "Change from" text copied from your `main.tex`, followed by the new `.bib` entries.

## Changes to `main.tex`

### 1. How SciPy computes K–S (review 1.1): agree

I read `_kolmogn` in SciPy 1.18.1, and the reviewer is right.

- **For n ≤ 140:** exact formulas near the ends of the range, then Durbin's matrix method, then Pomeranz's recursion, then twice the one-sided Smirnov tail. That last one is exact only for d ≥ ½.
- **For n > 140:** the tail uses twice the one-sided tail once nd² ≥ 2.2. Otherwise it computes 1 − CDF, using Durbin's matrix method or Pelz–Good.

Your measured discrepancies in the next sentence still stand.

Change from:
```latex
two-sided distribution (\texttt{scipy.stats.kstwo}) using the methods of Simard and
L'Ecuyer \cite{SimardLEcuyer2011}. These are computationally exact for $n \le 140$, through
Pomeranz's recursion \cite{Pomeranz1974}. For larger $n$ SciPy switches to the Pelz--Good asymptotic
series \cite{PelzGood1976} in the body and to twice the one-sided tail in the far tail. Against the
```
Change to:
```latex
two-sided distribution (\texttt{scipy.stats.kstwo}) using the hybrid scheme of Simard and
L'Ecuyer \cite{SimardLEcuyer2011}.  Depending on both $n$ and $d$, it uses exact formulas near the
ends of the range, Durbin's matrix algorithm \cite{Durbin1973}, Pomeranz's recursion \cite{Pomeranz1974},
the Pelz--Good asymptotic series \cite{PelzGood1976}, or twice the one-sided tail (exact for
$d \ge \tfrac12$, and an extremely accurate approximation otherwise).  For $n \le 140$, exact methods
cover most of the range.  Against the
```

### 2. Astropy (review 1.5): agree

Astropy 8.0.3's `kuiper_false_positive_probability` uses four formulas, following Paltani (2004):

- exact formulas for V < 2/n and for 2/n ≤ V < 3/n;
- Stephens' upper-tail sum, with a strict inequality at the threshold;
- the two-term asymptotic series in between.

Change from:
```latex
For Kuiper's statistic, however, there is no comparable publicly available resource. SciPy has no Kuiper distribution, and the other implementations we are aware of (e.g. Astropy) provide only Stephens' upper-tail sum~\eqref{eq:kpexact} and the asymptotic series.
```
Change to:
```latex
For Kuiper's statistic, however, there is no comparable publicly available resource.  SciPy has no
Kuiper distribution.  Astropy \cite{Astropy2022}, following Paltani \cite{Paltani2004}, combines exact
formulas for $V < 3/n$, Stephens' upper-tail sum~\eqref{eq:kpexact}, and the two-term asymptotic series
in between; it is therefore exact only at the two ends of the distribution.
```

### 3. The "forgotten" claim (review 1.6): agree, in a narrower form

Boundary-crossing methods have kept developing. For example, the R package KSgeneral, which implements Dimitrova, Kaishev and Tan's method, contains functions for p-values of the one-sample and two-sample Kolmogorov–Smirnov tests and the two-sample Kuiper test (per its CRAN description). That covers two-sample Kuiper only, so the narrower claim about one-sample Kuiper still holds. I didn't cite Koziol (1996), because I couldn't verify it.

Change from:
```latex
These results have historical citations, but, as far as we can tell, have been otherwise forgotten. We know of no public implementation of Durbin's exact Kuiper distribution.
```
Change to:
```latex
Boundary-crossing algorithms have continued to develop since then
\cite{KhmaladzeShinjikashvili2001,MoscovichNadler2017,Dimitrova2020}; the R package \texttt{KSgeneral},
which implements the method of \cite{Dimitrova2020}, now also computes two-sample Kuiper $p$-values.
But Durbin's reduction does not appear to have been exploited for the one-sample Kuiper distribution:
we know of no public implementation of his exact result.
```

### 4. Prior work on the Poisson recursion (review 1.3): agree strongly

This is the most important item. Moscovich and Nadler describe their starting point as the recursion of Khmaladze and Shinjikashvili, whose direct application is an O(n³) algorithm. Their key observation is that this recursion amounts to at most 2n truncated linear convolutions. They use a Poisson process of intensity n, which is our λ = m choice. What appears to be ours is the second weight vector, which tracks paths that have crossed so the tail comes out directly, together with Durbin's reduction for Kuiper. As the reviewer advises, the wording below doesn't claim priority outright.

Change from:
```latex
to the next, and apply each condition as it is reached. This is No\'e's
recursion \cite{NoeVandewiele1968,Noe1972}, extended as follows.
```
Change to:
```latex
to the next, and apply each condition as it is reached.  This approach goes back to the recursions of
No\'e and Vandewiele \cite{NoeVandewiele1968} and No\'e \cite{Noe1972}.  Its formulation with a
conditioned Poisson process, propagated by convolutions, is due to Khmaladze and Shinjikashvili
\cite{KhmaladzeShinjikashvili2001}; Moscovich and Nadler \cite{MoscovichNadler2017} showed that the
convolutions can be done by FFT in $O(n^2\log n)$ operations.  Those methods compute the probability of
\emph{not} crossing, so a small tail again comes out as $1$ minus something.  Here we combine the
propagation with Durbin's cyclic reduction and carry two vectors, for paths that have and have not yet
crossed, so that the tail is computed directly, without subtraction, for both statistics.  (We use
direct rather than FFT convolution, because FFT rounding errors are absolute rather than relative.)
```

### 5. The source of Kuiper's n^{−1/2} term (review 2.2 and 2.5): agree

Durbin's eq. (5.3.4) attributes the second term of the expansion to Kuiper's 1960 paper (his ref. [78]). He credits Stephens (1965) with the exact distribution, not the expansion, so I'd drop Stephens here.

Change from:
```latex
explicitly \cite{Kuiper1960,Stephens1965}:
```
Change to:
```latex
explicitly by Kuiper \cite{Kuiper1960} (see also \cite[eq.~(5.3.4)]{Durbin1973}):
```

### 6. Vrbik (review 1.4): agree to add the 2020 paper

The paper is Vrbik, J. (2020), "Deriving CDF of Kolmogorov-Smirnov Test Statistic", *Applied Mathematics* 11, 227–246, doi:10.4236/am.2020.113018. The reviewer reports that its eq. (71) gives the shift 1/(6√n); I haven't checked that equation myself. I also left out the reviewer's suggested Pelz–Good citation for the shift, because I haven't checked the coefficient in Pelz and Good's paper.

Change from:
```latex
requires.  For the Kolmogorov--Smirnov statistic the shift $\tfrac16$ agrees with Vrbik
\cite{Vrbik2018}.
```
Change to:
```latex
requires.  For the Kolmogorov--Smirnov statistic the shift $\tfrac16$ agrees with Vrbik
\cite{Vrbik2018,Vrbik2020}.
```

### 7. Sanov's theorem (review 1.7): a few words

The citation is fine. It just shouldn't seem to establish the O(ln n) remainder.

Change from:
```latex
have the same rate too, so $K(s)$ governs both $D_n$ and $V_n$.  (This is a simple case of Sanov's
theorem \cite{DemboZeitouni1998}.)
```
Change to:
```latex
have the same rate too, so $K(s)$ governs both $D_n$ and $V_n$.  (The rate itself is a simple case of
Sanov's theorem \cite{DemboZeitouni1998}; the $O(\ln n)$ remainder follows from a union bound over
arcs with endpoints on a fixed grid of spacing $1/n$.)
```

### No change needed

- **Durbin (1973), review 1.2.** Confirmed. I'd also checked §5.2 myself earlier.
- **The unused `Renyi1953` entry.** BibTeX doesn't print uncited entries, so it's harmless.

## New entries for `sample.bib`

I checked the details against publisher, index or arXiv pages. The one exception is the page range for Khmaladze and Shinjikashvili: 702–716 comes from the reviewer, and I only confirmed the volume, issue and DOI. Astropy's own docstring cites Paltani as "v.240, p.789-790", which is a typo; the correct reference is below.

```bibtex
@article{KhmaladzeShinjikashvili2001,
  author  = {Khmaladze, Estate and Shinjikashvili, Eka},
  title   = {Calculation of Noncrossing Probabilities for {P}oisson Processes and Its Corollaries},
  journal = {Advances in Applied Probability},
  volume  = {33},
  number  = {3},
  pages   = {702--716},
  year    = {2001},
  doi     = {10.1239/aap/1005091361}
}

@article{MoscovichNadler2017,
  author  = {Moscovich, Amit and Nadler, Boaz},
  title   = {Fast Calculation of Boundary Crossing Probabilities for {P}oisson Processes},
  journal = {Statistics \& Probability Letters},
  volume  = {123},
  pages   = {177--182},
  year    = {2017},
  doi     = {10.1016/j.spl.2016.11.027}
}

@article{Vrbik2020,
  author  = {Vrbik, Jan},
  title   = {Deriving {CDF} of {K}olmogorov--{S}mirnov Test Statistic},
  journal = {Applied Mathematics},
  volume  = {11},
  pages   = {227--246},
  year    = {2020},
  doi     = {10.4236/am.2020.113018}
}

@article{Dimitrova2020,
  author  = {Dimitrova, Dimitrina S. and Kaishev, Vladimir K. and Tan, Senren},
  title   = {Computing the {K}olmogorov--{S}mirnov Distribution When the Underlying {CDF} is Purely
             Discrete, Mixed, or Continuous},
  journal = {Journal of Statistical Software},
  volume  = {95},
  number  = {10},
  pages   = {1--42},
  year    = {2020},
  doi     = {10.18637/jss.v095.i10}
}

@article{Astropy2022,
  author  = {{Astropy Collaboration} and Price-Whelan, Adrian M. and Lim, Pey Lian and others},
  title   = {The {A}stropy Project: Sustaining and Growing a Community-oriented Open-source Project
             and the Latest Major Release (v5.0) of the Core Package},
  journal = {The Astrophysical Journal},
  volume  = {935},
  number  = {2},
  pages   = {167},
  year    = {2022},
  doi     = {10.3847/1538-4357/ac7c74}
}

@article{Paltani2004,
  author  = {Paltani, S.},
  title   = {Searching for Periods in {X}-ray Observations Using {K}uiper's Test. {A}pplication to the
             {ROSAT PSPC} Archive},
  journal = {Astronomy and Astrophysics},
  volume  = {420},
  pages   = {789--797},
  year    = {2004},
  doi     = {10.1051/0004-6361:20034220}
}
```

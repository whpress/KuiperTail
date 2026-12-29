# Good (fast in regimes of typical interest) approximate functions for
# stand-alone Upper-tail probabilities for the Kolmogorov-Smirnov D_n and Kuiper V_n statistics.
#   p_KS(d, n) = P(D_n >= d),   p_KP(V, n) = P(V_n >= V)
# See paper Section 7.
# Fitted for n >= 5 and p <= 0.5.  Needs only numpy and math.
# Regimes (s = d or V; s* = Stephens' threshold: 1/2, or (n-1)/(2n) for Kuiper with n odd):
#   s <= 1/(2n) (KS) or 1/n (KP): P = 1 exactly;  s >= 1: P = 0
#   s >= s*, or s >= 0.4 with n >= 13:  finite sums
#       KS: 2 x Birnbaum-Tingey one-sided sum.  Exact for d >= 1/2; for 0.4 <= d < 1/2 it is high by
#           P(D+ >= d, D- >= d) <= P(V_n >= 2d), which is checked on every call (Stephens' sum, exact at 2d).
#       KP: Stephens (1965) sum.  Exact for V >= s*; for 0.4 <= V < s*, n >= 13, verified numerically.
#       Either returns 0 when a rigorous bound gives p < 1e-33.
#   n <= 12, s < s*:  exact two-vector counting-process recursion (Durbin / Noe type, no cancellation)
#   otherwise:        fitted formula  P ~ Q(c~ + alpha/sqrt n) exp(y/n),  c~ = sqrt(n K(s)/2)

import math
import numpy as np

LOG_PFLOOR = math.log(1e-33)     # finite-sum branches return 0 when a rigorous bound says p < this
S_SUM, N_SUM = 0.4, 13           # finite sums are also used for s >= S_SUM when n >= N_SUM
KS_BOUND_TOL = 1e-5              # max allowed relative bound on the error of 2 x one-sided sum, d < 1/2

# ---------------- limiting distributions ----------------
def Q_KS(c):
    tot, j = 0.0, 1
    while True:
        if c < 0.8:      # theta-transformed series, fast for small c
            t = math.exp(-(2 * j - 1)**2 * math.pi**2 / (8 * c * c))
        else:
            t = (-1)**(j - 1) * math.exp(-2 * j * j * c * c)
        tot += t; j += 1
        if abs(t) <= 1e-17 * abs(tot): break
    return 1 - math.sqrt(2 * math.pi) / c * tot if c < 0.8 else 2 * tot

def Q_KP(c):
    tot, j = 0.0, 1
    while True:
        if c < 0.8:
            t = j * j * math.exp(-j * j * math.pi**2 / (2 * c * c))
        else:
            t = (4 * j * j * c * c - 1) * math.exp(-2 * j * j * c * c)
        tot += t; j += 1
        if abs(t) <= 1e-17 * abs(tot): break
    return 1 - math.sqrt(2) * math.pi**2.5 / c**3 * tot if c < 0.8 else 2 * tot

# ---------------- fitted formula ----------------
A_KS = [[0.086109, 0.417564, 0.000291], [-0.034839, 0.021499, 0.000732], [0.091389, -0.021422, 0.002535]]
A_KP = [[-0.233666, 0.849426, -0.000467], [-0.044183, 0.070448, -0.004531], [-0.020282, 0.045365, -0.004314]]
H_K = [2.0000000000101226, 0.4444444379878495, 0.2370377125025864, 0.1662751102742752, 0.1338706703415027,
       0.1095374759827931, 0.1430012880545508, -0.0358575283330627, 0.3272912648719147]   # K(s) = sum h_k s^(2k+2)

def KS_or_KP_approx(s, n, Q, alpha, coef):
    x = s * s; K = 0.0
    for h in reversed(H_K): K = K * x + h
    ct = math.sqrt(0.5 * n * K * x)
    y = sum(c * ct**(2 * k) * n**(-m / 2) for m, row in enumerate(coef) for k, c in enumerate(row))
    return min(1.0, Q(ct + alpha / math.sqrt(n)) * math.exp(y / n))

# ---------------- finite sums ----------------
def _bt_one_sided(d, n):
    """Birnbaum-Tingey / Smirnov exact P(D_n^+ >= d), any 0 < d < 1."""
    tot, logC = 0.0, 0.0                         # logC = log C(n, j), by recurrence
    for j in range(int(math.floor(n * (1 - d) + 1e-12)) + 1):
        b = 1 - d - j / n
        if b > 0:
            tot += math.exp(logC + (n - j) * math.log(b) + (j - 1) * math.log(d + j / n))
        logC += math.log((n - j) / (j + 1))
    return d * tot

def _stephens(V, n):
    """Stephens (1965) sum for P(V_n >= V); exact for V >= kp_threshold(n), V > 1/n."""
    tot, logC = 0.0, 0.0                         # logC = log C(n, t), by recurrence
    for t in range(int(math.floor(n * (1 - V) + 1e-12)) + 1):
        b, y = 1 - V - t / n, V + t / n
        if b > 0:
            T = n * y**3 - (3 - 2 / n) * t * y**2 + (3 - 2 / n) * t * (t - 1) * y / n - t * (t - 1) * (t - 2) / n**2
            if T != 0:
                tot += math.copysign(math.exp(logC + (n - t - 1) * math.log(b) + (t - 3) * math.log(y)
                                              + math.log(abs(T))), T)
        logC += math.log((n - t) / (t + 1))
    return tot

def kp_threshold(n):
    return 0.5 if n % 2 == 0 else (n - 1) / (2 * n)

# ---------------- exact recursion (small n) ----------------
def _tail_prob(m, events):
    """For m uniform order statistics: probability that a path obeying every hard constraint passes at least
    one crossing test.  Two-vector forward recursion over the count N(t) (rate-m Poisson embedding); all
    terms >= 0, nothing subtracted.  events: (t, kind, i), 0 < t < 1:
        kind 0: hard constraint N(t) >= i (both vectors);  kind 1: crossing N(t) >= i;  kind 2: crossing N(t) <= i-1."""
    lf = np.array([math.lgamma(k + 1) for k in range(m + 1)])
    k = np.arange(m + 1)
    A = np.zeros(m + 1); A[0] = 1.0; la = 0.0          # A: not yet crossed;  B: crossed;  la, lb: log scales
    B = np.zeros(m + 1); lb = -math.inf
    t0 = 0.0
    for t, kind, i in sorted(events) + [(1.0, -1, 0)]:
        L = t - t0; t0 = t
        if L > 0:                                       # Poisson(m L) increments, weights (mL)^k/k!
            lk = k * math.log(m * L) - lf; mx = lk.max()
            K = np.exp(lk - mx)
            A = np.convolve(A, K)[: m + 1]; la += mx
            if lb > -math.inf: B = np.convolve(B, K)[: m + 1]; lb += mx
        if kind == 0:
            A[:i] = 0.0; B[:i] = 0.0
        elif kind in (1, 2):
            sl = slice(i, None) if kind == 1 else slice(0, i)
            move = A[sl].copy(); A[sl] = 0.0
            if move.max() > 0:
                if lb == -math.inf: lb = la
                if la > lb: B *= math.exp(lb - la); lb = la
                B[sl] += move * math.exp(la - lb)
        for Vv, which in ((A, 0), (B, 1)):              # renormalize each vector to max 1
            s = Vv.max()
            if s > 0:
                Vv /= s
                if which == 0: la += math.log(s)
                else:          lb += math.log(s)
    return math.exp(lb + math.log(B[m]) + lf[m] - m * math.log(m)) if B[m] > 0 else 0.0

def p_KS_exact(d, n):
    """Exact P(D_n >= d):  D+ >= d <=> N(i/n - d) >= i for some i;  D- >= d <=> N((i-1)/n + d) <= i-1 for some i."""
    ev  = [(i / n - d, 1, i) for i in range(1, n + 1) if i / n - d > 0]
    ev += [((i - 1) / n + d, 2, i) for i in range(1, n + 1) if (i - 1) / n + d < 1]
    return _tail_prob(n, ev)

def p_KP_exact(V, n):
    """Exact P(V_n >= V) via Durbin's (1973) cyclic reduction, n * P(hard constraints and a crossing), n-1 points."""
    if n == 1: return 1.0 if V <= 1 else 0.0
    m = n - 1
    ev  = [(i / n, 0, i) for i in range(1, m + 1)]
    ev += [((i + 1) / n - V, 1, i) for i in range(1, m + 1) if (i + 1) / n - V > 0]
    return n * _tail_prob(m, ev)

# ---------------- public routines ----------------
@np.vectorize
def p_KS(d, n):
    """P(D_n >= d)."""
    if d <= 0.5 / n: return 1.0
    if d >= 1: return 0.0
    if d >= 0.5 or (d >= S_SUM and n >= N_SUM):
        if math.log(2) - 2 * n * d * d < LOG_PFLOOR: return 0.0              # DKW-Massart bound
        p = 2 * _bt_one_sided(d, n)
        if d >= 0.5: return p                                                # exact
        if _stephens(2 * d, n) <= KS_BOUND_TOL * p: return p                 # error <= P(V_n >= 2d)
    if n <= 12 or d >= S_SUM: return p_KS_exact(d, n)                        # (second case: bound failed)
    return KS_or_KP_approx(d, n, Q_KS, 1 / 6, A_KS)

@np.vectorize
def p_KP(V, n):
    """P(V_n >= V)."""
    if V <= 1.0 / n: return 1.0
    if V >= 1: return 0.0
    if V >= kp_threshold(n) or (V >= S_SUM and n >= N_SUM):
        if math.log(2 * n) - 2 * (n * V - 1)**2 / (n - 1) < LOG_PFLOOR: return 0.0   # cyclic + DKW bound
        return _stephens(V, n)
    if n <= 12: return p_KP_exact(V, n)
    return KS_or_KP_approx(V, n, Q_KP, 1 / 3, A_KP)

# What is lost between two position samples?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A particle in a harmonic trap reverses its propulsion at rate one. Use the time when unit drift matches the standard deviation of the free thermal displacement as the sampling scale. How much information about the direction of time does this discard?

## Model and question

Use the stationary process on the line
$$
 dX_t=(-X_t+S_t)\,dt+\sqrt{\delta}\,dW_t,\qquad 0<\delta<1 .
$$
Here $S$ is a stationary sign flipping at rate one, independent of standard Brownian noise. Observe only $X$. For the law of its path on $[0,T]$, take the relative entropy with respect to the law under time reversal $t\mapsto T-t$, divide by $T$ and let $T\to\infty$. Call this rate $\sigma_c$. Define $\sigma_s$ in the same way for the vector at times $0,\delta,\ldots,n\delta$, dividing by $T=n\delta$ before taking $n\to\infty$. Use natural logarithms in both rates. Put
$$
 L=\log(1/\delta),\qquad H_\delta=\delta L^3(\sigma_c-\sigma_s).
$$

For any fixed $h>0$ let $\sigma_s(h,\delta)$ use spacing $h\delta$ and the same normalization per physical time. Define
$$
 C(h)=\lim_{\delta\downarrow0}\delta L^3[\sigma_c-\sigma_s(h,\delta)] .
$$

**Open question.** Is $C(h)$ strictly increasing for all $h>0$? This compares uniform sampling grids whose spacings need not be integer multiples.

**Results.** Sections 7–11 below establish the limit and give a formula using a single Markov chain independent of $\delta$. We get $0<C(h)\le h\pi^2/16$ and strict increase under integer coarsening. Sections 1–6 first treat the unit bin directly and give auxiliary checks.

**Unit-spacing benchmark.** At $h=1$ our preliminary bounds are
$$
 0<\liminf H_\delta\le\limsup H_\delta\le\pi^2/16 .
 \tag{1}
$$
With $\gamma_E$ denoting Euler's constant,
$$
 \delta\sigma_c=\frac{5}{24}-\frac{\pi^2}{16(L+\log 2-\gamma_E)^2}
                  +O(L^{-5}).
 \tag{2}
$$

\newpage

# 1. Position likelihoods

Write $X=A+\sqrt\delta Z$, where $\dot A=-A+S$ is the bounded stationary response and $Z$ is an independent stationary Ornstein–Uhlenbeck process with drift $-Z$ and unit noise. The joint density for $A=a,S=s$ is
$$
 (1+sa)/4,\qquad -1<a<1,\quad s=\pm1 .
$$
Indeed it solves the two stationary transport equations with zero outgoing boundary flux. Equivalently integration by parts gives zero against the generator on smooth tests, which the semigroup preserves by the explicit affine flow. Uniqueness follows by coupling the signs and exponential contraction of the position. For reversed observations the response has driving signal $V=2A-S$ read in reverse order. At a fixed time the density of $|V|$ is
$$
 p(a)=
 \begin{cases}3/4&0<a<1,\\(3-a)/8&1<a<3.\end{cases}
 \tag{3}
$$
This follows by adding the contributions $(3+sv)/16$ where $|v+s|<2$, first over signs and then over $v=\pm a$. Thus $\mathbb E|V|=19/24$.

Use the law of $\sqrt\delta Z$ as a reversible reference. On the fast time scale $u=t/\delta$ put
$$
 Y_u=\delta^{-1}\left(X_{\delta u}-X_0+
                  \int_0^{\delta u} X_t\,dt\right).
$$
Under the reference this is standard Brownian motion independent of $X_0$. Under forward and reversed data, respectively, it has independent Brownian noise plus drift $v(u)=S_{\delta u}$ or $(2A-S)_{T-\delta u}$. This uses reversibility of the independent $Z$. Values at individual discontinuities do not matter.

For a candidate sign path $s(u)$ flipping at rate $\delta$ with uniform initial state, its conditional translation of the reference has log likelihood
$$
 \int s\,dY-\tfrac12\int s^2\,du
$$
apart from the initial position factor. The latter has log $(2A_0 X_0-A_0^2)/\delta$ for the candidate's initial response, bounded in absolute value by $(2|X_0|+1)/\delta$. The same bound holds for its effect on the log after averaging over candidate histories. This has finite expectation at fixed $\delta$ and drops out of either rate.

\newpage

## Sampling as projection

On a unit fast bin the observed innovation is
$$
 \delta^{-1}(X_{\delta(j+1)}-e^{-\delta}X_{\delta j})
 =\int_0^1 e^{-\delta(1-u)}\,dY_{j+u}.
$$
Thus observations select the orthogonal projection $P$ on the normalized weight in each bin. Continuous observation means $P=I$. In either case the log likelihood, up to the initial error, is the log of
$$
 {\cal Z}_P(Y)=
 \mathbb E_s\exp\left\{\int Ps\,dY-\tfrac12\|Ps\|_2^2\right\}.
 \tag{4}
$$
All norms here are on the observed fast interval. This is Gaussian translation conditional on an independent candidate path. The real data enter only in the subsequent expectation of the logarithm. For either observation scheme, $\delta\sigma$ is the limiting expected log per bin for forward data minus that for reversed data. Indeed the reference cancels in the reversal ratio.

### Cutting into blocks

For each bin put the weights in (4) into a two by two matrix indexed by candidate start and end signs, using conditional expectation given the start and an indicator of the end. Products concatenate and the end vector is all ones. All entries are positive. The expected logarithm of the largest entry divided by the smallest is $O(1+L)$, uniformly in data drifts bounded by three. This also holds for constant weights in place of exponential ones and candidate rates $r$ in $[\delta,\sqrt e\,\delta]$.

To see this, condition on the data drift, independent of its Gaussian noise. The expected maximum is bounded by $4e^C$ since the centered exponential has unit expectation for each path and the projected drift pairing is bounded. For the minimum, use no flips or exactly one flip. Each of these probabilities is at least $c\delta$. Jensen's inequality over the selected paths bounds the corresponding log entry below by $\log(c\delta)-C$ plus a centered Gaussian of variance at most one. This suffices for the asserted expectation and for integrability of individual log entries.

\newpage

Restarting with uniform weights at a cut changes the log by at most the log ratio for the **first bin after** the cut. Indeed both incoming probability vectors are paired with the same matrix and nonnegative continuation. Thus the expected logs $b_n$ for stationary inputs satisfy
$$
 |b_{m+n}-b_m-b_n|\le C(1+L).
$$
Adding or subtracting this fixed error gives subadditive or superadditive sequences. Their slopes agree, and $b_n/n$ is within $C(1+L)/n$ of the limit. This proves existence along integer fast times. A final fractional bin for continuous data changes the expectation by $O(1)$ using the two row sums, with the no-flip event for both lower bounds. The same arguments apply to constant data drift.

## Reduction to constant drift and constant weights

Take $n=\lfloor\delta^{-1/2}\rfloor$. On one block freeze the data drift at its starting value. Projected candidate signs are uniformly bounded by $e$, so the expected log error per bin is at most
$$
 (e/n)\mathbb E\int_0^n |v(u)-v(0)|\,du=O(n\delta).
$$
Indeed either drift has bounded physical derivative between flips and the probability of a flip is at most $n\delta$. The block comparison applies again for the frozen input, uniformly in its value.

For sampled records also replace the projection on the exponential weight by projection on constants. Per bin the two normalized weights differ in sup norm by $O(\delta)$. For every candidate their coefficients differ by $O(\delta)$, as do the squared norms and the drift terms. For the noise term the absolute difference is bounded by $C\delta$ times the absolute standard Gaussian on the constant weight plus a constant times the absolute Gaussian on the weight difference. This bound is simultaneous over candidates. Its mean is $O(\delta)$.

Write $F_r(v)$ and $G_r(v)$ for constant-drift limiting expected log per bin with candidate rate $r$, for continuous and constant-weight observations respectively. Put $J(v)=G_\delta(v)-F_\delta(v)$. By sign symmetry and the preceding comparisons,
$$
 \begin{aligned}
 \delta\sigma_c&=F_\delta(1)-\mathbb E F_\delta(|V|)+O((1+L)\sqrt\delta),\\
 \delta(\sigma_c-\sigma_s)&=\mathbb E J(|V|)-J(1)+O((1+L)\sqrt\delta).
 \end{aligned}\tag{5}
$$

\newpage

# 2. The continuous filter

For data $dY=v\,du+dB$ with constant drift, let $p_\pm$ be the total likelihood weights ending in each sign. Conditioning on the last transition, or multiplying the Gaussian exponential on each constant-sign segment and using the jump generator, gives
$$
 dp_\pm=r(p_\mp-p_\pm)\,du\pm p_\pm\,dY .
$$
Thus $z=\tfrac12\log(p_+/p_-)$ and $b=\tfrac12\log(p_+p_-)$ satisfy
$$
 dz=dB+(v-r\sinh(2z))\,du,\qquad
 db=[r\cosh(2z)-r-1/2]\,du .
$$
The log of (4) is $b+\log(2\cosh z)$. The diffusion has stationary density proportional to $\exp(2vz-r\cosh(2z))$, from the zero-current equation. In detail the drift points inward outside a compact interval, giving nonexplosion by the quadratic Lyapunov function. The speed density is integrable and both scale endpoints infinite, so the normalized speed measure is invariant by the one-dimensional diffusion criterion.

We may initialize the likelihood with probabilities proportional to $e^{\pm z_0}$ where $z_0$ is an independent stationary draw. The first-bin comparison makes the slope unchanged, and all endpoint terms are integrable. For $v\ge0$ this yields
$$
 F_r(v)=v+R_r(v)-r-1/2,\qquad
 R_r(v)=r\frac{K_{1-v}(r)}{K_v(r)},\quad
 K_v(r)=\tfrac12\int_{\mathbb R}e^{vx-r\cosh x}\,dx .
 \tag{6}
$$
Indeed stationarity gives $r\mathbb E\sinh(2z)=v$ and the remaining term is $r\mathbb E e^{-2z}$. By log convexity and evenness of $K_v$, $R_r(v)$ decreases with $v$, with $R_r(1/2)=r$.

\newpage

## The small drift region

For $r\downarrow0$, let $D=\log(2/r)-\gamma_E$. We claim
$$
 \mathbb E R_r(|V|)=\frac{\pi^2}{16D^2}+O(D^{-5}).
 \tag{7}
$$
Only $0\le v\le 1/2$ needs analysis. Set $q=r/2$ and write
$$
 I_v=2q^v K_v(r)=\int_0^\infty t^{v-1}e^{-t-q^2/t}\,dt .
$$
Uniformly for $0<v\le1/2$,
$$
 I_v=\frac{\Gamma(1+v)-q^{2v}\Gamma(1-v)}{v}
          +O(q^2(1+|\log q|)),\quad
 I_{1-v}=\Gamma(1-v)+O(q).
$$
In $\Gamma(v)-I_v$ replace $e^{-t}$ by one. Substitution $q^2/t$ and integration by parts give the second gamma term. The error is at most the integral of
$t^{v-1}\min(t,1)\min(q^2/t,1)$, split at $q^2,1$. For the other estimate use $t^{-v}\le t^{-1/2}$ on $(0,1)$ and keep the exponential at infinity.

Both the exact and approximating denominators for $I_v$ stay bounded below, by integrating on $[1,2]$ for the former and using the error bound. Consequently
$$
 R_r(v)=\frac{2q^{2v}I_{1-v}}{I_v}
       =\frac{2v}{\exp(2v[D+O(v^2)])-1}+O(q).
$$
Here the logarithm of the ratio of the gamma functions has linear term $-2\gamma_E v$ and remainder $O(v^3)$. Dropping the $O(v^2)$ shift in $D$ costs $O(D^{-5})$ after integration, by bounding the derivative times that shift by $C v^4 e^{-vD}/(1-e^{-vD})^2$. Extend the resulting integral to infinity with exponentially small error. The density $3/4$ in (3) and $\int_0^\infty x/(e^x-1)\,dx=\pi^2/6$ give (7). Equations (5)–(7) prove (2).


\newpage

# 3. An upper bound by changing the flip rate

Use the **same constant true drift** $v$ in both models. Split the Brownian noise into independent bin increments and standard Brownian bridges. Because the true drift is constant, conditional expectation of the full likelihood over the bridges is exactly the constant-weight likelihood. Jensen gives $J(v)\ge0$.

Replace the data by their linear interpolation in each bin, retaining the full penalty $-n/2$. For each path with $k$ candidate flips the bridge average multiplies the interpolated weight by
$$
 \exp\left(\frac12 \sum_{j=0}^{n-1}(1-m_j^2)\right)
 \le e^{k/2},\qquad m_j=\int_j^{j+1}s(u)\,du .
$$
The variance contribution is zero in every bin without a flip. Put $r=\sqrt e\,\delta$. The Poisson path law absorbs $e^{k/2}$ exactly at cost $e^{(r-\delta)n}$. The logarithm of the interpolated likelihood at rate $r$ is bounded above by the conditional mean of the continuous log likelihood at that rate. Indeed log of a weighted sum of exponentials is convex in the bridge integrals. Equivalently tilt the candidate law by its interpolated weight and apply Jensen to the bridge exponential inside that expectation. After division by $n$ and passage to the limit this proves
$$
 0\le J(v)\le F_r(v)-F_\delta(v)+r-\delta
             =R_r(v)-R_\delta(v).
 \tag{8}
$$
In particular $J(1)\le r$. In (7) the change of rate replaces $D$ by $D-1/2$. Thus (5) gives the upper bound in (1). It remains possible at this point that the two Jensen comparisons lose the entire leading order.

\newpage

# 4. A lower bound from opposing sign preferences

We show uniformly for $0\le v\le 1/L$ that
$$
 J(v)\ge c L^{-2}
 \tag{9}
$$
for large $L$ and a constant $c>0$. Throughout this proof all candidate rates are $\delta$. Constants may change between inequalities.

Take a long record of integer length. Starting with all bins sampled, reveal their bridges in order from left to right. Each revelation lowers the expected log likelihood by a nonnegative Jensen gap. In a target bin, condition on the data outside, leaving its increment and its bridge temporarily unknown. The likelihood factors as a row from the continuous past, a target matrix and a column from the sampled future. The two outer factors depend on disjoint sets of independent increments and bridges. We need
$$
 \frac{\text{past weight at }-}{\text{past weight at }+}\le C\delta,
 \qquad
 \frac{\text{future weight at }+}{\text{future weight at }-}\le C\delta.
 \tag{10}
$$
Both probabilities will be at least $c/L$ away from the record ends. The constant $C$ can be any sufficiently large fixed number.

### Continuous past

Initialize the left boundary in the stationary filter law of Section 2. The endpoint comparison shows that this changes neither limiting log likelihood in the telescoping difference. For the continuous past $z$ has the stationary density there. On $[L/2,L/2+1]$ its unnormalized density is bounded below by a positive constant. The normalizer is at most $C L$ by direct integration. Indeed on $|z|\le L/2$ the integrand is bounded, and at distance $t$ beyond those endpoints it is bounded by $\exp(1+2t-e^{2t}/2)$. This proves the first probability estimate.

### Sampled future

Read the future bins from right to left, renaming the desired negative sign as positive and negating the increments. Reversibility of the candidate sign chain and invariance of the bin average under reversal transpose the transfer matrix. Thus the future weight ratio is the undesired over desired ratio in ordinary sampled updates driven by independent $N(-v,1)$ variables.

\newpage

For an oriented data increment $x$ a path of bin average $m$ has weight $\exp(mx-m^2/2)$. If $R$ denotes the incoming undesired over desired ratio, the outgoing ratio satisfies
$$
 R_{\rm out}\le C\delta e^{2|x|}
       +e^{-2x}(1+C\delta^2 e^{2|x|})R,
 \qquad R_{\rm out}\le C\delta^{-1} e^{2|x|}.
 \tag{11}
$$
For the first bound keep the desired no-flip term in the denominator. In the numerator separate incoming desired with at least one flip, and incoming undesired with either no flips or at least two. For the second bound use the corresponding row ratios, with no flips or one flip as lower bounds.

Take $N=\lceil L^2\rceil$. Require one preceding update with $|x|\le1$, an independent event of fixed positive probability. In the next $N$ updates label increments in **reverse update order** by $x_1,\ldots,x_N$, so $x_1$ is adjacent to the target. Set $S_j=\sum_{i\le j}x_i$, $S_0=0$ (a local notation for this section). We claim the event
$$
 2L\le S_N\le3L,\qquad
 \max_j |x_j|\le L/8,\qquad
 \sum_{j=1}^N e^{-2S_{j-1}+2|x_j|}\le C_0
 \tag{12}
$$
has probability at least $c/L$ for a fixed $C_0$. Grant this for the moment. The product of all parenthetical errors in (11) is then at most $\exp(CN\delta^2 e^{L/4})\le2$. Iterating (11) bounds the final ratio by
$$
 2C\delta C_0+2C\delta^{-1}e^{-4L}\le C'\delta .
$$
The bound is independent of the incoming column before the preceding update.


\newpage

## Proof of the walk estimate

First use centered normal increments and realize $1+S_j$ by a Brownian motion $U$ starting at one. Require $U$ to stay positive until $N$ and to end in $[1+2L,1+3L]$. Call this event $E$. The killed density on the positive half-line is
$$
 k_t(a,b)=\frac{e^{-(a-b)^2/(2t)}-e^{-(a+b)^2/(2t)}}{\sqrt{2\pi t}} .
$$
Integration gives $\mathbb P(E)\ge c/L$, since the difference factor $1-e^{-2b/N}$ is at least $c/L$ on the target interval. Also $k_t(1,b)\le C b t^{-3/2}$ and the survival probability for duration $t$ starting at $b$ is at most $\min(1,Cb/\sqrt t)$.

We bound the expectation of the sum in (12) on $E$. For $2\le j\le N/2$, condition on $U_{j-1}=b$ and then increment $x$. Dropping the positivity restriction inside that step, the remaining survival probability is at most $C(b+|x|)/L$ whenever its endpoint is positive, and the event is impossible for a nonpositive endpoint. Integrate $e^{2|x|}(b+|x|)$ against the normal law and then $e^{2-2b}(1+b)$ against the killed density. The resulting bound is $C(j-1)^{-3/2}/L$. The first step contributes $O(1/L)$ directly. For $j>N/2$ simply bound the remaining probability by one, giving $C(j-1)^{-3/2}$ per step. The total is $O(1/L)$.

Choosing $C_0$ large removes at most half of the lower probability bound by Markov's inequality. The maximum increment restriction removes $o(1/L)$ by the Gaussian tail and a union bound. Finally the density ratio for drift $-v$ relative to the centered increments is $\exp(-v S_N-Nv^2/2)$, bounded below on (12) uniformly in our range. This proves the claim.

\newpage

## A bridge contributes a fixed positive gap

On (10) rescale the incoming row and outgoing column to $(1,a)$ and $(b,1)^{\mathsf T}$ in sign order $+,-$, with $0\le a,b\le C\delta$. With fixed positive probability the target increment $x$ belongs to $[-1,1]$. Let $B$ denote its independent standard bridge. Divide the full target contraction by $\delta e^{-\delta-1/2}$, calling the result $U(B)$. On $\|B\|_\infty\le 3$,
$$
 U(B)=\frac{b e^x+a e^{-x}}{\delta}
        +\int_0^1 e^{(2t-1)x+2B(t)}\,dt+O(\delta).
 \tag{13}
$$
Indeed the integral is one flip from plus to minus. The opposite orientation carries $ab$. For $k\ge2$ the stochastic integral against the bin path is bounded above by $1+6k$ by summing increments at the flip times. The ordered Poisson volumes therefore give a uniform $O(\delta)$ remainder after division.

The conditional gap equals $\log\mathbb E_B U-\mathbb E_B\log U$. For independent copies $U,U'$ it is at least
$$
 \mathbb E\log\frac{U+U'}{2\sqrt{UU'}} .
$$
The integrand is nonnegative. Take one bridge within $1/16$ in sup norm of zero and the other within $1/16$ of the triangular function with endpoints zero and midpoint two. Each event has fixed positive probability by Brownian bridge support (also obtained by fixing a finite mesh in small intervals and bounding the intervening independent bridges). The two integrals in (13) then differ by at least
$$
 \tfrac12 e^{-1}(e^{2-1/8}-e^{1/8})
       -\tfrac12 e(e^{1/8}-e^{-1/8})>0 .
$$
Use the middle half of the bin for the first term and bound any adverse difference on the rest by the second. The no-flip terms cancel. Thus $U,U'$ on these events are bounded above by a fixed constant and separated by a fixed positive amount for all small enough $\delta$. This gives a uniform positive conditional gap.

\newpage

## Summation and the remaining question

The events for past, future and target increment are independent at fixed drift. Thus the unconditional contribution of a bin with at least $N+1$ subsequent bins is at least $c/L^2$. The last bins have nonnegative contributions. Taking record length to infinity first proves (9). By (3) the interval $[0,1/L]$ has mass $3/(4L)$. Equation (5) with $J(1)=O(\delta)$ now proves the strict lower bound in (1).

The factor $L^{-3}$ has three sources in this argument. The reversed drift is nearly zero, the continuous past strongly favors one sign, and the sampled future strongly favors the other. A hidden flip between samples then carries appreciable information. The bounds avoid a detailed analysis of the sampled weight ratio on the scale of $\delta$. In particular (12) treats only a subset of the relevant future histories. The later sections supply a stationary comparison that includes the other histories.

# 5. Context

Knight and Pruessner [1, Eq. (30)] derive the leading position-only irreversibility for a harmonically confined run-and-tumble particle in a weak propulsion expansion. Here their parameter $\nu^2/D$ would be $2/\delta$, tending to infinity. Paoluzzi, Puglisi and Angelani [2, Eq. (52)] retain the propulsion state in the transport equations and obtain a dissipation rate $4/(3\delta)$ at the present parameters ($\alpha=2$ in their convention). Our question concerns the further loss due to finite sampling of the position alone.

1. J. Knight and G. Pruessner, [Partial Entropy production of active particles with hidden states in potentials](https://arxiv.org/abs/2605.29201v2).
2. M. Paoluzzi, A. Puglisi and L. Angelani, [Entropy production of run-and-tumble particles](https://arxiv.org/abs/2404.16955v1).

\newpage

# 6. Checks and a sufficient test for a solution

For $w\ge0$ put
$$
 g_L(w)=L^2 J(w/L)\,{\bf1}_{w\le L/2}.
$$
A sufficient step for determining the requested limit would be to establish an almost everywhere limit $g(w)$ and to compute its integral. Indeed the corresponding upper comparison from (8),
$$
 b_L(w)=L^2 [R_{\sqrt e\,\delta}(w/L)-R_\delta(w/L)]\,{\bf1}_{w\le L/2},
$$
is nonnegative and converges in $L^1(0,\infty)$ to
$$
 b(w)=\frac{2w^2 e^{2w}}{(e^{2w}-1)^2}.
$$
For fixed $w>0$ use the gamma expansion in Section 2 with $v=w/L$, and differentiate the displayed comparison function there with respect to $D$. The shift is $-1/2$. Total integrals converge to $\pi^2/12$ by (7) and the exponentially small bound on the discarded tail, in agreement with $\int b$ by the geometric series. Hence the $L^1$ claim follows by dominated convergence of the minimum of $b_L,b$. Since $0\le g_L\le b_L$, ordinary dominated convergence applied after truncation at $b$ suffices. The answer in that case is
$$
 \tfrac34\int_0^\infty g(w)\,dw .
$$
We will now derive the pointwise limit with general bin length.

The accompanying verifier bounds $L^3\mathbb E [R_{\sqrt e\,\delta}(|V|)-R_\delta(|V|)]$ at $L=20,40,80$. It uses monotonicity of each function on $[0,10/L]$, where the density is $3/4$. With $2^{15}$ subintervals it encloses each integral by endpoint sums and adds at most the value at $10/L$ for the remaining mass. The results concern the upper comparison only. A separate program uses sign symmetry and the density $2y$ of $y=(1+A)/2$ conditional on positive propulsion to verify the absolute moments. It also checks (6) by direct quadrature of $v\tanh z-\tfrac12\tanh^2 z$, the expected log growth integrand from the sum of the two likelihoods.


\newpage

# 7. The coefficient at any fixed sampling scale

Here is the extension to $h>0$. First let the record length go to infinity at fixed $\delta,h$. Then let $\delta$ decrease at fixed $h$. Constants may depend on $h$.

For $x\in\mathbb R$, write $m(t)=2t/h-1$ for $0\le t\le h$ and
$$
 B_h(x)=\int_0^h e^{m(t)x+h(1-m(t)^2)/2}\,dt .
$$
Use independent $X\sim N(0,h)$ and a standard Brownian bridge $\beta$ of duration $h$ (variance $t(1-t/h)$). This $X$ is a local increment variable. Define
$$
 \begin{aligned}
 \Phi_x(y)&=\log(e^{y-2x}+B_h(x)e^{-x}),\\
 d_h(y)&=\mathbb E\log(1+e^{-y+X} B_h(X)).
 \end{aligned}
$$
We will obtain a **unique** positive invariant Radon measure $\pi_h$ of $y\mapsto\Phi_X(y)$ normalized by $\int d_h\,d\pi_h=1$. This is a locally finite measure, with no probability normalization assumed. Set
$$
 \begin{aligned}
 U_{x,y,z}(\beta)&=e^{z+x}+e^{y-x}+\int_0^h e^{m(t)x+2\beta(t)}dt,\\
 D_h(y,z)&=\mathbb E_X[\log\mathbb E_\beta U_{X,y,z}
                            -\mathbb E_\beta\log U_{X,y,z}],\\
 I_h&=\int_{\mathbb R^2} e^{-e^{-y}/2}\,D_h(y,z)\,dy\,\pi_h(dz).
 \end{aligned}
$$
Then our formula is
$$
                    C(h)=\frac{\pi^2}{8} I_h.                   \tag{14}
$$
The main task is to normalize the sampled filter near the ends of its typical range. A weak limit after division of its log odds by $L$ would discard these regions.

\newpage

## Reduction for a general bin

In Sections 1–3 use fast bins of length $h$ and divide log growth by **fast time** (number of bins times $h$). Write $G_{\delta,h}$ for sampled growth using projection onto constants and $J_h=G_{\delta,h}-F_\delta$. The normalized exponential weight differs from $h^{-1/2}$ by $O_h(\delta)$, the block error is $O_h((1+L)\sqrt\delta)$ by taking the same number of bins, and a bin containing any flip contributes a bridge factor at most $e^{h/2}$. The matrix bounds of Section 1 hold with constants depending on $h$ by the same one-flip event, of probability $h\delta e^{-h\delta}$. Hence
$$
 \begin{aligned}
 \delta[\sigma_c-\sigma_s(h,\delta)]
 &=\mathbb E J_h(|V|)-J_h(1)+O_h((1+L)\sqrt\delta),\\
 0\le J_h(v)&\le R_{\delta\exp(h/2)}(v)-R_\delta(v).
 \end{aligned}\tag{15}
$$
Formula (7) now gives the upper bound $h\pi^2/16$ on the limit superior, since $D$ is shifted by $-h/2$. In Section 6 the comparison functions have limit $h b(w)$ in $L^1$ by the same proof. Thus it suffices to evaluate $L^2 J_h(w/L)$ for fixed $w>0$. From here through Section 10 take $v=w/L$.

## Stationary sampled odds

Let the data increments be independent $N(hv,h)$. Multiply the sampled transfer matrix of each bin by $e^{\delta h+h/2}$ and denote its entries by $M_{ij}(x)$ for data increment $x$, $i,j=\pm$. By reversing the sign path in the bin the matrix is symmetric. Its diagonal elements are
$$
 M_{\pm\pm}(x)=e^{\pm x}+O_h(\delta^2 e^{|x|}),\qquad
 M_{+-}(x)=\delta B_h(x)+O_h(\delta^3 e^{|x|}).
$$
The remainders are nonnegative. Indeed a path of average sign $m$ contributes $e^{mx+h(1-m^2)/2}$ against the ordered flip volumes times powers of $\delta$. The off-diagonal leading term is one flip, and $B_h$ is even.

\newpage

Let $Z$ be the half-log ratio of positive to negative weights before multiplication. The one-step change has the form
$$
 \begin{split}
 Z'&=Z+x+\tfrac12(A_- - A_+),\\
 A_+&=\log(e^x[M_{--}(x)+e^{2Z}M_{+-}(x)]),\\
 A_-&=\log(e^{-x}[M_{++}(x)+e^{-2Z}M_{+-}(x)]).
 \end{split}\tag{16}
$$
Both corrections are nonnegative. There is a stationary law for this recursion. Indeed the row-ratio bound gives $2|Z'|\le L+C_h+2|x|$, so iterated laws are tight and Cesàro limits are invariant by continuity of the update. We can use any such law independent of subsequent bins. All moments are finite for each $\delta$.

For stationarity the two component log growth rates equal the total rate $G_{\delta,h}$, since the log proportions are integrable and the initial probability vector does not matter by the cut estimate. Taking logarithms of each component update including the discarded factor gives
$$
 \mathbb E A_+=h(2v+R_\delta(v)+J_h(v)),\qquad
 \mathbb E A_-=h(R_\delta(v)+J_h(v)).
$$
In particular, by (6), (15) and the gamma expansion of Section 2,
$$
 L\mathbb E A_\pm\to 2h a_\pm(w),\qquad
 a_+(w)=\frac{w}{1-e^{-2w}},\quad a_-(w)=\frac{w}{e^{2w}-1}.
 \tag{17}
$$
These identities will determine the scales of the upper and lower boundary measures separately.

# 8. The sampled law near one extreme

For $Y_\pm=L\mp2Z$ we will prove the following vague convergence on the real line.
$$
 L\,\mathbb P(Y_\pm\in dy)\ \longrightarrow\
                  2h a_\pm(w)\,\pi_h(dy).                       \tag{18}
$$
We first give bounds uniform in large $L$, allowing dependence on $h,w$. We may work with $Y_+$, using the sign reversal $x\mapsto-x$ for the other case.


## Local bounds

The stationary law of $Z$ has mass at most $C/L$ in any interval of length one. Indeed for an arbitrary center $a$, stationarity and (16)–(17) imply
$$
 \mathbb E(|Z+x-a|-|Z-a|)\le C/L .
$$
Centering the increment costs at most $hv=O(1/L)$. For a centered Gaussian increment the conditional expectation of the difference is nonnegative everywhere and is bounded below by a strictly positive constant on $|Z-a|\le1$ by strict crossing of the kink. This proves the bound.

For $Y=Y_+$ let $Y'$ be the updated value. The row ratios and the diagonal terms give
$$
 Y'\ge -C-2|x|,\qquad
 Y'\ge\min(Y,2L)-C-2|x| .                                     \tag{19}
$$
For the second inequality use the ratio
$$
 e^{Y'}=\frac{\delta^{-1}M_{+-}+e^Y M_{--}}
                 {M_{++}+\delta e^Y M_{+-}}
 \ \ge\ c\frac{e^{Y-2|x|}}{1+\delta^2 e^Y}.
$$
Consequently $L\,\mathbb P(Y<-t)\le C e^{-c t^2}$ for $t\ge0$.

Let $p(t)=\mathbb P(Y<-t)$. Split the input into $Y<0$, $0\le Y<2L$ and $Y\ge2L$. For the first part the cost is at most $\mathbb P(2|x|>t-C)p(0)$ by independence. On the middle part sum over unit intervals using the local bound and the second inequality of (19), giving $C e^{-ct^2}/L$. The last part costs $C e^{-c(2L+t)^2}$. For a sufficiently large **fixed** $t_0$ the multiplier of $p(0)$ is less than $1/2$. Since $p(0)\le p(t_0)+C_{t_0}/L$, absorption gives $p(0)\le C/L$, and the same inequalities give the claimed tail.

\newpage

## Passage to the boundary chain

The local bound permits subsequential vague limits of the scaled measures, by weak compactness on compact sets and a diagonal extraction. On compact sets of $Y,x$ the transfer formula below (19) converges to $Y'=\Phi_x(Y)$, and the increment law tends to the centered Gaussian. This convergence passes through stationary averaging against a continuous compactly supported test. Indeed negative input tails are uniformly negligible by the preceding estimate. For $Y$ above a large cutoff but below $2L$, (19) and the local bound cost a summable Gaussian tail, and the part $Y\ge2L$ costs $O(L e^{-c L^2})$. On a compact input range the large increments are negligible by the Gaussian bound. Thus every limit is invariant.

Also, on compact input sets the conditional expectation of $A_+$ tends uniformly to $d_h(Y)$. For all inputs it is bounded by
$$
 C\delta^2+\mathbb E\log(1+C e^{-Y+2|x|})
 \le C\delta^2+
 C\begin{cases}e^{-Y}&Y\ge0,\\1+|Y|&Y<0.\end{cases}
$$
This follows from the nonnegative remainders in the matrix formulas. The $\delta^2$ term contributes $O(L\delta^2)$ after normalization. Summing on unit intervals proves convergence of this integral as well. By (17) each limit has $d_h$ integral $2h a_+(w)>0$. The argument for $Y_-$ gives $2h a_-(w)$ with the **same** limiting transition, since $B_h$ is even. We have obtained existence. Uniqueness up to scaling follows next.

# 9. Uniqueness of the locally finite invariant law

We provide a recurrence argument for the specific map, to avoid any assumptions about invariant densities at infinity. For fixed $y$ the function $x\mapsto\Phi_x(y)$ is strictly decreasing with range the real line. Indeed $B_h(x)e^{-x}$ integrates exponentials with slopes in $[-2,0]$ and tends to zero as $x\to+\infty$ by dominated convergence. The first term ensures a strictly negative derivative and divergence in the opposite direction. The transition kernel $P$ therefore has a strictly positive continuous density on $\mathbb R^2$ by change of variables.

\newpage

## Recurrence

For $y\ge0$ the increment is $-2X+\log(1+e^{-y+X}B_h(X))$. Its mean is $O(e^{-y})$, second moment tends to $4h$, and absolute moments through order four are uniformly bounded since the logarithm is at most $C+2|X|$. The increment has a uniform Gaussian tail. Hence $V(y)=\log(1+\max(y,0))$ has negative expected change for all $y$ above some fixed $R>0$. A Taylor expansion through second order for increments of size at most $y/2$ gives
$$
 O(e^{-y}/y)-\frac{4h+o(1)}{2(1+y)^2}+O(y^{-3}).
$$
The other increments give exponentially small error by the tail bound. Stopping this nonnegative supermartingale at the first entrance to $(-\infty,R]$ shows entrance occurs almost surely. In fact on nonentrance the supermartingale converges to a finite limit, keeping the chain bounded. On each bounded interval above $R$ the one-step probability of entrance has a positive lower bound, ruling this out by a countable union.

From all $y\le R$, an increment $|X|\le1$ puts the updated value in a fixed compact interval $K$ of positive length by the formula for $\Phi$. Repeated trials and the preceding return argument give infinitely many visits to $K$ almost surely from every start.

## Removing a common part of the kernel

Let $\lambda$ be uniform probability on $K$. By the positive density we may write
$$
 P=Q+\epsilon\mathbf 1_K\lambda,\qquad Q\ge0,\quad 0<\epsilon<1 .
$$
At visits to $K$ use the common transition with probability $\epsilon$, otherwise use the residual normalized transition. A common transition occurs almost surely by recurrence. Thus for $\rho=\sum_{j\ge0}\lambda Q^j$ one has $\epsilon\rho(K)=1$, by summing its first-use probabilities.

Let $\mu$ be any nonzero invariant Radon measure. Then $0<\mu(K)<\infty$ and iteration gives $\mu\ge\epsilon\mu(K)\rho$. In particular $\rho$ is locally finite, and $\rho P=\rho$ by summation. The nonnegative invariant difference vanishes on $K$ and hence everywhere by strict positivity of $P(y,K)$. This proves uniqueness up to scale, completing (18).


\newpage

# 10. Computing the lost information

We use the exact telescoping comparison of Section 4. Initialize the continuous past with the stationary law in Section 2 and the sampled future with a terminal probability column drawn independently from a stationary sampled law of Section 7. Both replacements leave the two limiting slopes unchanged. For the terminal column apply the same cut bound at the last matrix by transposition, noting that the unnormalized vector of ones contributes only a factor two. For continuous matrices this bound follows directly from the largest and smallest entries, without symmetry. Thus every term now has the same expectation. We have the exact equality
$$
 h J_h(v)=\mathbb E[\log\mathbb E_\beta T-\mathbb E_\beta\log T]       \tag{20}
$$
where $T$ contracts the one-bin continuous matrix between the two independent weights. The increment $x\sim N(hv,h)$ is independent of them, and the inner expectations condition on all three. The sampled matrix is the conditional mean over $\beta$ by the Gaussian projection in (4). The stationary future indeed has the law of Section 7 since the sampled matrices are symmetric and are applied in reverse order on independent bins.

## Masses for the continuous past

If $Z_c$ has density proportional to $e^{2vZ_c-\delta\cosh(2Z_c)}$, then
$$
 L\,\mathbb P(L\mp2Z_c\in dy)\ \longrightarrow\
          a_\pm(w)e^{-e^{-y}/2}\,dy                                \tag{21}
$$
vaguely. Substitute $u=2Z_c/L$. The normalizer divided by $L$ tends to $\frac12\int_{-1}^1 e^{wu}\,du=\sinh(w)/w$ by dominated convergence (the outer tails are bounded for $L\ge1$ by an integrable double exponential times $e^{w|u|}$). Changing variables yields (21). The scaled measures have uniformly bounded mass on intervals of length one and uniformly summable negative tails. Indeed on $0\le y\le2L$ their densities are bounded, and beyond either end the excess by $s>0$ gives the additional bound $C\exp(ws-e^s/2)$.

\newpage

## Estimates for the bridge gap

Normalize each outer vector to largest component one. Suppress the common factor $e^{-\delta h-h/2}$ from $T$. For an individual candidate path its remaining weight is
$$
  \exp\left(m x+\int_0^h s\,d\beta\right)
$$
against the ordered flip volume times $\delta^k$ for $k$ flips. Here $m$ is the average sign and $\int s\,d\beta$ is a centered Gaussian of variance $h(1-m^2)$. Its exponential has every fixed positive and negative moment bounded in terms of $h$ and the moment order. In particular, by the triangle inequality in $L^2(\beta)$ the part with at least $j$ flips, $j=1,2$, has norm at most $C_h e^{|x|}\delta^j$.

If both outer vectors favor the same sign, the no-flip term is at least $e^{-|x|}$. The Jensen gap for the logarithm is at most half the variance divided by this squared lower bound, by the second derivative. Averaging gives $O_h(\delta^2)$ for this portion of (20), uniformly for $v\le1$.

In the opposite case choose sign order with the past favoring plus, so the two vectors are $(1,\delta e^y)$ and $(\delta e^z,1)^{\mathsf T}$ with $y,z\le L$. The signs here can require negating both the increment and bridge. The variables $y,z$ are the appropriate distances in (21) and (18). After division by $\delta$, the no-flip contribution is $e^{z+x}+e^{y-x}$. The one-flip contribution in the favored orientation is exactly the integral in $U_{x,y,z}$. The other orientation is multiplied by $\delta^2 e^{y+z}$. Hence on compact $y,z$ the scaled contraction tends in $L^2(\beta)$ to $U_{x,y,z}$ for each $x$, uniformly there. The no-flip lower bound and Gaussian tails justify the same convergence of the increment-averaged Jensen gaps to $D_h(y,z)$ as $v\to0$. In particular the change of sign of the drift gives the same limiting kernel.

\newpage

Uniformly on $y,z\le L$, the increment-averaged gap in this orientation is bounded by
$$
               C_h\min\{1,(e^y+e^z)^{-2}\}.                     \tag{22}
$$
For the inverse-square bound use the variance calculation with the no-flip lower bound $e^{-|x|}(e^y+e^z)$ after scaling. When $e^y+e^z<1$ the scaled mean is at most $C_h e^{|x|}$, and the log has a lower bound in expectation from the single favored flip alone. Jensen in its time integral gives at least $\log h$ since the average $m(t)$ is zero and the bridge is centered. This proves (22).

The right side of (22) is summable against products of the two scaled measures, uniformly in the tails. The negative half-lines have uniformly bounded mass with tails tending to zero, and on unit intervals of the positive half-lines use $e^{-2\max(y,z)}$. Hence (18), (21) and compact convergence apply in (20). One can first insert continuous compact cutoffs, since products of the vague limits converge on such tests by uniform approximation by sums of products. Ties between signs have probability zero. For sampled weights with fixed previous ratio, the updated ratio is a nonconstant real analytic function of $x$ (the no-flip term dominates at either extreme by dominated convergence). This also follows for ties by discarding the part near $y=L$ or $z=L$ using (22).

There are two opposite orientations. Their combined factor after dividing by $h$ is $4a_+(w)a_-(w)$, so
$$
 \lim_{L\to\infty} L^2 J_h(w/L)
   =4a_+(w)a_-(w) I_h=2 b(w) I_h .
$$
The continuous bridge gives $D_h(y,z)>0$ at every finite pair by strict Jensen, since moving the bridge up along a positive interior tent strictly increases the integral and both neighborhoods have positive probability. Thus $I_h>0$, and the summability just proved gives finiteness. Section 6 and (15) give (14) since $\frac34\cdot2\int b=\pi^2/8$.

\newpage

# 11. Strict comparison for nested sampling grids

Fix an integer $m\ge2$ and compare bin widths $H=mh$ and $h$. Let $J_{H,h}=G_{\delta,H}-G_{\delta,h}\ge0$, the improvement of the expected log likelihood under **coarser** projection at constant true drift. By conditional Jensen it is bounded by $J_H$. Hence the reduction (15) and the same integrable comparison apply to this difference.

As in (20), take a stationary future for coarse bins, a stationary past for fine bins, and reveal the $m-1$ interior samples in one coarse bin. Fine matrices over $m$ bins leave the past law invariant. Conditional on the whole increment $x$, the interior samples have fluctuations given by the duration-$H$ Brownian bridge at the fine grid. In the gap argument the candidate sign $s$ is replaced in the stochastic integral by its piecewise averages $\bar s$ over the fine bins, and the weight gains the deterministic factor
$$
                 \exp\big((H-\|\bar s\|_2^2)/2\big).
$$
This is between one and $e^{H/2}$. Consequently all variance and tail bounds from Section 10 still hold, including the small-denominator bound by the favored flip. The new limiting kernel is $D_{H,h}$, defined as in Section 7 with $H$ in place of $h$ but with $U$ replaced by its conditional expectation given the interior bridge values. This follows also by conditioning the single-flip exponential directly. The kernel is strictly positive. Adding a positive tent with peak at an interior grid point to the piecewise linear interpolation of bridge values strictly raises the conditioned integral. The residual variances are unchanged, and the interior Gaussian vector has full support.

This time both outer vectors use (18), with bin lengths $h$ and $H$ respectively. Thus
$$
 \lim_{L\to\infty} L^2 J_{H,h}(w/L)=
 8h a_+(w)a_-(w)\int D_{H,h}(y,z)\,\pi_h(dy)\,\pi_H(dz)>0 .
$$
The constant follows from two orientations, the two factors $2h$ and $2H$, and division by $H$. Integrating as in Section 6 gives $C(H)>C(h)$.

For two grids without inclusion the conditional comparison used here no longer applies. The formula (14) involves both a changing kernel and a changing invariant measure. It remains to decide whether strict increase persists for every pair of positive spacings.

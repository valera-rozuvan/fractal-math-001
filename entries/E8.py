# %% [markdown]
# ## E8 — Noise threads: hashes, circle maps, twists
#
# **Question.** Do the two noise threads of the chat belong to the same theory as the branch cuts? In screenshot 0.3 lycium says that Perlin noise is interpolated hash functions, linear or at least monotonic, and that `sin(nonsense)` is not a hash function; TEttinger answers that another noise uses a lot of sine waves and no hashes. In screenshot 0.2 lycium calls the 4D Roberts sequence hard to beat. In screenshot 0.1 Rychveldir remarks that sin and cos consist of exps but behave differently. The theory of Part 1 says that a branch cut, a hash and a low-discrepancy sequence are three ways of handling one integer, the sheet index.
#
# **Prediction** (C1, C8 and C9, copied from the plan before running).
#
# - *C1.* $\operatorname{fract}(K\sin x) = \operatorname{Arg}(\exp(2\pi i K\sin x))/2\pi \bmod 1$: the sin-hash is the branch cut of an entire function, and its branch-consistent version is the smooth $K\sin x$. Roberts' $\operatorname{fract}(n\alpha)$ is a rigid torus rotation. Perlin noise is $\operatorname{hash}(\lfloor x\rfloor)$ blended by $\operatorname{fade}(\operatorname{fract}x)$: a hash of the sheet index, interpolated within the sheet.
# - *C8.* Winding-escaped orbits receive phases that behave like $\operatorname{fract}(p^n x)$, the same stretch-and-wrap mechanism as $\operatorname{fract}(K\sin x)$. Twist profiles unify the options: $\arg \leftarrow p\Theta + 2\pi T(\Theta/2\pi)$ with $T \equiv 0$ the analytic continuation, $T(x) = -p\operatorname{round}(x)$ the principal branch, $T$ = Perlin value noise a smoothly hashed sheet structure. (The sentence "the winding region should look like hash noise" was refuted in E3, which asked this entry to look for the hash along $n$ and at the frontier of that region.)
# - *C9.* The Bottcher series is an fBm whose octave-doubling is replaced by the dynamics. To first order the Julia set of $z^2 + c$ is the circle with the radius $1 - c\sum_{n\ge1}2^{-n}\cos(2^n\theta)$ (small real $c$), a Weierstrass-type sum of sines with no hash.
#
# Eleven sharper predictions were written into the session plan before anything was computed. $K_h = 43758.5453$ is the constant of the shader hash and $h_n = \operatorname{fract}(K_h\sin n)$.
#
# *The sin-hash.*
#
# 1. **P1, identity and mantissa.** $\operatorname{fract}(K\sin x)$ is the argument, in turns, of the entire function $F(z) = \exp(2\pi i K\sin z)$ on the real axis; the two agree to about $K\,2^{-52} \approx 10^{-11}$. $F$ has no zeros, so its cuts have no ends: they are the curves $\sin x\cosh y = (m + \tfrac12)/K$, about 175,000 per period. The integer part of $K\sin x$ takes 16 bits. In float32 the hash is a multiple of 1/256 wherever $\lvert\sin x\rvert \ge 2^{15}/K = 0.749$, which is 46 % of the inputs. This is the horizon of E3 at depth one.
# 2. **P2, distribution.** For inputs equidistributed mod $2\pi$, $E\,e^{2\pi i j h} = J_0(2\pi jK)$, at most $1.5\times10^{-3}/\sqrt j$. The density of $h$ is $1 + 2\sum_j J_0(2\pi jK)\cos 2\pi ju$, with one-sided inverse-square-root spikes below $\operatorname{fract}(K) = 0.5453$ and above $0.4547$: about 6.8 % too many values in the bin of width $10^{-3}$ next to each, 21 % in the bin of width $10^{-4}$. To be measured on $n = 1 \dots 10^9$.
# 3. **P3, echoes.** $E\,e^{2\pi i(h_{n+\ell} - h_n)} = J_0(4\pi K\lvert\sin(\ell/2)\rvert)$, and with a plus sign $J_0(4\pi K\lvert\cos(\ell/2)\rvert)$. Generic lags: below $2\times10^{-3}$. At the numerators of the convergents of $\pi$: $-0.195$ at the lag 710 (difference) and $+0.099$ at 355 (sum). An integer hash gives $0 \pm 1/\sqrt N$.
# 4. **P4, spectrum.** By the Jacobi-Anger expansion $e^{2\pi iK\sin n} = \sum_m J_m(2\pi K)e^{imn}$: lines at the frequencies $m/2\pi \bmod 1$ with the weights $J_m(2\pi K)^2$, $\lvert m\rvert \lesssim 2\pi K$. For $K = 10$: about 135 lines, seen at $N = 4096$. For $K_h$: 550,000 lines; no line stands out at $N = 2^{16}$; at $N = 2^{24}$ more than 95 % of the power lies within two bins of a predicted line, which is 16 % of the bins. $\operatorname{fract}(n\alpha)$ has one line, an integer hash none. The shader hash is a sum of sines, and a hash only for sequences shorter than about $4\pi K$.
#
# *The circle map.*
#
# 5. **P5, the real family** $F(x) = x + \Omega - (K/2\pi)\sin 2\pi x$. $K = 0$ is $\operatorname{fract}(n\Omega)$, Roberts' R1 for $\Omega = 1/\varphi$. The shader hash is the displacement of one step at $K = 2\pi K_h = 274{,}943$ along the rotation $x_n = n/2\pi$: $h_n = \operatorname{fract}(x_n + \Omega - F(x_n))$. Star discrepancy of the orbit at $\Omega = 1/\varphi$, $N = 3000$: 0.0007 at $K = 0$; $0.116\,K$ for small $K$ (from the first-order conjugacy: $K(1 + \lvert\cos\pi\Omega\rvert)/(4\pi\sin\pi\Omega)$); at least $1/2q$ on a tongue; the random level $0.84/\sqrt N$ at $K = 274{,}943$. The rotation is the only low-discrepancy member. Stretch per step $\ln(K/2)$: 17 bits at the hash end, against 1.3 bits for the lift of $z^{2.5}$.
# 6. **P6, complexified** (complex $\Omega$; the critical points $\cos 2\pi z = 1/K$ as starts; escape when $\lvert\operatorname{Im}z\rvert > 46/2\pi$). The map is entire and commutes with $z \mapsto z + 1$. So the integer part of $\operatorname{Re}z$ is an output (its mean growth is the rotation number) and is never fed back, as in tetration: no horizon (0 pixels flagged), and the picture has the period 1 in $\operatorname{Re}\Omega$ exactly. An attracting fixed point exists exactly for $\Omega = \pm\frac{1}{2\pi}\sqrt{K^2 - (1-\mu)^2}$, $\lvert\mu\rvert < 1$: real section $\lvert\Omega\rvert < K/2\pi$, reaching $\pm i\sqrt{4-K^2}/2\pi$, centre at $\pm i\sqrt{1-K^2}/2\pi$ ($K < 1$) or $\pm\sqrt{K^2-1}/2\pi$ ($K > 1$). The 1/2 tongue has the width $K^2/4\pi$. Unlike $e^z + \kappa$ the map has critical points: components have centres at finite parameters and are bounded, and small Mandelbrot copies appear ($K \ne 1$). This is the reading of "sin and cos consist of exps but behave differently".
#
# *The lift's own hash.*
#
# 7. **P7, the hidden integer.** For $p = a/b$ the lift is the principal map with one base-$b$ symbol per level: $z_{n+1} = e^{2\pi i a k_n/b}\operatorname{Pow}(z_n, p) + c$, $k_{n+1} = \lfloor p\,k_n\rfloor + m_n$ with a bounded $m_n$. Trapped pixels keep $k_n = 0$. For $5/2$: $\operatorname{bit}_0(k_{n+1}) = \operatorname{bit}_1(k_n) \oplus \operatorname{bit}_0(m_n)$, so each level reads a bit that no earlier level used. On winding orbits (2,000 levels, exact) the symbols pass as fair independent draws for $5/2$, $3/2$ and $7/3$: frequency within $2/\sqrt N$, autocorrelation at the lags 1 to 20 within $3/\sqrt N$. $\operatorname{fract}(\sqrt3\,k_n)$ has the discrepancy of random numbers. For $\varphi$ the symbol dies out like $\varphi^{-n}$ wherever $z_n$ converges.
# 8. **P8, the frontier.** Every branch rule follows one path in the tree of the correspondence $(z' - c)^b = z^a$. So $M_{\text{all}} \subseteq$ (non-escaping set of any rule) $\subseteq M_{\text{some}}$, where $M_{\text{all}}$ holds the parameters at which every path stays bounded and $M_{\text{some}}$ those at which some path does; both have the rotational symmetry of order $a - b$. $M_{\text{all}} \supseteq \{\lvert c\rvert \le c^*\}$ and $M_{\text{some}} \subseteq \{\lvert c\rvert \le 2^{1/(p-1)}\}$: the rules can differ only in the annulus from 0.326 to 1.587 (for $5/2$). The boundary of $M_{\text{all}}$ touches the circle $c^*$ only where alignment can be kept ($\arg c = 0, \pm120^\circ$) and lies outside it elsewhere (hand estimate 0.37 to 0.38 at $180^\circ$). The lift's winding region shrinks towards $M_{\text{all}}$ as the depth grows: along rays its outermost never-escaped radius falls with $N$ and stays above that of $M_{\text{all}}$. The creep is the waiting time for a rare word: with symbols from an integer hash of (pixel, level) the escaping share of E3's frontier window is within 5 points of the lift's 42.5 / 50.1 / 52.0 % at 200 / 1,000 / 2,000 levels; with Roberts symbols $\lfloor b\operatorname{fract}(n/\varphi)\rfloor$, whose runs have a length of at most 2, the picture stops changing (under 1 % of the window between 200 and 2,000 levels). Not white: the lift shares its symbols over patches, so its escaped mask keeps a neighbour correlation above 0.3 in the fringe at 600, 1,200 and 2,400 px, where the per-pixel hash has none beyond the trend.
#
# *Twist profiles.*
#
# 9. **P9.** The phase of the power is $p\Theta + 2\pi T$. The branches of $z^p$ are the profiles "replace the sheet index $k$ by $j$": $j = k$ is the lift, $j = 0$ the principal rule (controls against `sl.lifted_escape` and `sl.principal_escape`). Hash of the sheet index, $T = A\,h(k)$: holomorphic, cut on every $z_n \in \mathbb{R}^-$. Perlin value noise, $T = A\operatorname{lerp}(h(k), h(k+1), \operatorname{fade}(t + \tfrac12))$: no cut there, but not conformal: $\bar\partial w_2/\partial w_2 = -T'/(2p + T' + 2X_1)$, up to 0.6 for $A = 1$. The fade that mends a cut costs analyticity. Sine twist $T = \Omega - (K/2\pi)\sin 2\pi x$: $\operatorname{fract}$ cannot be seen ($e^{2\pi i\operatorname{fract}T} = e^{2\pi iT}$), so here the sin-hash is its own branch-consistent version; the angle map is $x \mapsto px + \Omega - (K/2\pi)\sin 2\pi x$, the circle map at $p = 1$, and monotone for $K < p$. At $K = 274{,}943$ the picture is static from level 2 on and circularly symmetric: escaping share 0 inside $c^*$, 1 outside $2^{1/(p-1)}$, in between that of the walk with uniform phases; neighbour correlation of the residual 0.
# 10. **P10, twists that depend on the level only** (`sl.twisted_escape`: zero, sheet 1 of $5/2$, random, $\operatorname{fract}(n/\varphi)$, $h_n$, and a decaying $0.3\,\varphi^{-n}$). The four that do not decay have no trapped class (under 0.1 % of scene A) and escaping shares within 3 points of each other; the decaying one keeps the lift's body. Low discrepancy does not show in a picture; whether the twists die out does.
#
# *C9.*
#
# 11. **P11.** With $\theta$ the external angle, $z(\theta) = e^{i\theta}(1 + c\,a(\theta) + c^2 b(\theta) + O(c^3))$, $a = -\sum_{n\ge1}2^{-n}e^{-i2^n\theta}$, $b = -\sum_{n\ge0}2^{-n-1}a(2^n\theta)^2$, from $z(2\theta) = z(\theta)^2 + c$. So $\lvert z(\theta)\rvert = 1 - c\sum 2^{-n}\cos(2^n\theta) + O(c^2)$: fBm with cosine octaves, gain 1/2, lacunarity 2, no hash. First-order error about $c^2$ (0.0025 at $c = 0.05$, a twentieth of the amplitude), a quarter of that at $c = 0.025$; of order $c^3$ with $b$. Read over the polar angle the formula is not uniform. Stretch: for $z^p + c$ on the cover the frequencies are $p^n$ on the unrolled angle (lacunarity $p$; level $n$ is periodic over $b^n$ sheets).
#
# What was known when these were written. E3 had found the winding region coherent (neighbour coherence of the angle 0.99) and its frontier breaking into shards and dust, with an escaping share of 42.5 / 50.1 / 52.0 % at 200 / 1,000 / 2,000 levels in one window. E6 had the sheet twists $\operatorname{fract}(p^n k)$, as evenly spread along $n$ as random numbers for rational exponents, and had found that the Pisot property, not the low discrepancy, shows in a picture. E7 had the lifted exponential map, entire, with the sheet index as an output. $c^* = (p-1)/p^{p/(p-1)}$ and the radius $2^{1/(p-1)}$ were known from E3. No kernel took a twist that depends on the angle, and nothing had been computed for all the branches at once.
#
# Decisions taken on paper.
#
# - **The hash as a wrapped sine.** For real $y$, $\operatorname{fract}(y)$ is the argument of $e^{2\pi iy}$ in turns. So everything about $\operatorname{fract}(K\sin x)$ follows from $e^{2\pi iK\sin x}$, whose Fourier series in $x$ is the Jacobi-Anger expansion: the characteristic function is $J_0$, the correlation at a lag is a $J_0$ of $K$ times how far the lag is from a multiple of $\pi$, and the spectrum on the integers is a comb. Nothing here is fitted.
# - **One family for the three sequences.** $F(x) = x + \Omega - (K/2\pi)\sin 2\pi x$ has the rotation at $K = 0$ and the shader hash at $K = 2\pi K_h$. Its lift commutes with $x \mapsto x + 1$: the integer part is carried along and never used. That is the difference from the lift of $z^p$, whose angle map $\Theta \mapsto p\Theta + \dots$ multiplies the integer part by a non-integer.
# - **The lift as a symbol sequence.** $z_n = e^{w_n}$ does not know the integer part $k_n$ of the angle, but $z_n^p$ on the cover does: it is $e^{2\pi ipk_n}$ times the principal power. For $p = a/b$ that factor is one of $b$ roots of unity, so the lift is the principal map plus one symbol per level, read off an integer that the map itself builds. For $5/2$ the symbol is the parity of $k_n$.
# - **Every branch at once.** If the symbols are free, the orbit of $c$ is a tree with $b$ children per node. `sl.branch_reach` follows the whole tree on a bitmap of the $z$-plane (a cell keeps the first point that lands in it), and reports whether some path escapes and whether some path stays.
# - **A twist as a function of the unrolled angle.** `sl.profile_escape` keeps the state on the cover with an exact sheet index and takes two things: an index rule (which sheet the next power is taken on) and a twist (a real number of turns added to the phase). An index rule is a branch rule and has an itinerary in the sense of E4; a twist that is not a multiple of $p$ is not a value of $z^p$.
# - **Not done.** The 2-D shader form of the hash, and blue noise (E9); complex exponents in the profile kernel.
#
# **Method.**
#
# 1. The sin-hash against the argument of $F$; float32; phase portraits. Tests P1.
# 2. Its distribution on $10^9$ integers, its echoes, its spectrum, beside Roberts and an integer hash. Tests P2, P3, P4.
# 3. The real circle map: the hash identity, the discrepancy against $K$, the tongues. Tests P5.
# 4. The circle map over complex $\Omega$ for $K = 0.5, 1, 2$; its components. Tests P6.
# 5. The sheet index of the lift as an integer of any size; statistics of its symbols. Tests P7.
# 6. $M_{\text{all}}$ and $M_{\text{some}}$; rays; the creep on E3's window with the lift, a hash, and symbol sequences; white or not. Tests P8.
# 7. Twist profiles on scene A and on E4's window, with scores; twists by level. Tests P9, P10.
# 8. The Julia set of $z^2 + c$ over the external angle, and the coast of $z^{5/2} + c$ on the cover. Tests P11.
# 9. Views and gallery candidates.

# %%
sl.show_source(sl.sin_hash, sl.value_noise, sl.circle_escape_kernel, sl.profile_escape_kernel, sl.branch_reach_kernel)

# %% [markdown]
# New in `sheetlib` (all tested):
#
# - `sl.int_hash`, `sl.hash01`: an integer mixer (xor-shift and multiply, twice). An integer of any size is hashed through its 30-bit limbs, so the kernels can hash a sheet index.
# - `sl.sin_hash(x, k, dtype)`: $\operatorname{fract}(k\sin x)$ in float64 or float32. `sl.value_noise(x, seed)`: `hash01(floor x)` blended by the quintic `sl.fade(fract x)`.
# - `sl.circle_map_orbit` (the real lift, with the integer part counted separately) and `sl.circle_escape(omega, k, max_iter, crit)`: the complex map from a critical point, with the escape index and the end of the cylinder through which the orbit left, and for the other pixels the period, the multiplier and the rotation number of the cycle. `nu` flags a pixel that went on after a step too large to keep $\operatorname{Re}z \bmod 1$.
# - `sl.profile_escape(gamma, p, max_iter, index=..., twist=...)`: the exact-index lift with an index rule (`lift`, `principal`, `levels`, `pixel_hash`, `sheet_hash`) and a twist (`sheet_hash`, `value_noise`, `sine`, `pixel_hash`, and `phases` per level). With its defaults it is `sl.lifted_escape` field by field.
# - `sl.lift_index_orbit`: one orbit of the lift in pure Python, the sheet index a Python integer.
# - `sl.branch_reach(c, p)`: all branch sequences at once; `first_out == 0` means that no path escapes ($M_{\text{all}}$), `all_out == 0` that some path stays ($M_{\text{some}}$).

# %%
import cmath
import mpmath as mp
from fractions import Fraction
from numba import njit, prange
from PIL import Image
from scipy import special, stats

TWO_PI = 2.0 * math.pi
KH = 43758.5453                                    # the constant of the shader hash
FK = KH - math.floor(KH)                           # its fractional part, 0.5453
KC = TWO_PI * KH                                   # the same constant as the K of a circle map, 274,943
P = 2.5
FR = Fraction(5, 2)
CS = 1.5 / 2.5 ** (5.0 / 3.0)                      # c*(5/2) = (p - 1) / p^(p / (p - 1)) = 0.3257
R2 = 2.0 ** (1.0 / 1.5)                            # 2^(1 / (p - 1)) = 1.5874
GREY = (0.16, 0.16, 0.18)
BROWN = (0.35, 0.18, 0.05)                         # not escaped, the angle has left the band (winding)
PER_COL = np.array([                               # colour of a cycle by its period, 1 .. 12, then cycling (as in entry E7)
    (0.93, 0.90, 0.80), (0.55, 0.20, 0.45), (0.12, 0.35, 0.60), (0.10, 0.55, 0.50), (0.45, 0.65, 0.25), (0.80, 0.70, 0.20),
    (0.85, 0.45, 0.15), (0.75, 0.22, 0.20), (0.60, 0.40, 0.70), (0.35, 0.60, 0.80), (0.60, 0.75, 0.60), (0.85, 0.60, 0.60)])
E8 = {"session": "E8", "date": "2026-12-22"}       # everything that goes to results/E8.json


def circ(d):
    """Distance on the circle of a difference of numbers mod 1."""
    d = np.abs(d) % 1.0
    return np.minimum(d, 1.0 - d)


def circle_rgb(res, period=6.0):
    """Picture of circle_escape output: escaping pixels by the smooth count (one palette per end of the cylinder),
    the others by the period of their cycle, darker where it attracts more strongly; grey: no cycle found."""
    up = sl.palette(res["mu"], period=period, name="ember")
    dn = sl.palette(res["mu"], period=period, name="dusk", phase=0.3)
    img = np.where((res["end"] > 0)[..., None], up, dn)
    ne, per = res["n"] == 0, res["per"]
    col = PER_COL[(np.maximum(per, 1) - 1) % len(PER_COL)]
    lam = np.where(np.isfinite(res["lam"]), res["lam"], -60.0)
    col = col * (0.55 + 0.45 * np.exp(np.clip(lam, -60.0, 0.0) / 6.0))[..., None]
    img[ne & (per > 0)] = col[ne & (per > 0)]
    img[ne & (per == 0)] = GREY
    return img


def count_pic(n, period=24.0, inside=BROWN):
    """Picture of an escape index: escaped pixels by the index, the others in one colour (brown)."""
    img = np.zeros(n.shape + (3,))
    img[n > 0] = sl.palette(n[n > 0].astype(float), period=period)
    img[n == 0] = inside
    return img


def seq_stats(sym, nb):
    """Statistics of a sequence of symbols 0 .. nb - 1: frequencies, largest autocorrelation at lags 1 .. 20,
    longest run of one symbol, chi-square of independence of neighbouring pairs."""
    sym = np.asarray(sym, dtype=np.int64)
    freq = np.bincount(sym, minlength=nb) / sym.size
    x = np.exp(2j * np.pi * sym / nb)
    x = x - x.mean()
    ac = max(abs((x[l:] * np.conj(x[:-l])).mean()) / (np.abs(x) ** 2).mean() for l in range(1, 21))
    run = int(np.diff(np.flatnonzero(np.concatenate(([True], sym[1:] != sym[:-1], [True])))).max())
    pair = np.bincount(sym[:-1] * nb + sym[1:], minlength=nb * nb).reshape(nb, nb)
    expect = np.outer(pair.sum(1), pair.sum(0)) / pair.sum()
    chi = float(((pair - expect) ** 2 / np.maximum(expect, 1e-9)).sum())
    return freq, float(ac), run, chi


def thumb(rgb, name, size):
    img = Image.fromarray((255 * np.clip(rgb, 0, 1)).astype(np.uint8)[::-1])
    img.resize(size, Image.LANCZOS).save(str(sl.FIG / (name + ".png")))
    return "results/fig/%s.png" % name


# %% [markdown]
# ### Results 1: the sin-hash is a branch cut

# %%
# P1: the sin-hash is the argument of an entire function; the integer part eats the mantissa.
rng = np.random.default_rng(1)
x = rng.uniform(-1000.0, 1000.0, 2000000)
h = sl.sin_hash(x)
arg = np.angle(np.exp(2j * np.pi * KH * np.sin(x))) / TWO_PI % 1.0
d = circ(h - arg)
print("identity fract(K sin x) = arg exp(2 pi i K sin x) / 2 pi on 2,000,000 random x: largest difference on the circle %.2e (K 2^-52 = %.2e)"
      % (d.max(), KH * 2.0 ** -52))
h32 = sl.sin_hash(x, dtype=np.float32).astype(np.float64)
s_abs = np.abs(np.sin(x))
E8["sin_hash_identity"] = {"samples": int(x.size), "largest_circular_difference": float(d.max()), "k_times_2_to_minus_52": KH * 2.0 ** -52}
E8["float32"] = []
print("float32, by the size of K sin x:")
for lo, hi, step in ((2 ** 15 / KH, 1.0, 256), (2 ** 14 / KH, 2 ** 15 / KH, 512), (2 ** 13 / KH, 2 ** 14 / KH, 1024)):
    m = (s_abs >= lo + 1e-6) & (s_abs < hi - 1e-6)
    on = float(((h32[m] * step) % 1.0 == 0.0).mean())
    E8["float32"].append({"sin_from": lo, "sin_to": hi, "share_of_inputs": float(m.mean()), "step": "1/%d" % step, "share_on_the_step": on,
                          "distinct_values_float32": int(len(np.unique(h32[m]))), "distinct_values_float64": int(len(np.unique(h[m])))})
    print("   %.4f <= |sin x| < %.4f (%.1f %% of the inputs): a multiple of 1/%d on %.4f %% of them; %d different values (float64: %d)"
          % (lo, hi, 100 * m.mean(), step, 100 * on, len(np.unique(h32[m])), len(np.unique(h[m]))))
dd = circ(h32 - h)
E8["float32_against_float64"] = {"median": float(np.median(dd)), "p90": float(np.percentile(dd, 90)), "distinct_float32_values": int(len(np.unique(h32)))}
print("float32 against float64 at the same x: median distance %.3f, 90th percentile %.3f (two independent uniform numbers: 0.25 and 0.45); %d different float32 values in all"
      % (np.median(dd), np.percentile(dd, 90), len(np.unique(h32))))


def portrait(k, xr, yr, nx=900, ny=300):
    """Phase portrait of F(z) = exp(2 pi i k sin z): hue is arg F, brightness steps at each doubling of |F|."""
    xx = xr[0] + (np.arange(nx) + 0.5) * (xr[1] - xr[0]) / nx
    yy = yr[0] + (np.arange(ny) + 0.5) * (yr[1] - yr[0]) / ny
    X, Y = np.meshgrid(xx, yy)
    return sl.phase_rgb(-TWO_PI * k * np.cos(X) * np.sinh(Y), TWO_PI * k * np.sin(X) * np.cosh(Y))


fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.2))
PORTRAITS = [(1.0, (-math.pi, math.pi), (-1.0, 1.0), "K = 1"),
             (KH, (-math.pi, math.pi), (-1.0, 1.0), "K = 43758.5453, the same window: 600 px cannot hold 175,000 cuts"),
             (KH, (-3e-4, 3e-4), (-1e-4, 1e-4), "K = 43758.5453, a window 0.0006 wide at x = 0"),
             (KH, (math.pi / 2 - 0.03, math.pi / 2 + 0.03), (-0.01, 0.01), r"K = 43758.5453, the saddle at $x = \pi/2$")]
for ax, (k, xr, yr, ttl) in zip(axes.ravel(), PORTRAITS):
    ax.imshow(portrait(k, xr, yr), origin="lower", extent=(xr[0], xr[1], yr[0], yr[1]), aspect="auto", interpolation="nearest")
    ax.set_title(ttl, fontsize=9)
    ax.set_xlabel("Re z")
    ax.set_ylabel("Im z")
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E8_portraits")

# %% [markdown]
# - **The identity holds to rounding.** On two million random $x$ the hash and the argument of $F$ differ by at most $8.5\times10^{-12}$ of a turn; $K\,2^{-52}$ is $9.7\times10^{-12}$. The hash is the phase of an entire function, restricted to the real axis.
# - **The cuts have no ends.** $F$ has no zeros, so its phase portrait (top left, $K = 1$) has no point where all colours meet. At $K_h$ the same window is static (top right): 175,000 cuts cross the real axis in one period and the picture has 900 columns. A window 0.0006 wide resolves them (bottom left, 26 stripes). Where $\cos x = 0$ the stripes open into a saddle (bottom right): there the stretch $K\cos x$ vanishes.
# - **The integer part eats the mantissa.** $K\sin x$ has up to 16 bits before the point. In float32 the hash is a multiple of 1/256 on 46.0 % of the inputs (259 different values there, against 920,534 in float64), of 1/512 on the next 29.4 %, of 1/1024 on the next 12.5 %. At the same $x$ the float32 and the float64 hash are a median 0.14 of a turn apart: little is left of the float32 one but the name. This is the mechanism of the horizon of E3 (the sheet index takes the bits the phase needs), met after one step instead of thirty.
#
# ### Results 2: why it is not a hash
#
# The same function on the integers, $h_n = \operatorname{fract}(K_h\sin n)$, as it is used. Three tests, each with a prediction that has no free parameter.

# %%
# P2: the distribution of fract(K sin n), n = 1 .. 1e9
NB = 10000


@njit(parallel=True)
def hash_hist(n_total, k, shift, nb, n_chunks, hist):
    """Histogram of fract(k sin n - shift), n = 1 .. n_total, in nb bins (one row per chunk)."""
    per = n_total // n_chunks
    for cch in prange(n_chunks):
        lo = 1 + cch * per
        for n in range(lo, lo + per):
            y = k * np.sin(float(n)) - shift
            b = int((y - np.floor(y)) * nb)
            if b >= nb:
                b = nb - 1
            hist[cch, b] += 1


t0 = time.time()
hist2 = np.zeros((240, NB), dtype=np.int64)
hash_hist(10 ** 9, KH, FK, NB, 240, hist2)             # bins of fract(h - fract(K)): the spike of fract(K) is at the right edge
hist = hist2.sum(axis=0)
tot = int(hist.sum())
dens = hist / tot * NB
centres = (np.arange(NB) + 0.5) / NB
print("histogram of fract(K sin n) for n = 1 .. %d in %d bins: %.1f s" % (tot, NB, time.time() - t0))
E8["distribution"] = {"n": tot, "bins": NB, "characteristic_function": []}
print("characteristic function E exp(2 pi i j h) against J_0(2 pi j K):")
for j in range(1, 9):
    cf = complex((hist * np.exp(2j * np.pi * j * (centres + FK))).sum() / tot)
    pred = float(special.j0(2 * np.pi * j * KH))
    E8["distribution"]["characteristic_function"].append({"j": j, "measured": cf, "bessel": pred})
    print("   j = %d: measured %+.6f %+.6fi, J_0 = %+.6f, difference %.1e" % (j, cf.real, cf.imag, pred, abs(cf - pred)))
print("   (1 / sqrt N = %.1e)" % (1 / math.sqrt(tot)))
JM = int(round(((1 - FK) - FK) % 1.0 * NB))            # the bin just above 1 - fract(K), in the shifted coordinate
COEF = 1.0 / (math.pi * math.sqrt(2 * KH))


def zeta_mean(a, b):
    """Mean of the Hurwitz zeta function zeta(1/2, q) over a <= q <= b (its integral is 2 zeta(-1/2, q))."""
    return 2.0 * (float(mp.zeta(-0.5, b)) - float(mp.zeta(-0.5, max(a, 1e-15)))) / (b - a)


E8["distribution"]["spikes"] = []
for w in (1, 10):
    below = float(dens[NB - w:].mean() - 1)
    above = float(dens[JM:JM + w].mean() - 1)
    pred = COEF * (zeta_mean(0.0, w / NB) + zeta_mean(1 - JM / NB - w / NB, 1 - JM / NB))      # both spikes, averaged over the bin
    E8["distribution"]["spikes"].append({"bin_width": w / NB, "excess_below_fract_K": below, "excess_above_1_minus_fract_K": above, "predicted": pred,
                                         "counting_noise": 1 / math.sqrt(tot / NB * w)})
    print("bin of width %.0e next to the spike: %+.4f too many below fract(K) = %.4f, %+.4f above 1 - fract(K) = %.4f; predicted %+.4f; counting noise %.4f"
          % (w / NB, below, FK, above, 1 - FK, pred, 1 / math.sqrt(tot / NB * w)))
print("whole histogram: density between %.4f and %.4f; rms of (density - 1) %.5f, counting noise alone %.5f" % (dens.min(), dens.max(), dens.std(), 1 / math.sqrt(tot / NB)))
E8["distribution"]["density_min_max"] = [float(dens.min()), float(dens.max())]

# P3: echoes at the numerators of the convergents of pi
N3 = 2 * 10 ** 6
nn = np.arange(1, N3 + 1 + 210000, dtype=np.float64)
hh = sl.sin_hash(nn)
ih = sl.hash01(np.arange(1, N3 + 1 + 210000))
E8["echoes"] = {"n": N3, "rows": []}
print("echoes, N = %d (1 / sqrt N = %.1e). lag: E e^(2 pi i (h' - h)) [J_0(4 pi K |sin(l/2)|)], E e^(2 pi i (h' + h)) [J_0(4 pi K |cos(l/2)|)], integer hash" % (N3, 1 / math.sqrt(N3)))
for lag in (1, 2, 7, 22, 44, 333, 355, 710, 1065, 1420, 103993, 104348, 208696):
    a, b = hh[:N3], hh[lag:lag + N3]
    cm = complex(np.exp(2j * np.pi * (b - a)).mean())
    cp = complex(np.exp(2j * np.pi * (b + a)).mean())
    pm = float(special.j0(4 * np.pi * KH * abs(math.sin(lag / 2))))
    pp = float(special.j0(4 * np.pi * KH * abs(math.cos(lag / 2))))
    ci = complex(np.exp(2j * np.pi * (ih[lag:lag + N3] - ih[:N3])).mean())
    E8["echoes"]["rows"].append({"lag": lag, "difference": cm, "difference_bessel": pm, "sum": cp, "sum_bessel": pp, "integer_hash": ci})
    print("   %6d: %+.4f [%+.4f]   %+.4f [%+.4f]   %+.4f" % (lag, cm.real, pm, cp.real, pp, ci.real))
print("   710 - 226 pi = %.4e, 355 - 113 pi = %.4e" % (710 - 226 * math.pi, 355 - 113 * math.pi))

# P4: the spectrum is a comb (Jacobi-Anger)
K1, N1 = 10.0, 4096
big = np.arange(2 ** 20)
xb = np.exp(2j * np.pi * K1 * np.sin(big))
ms = np.arange(-90, 91)
amp = np.array([(xb * np.exp(-1j * m * big)).mean() for m in ms])
bes = special.jv(ms, 2 * np.pi * K1)
P1 = np.abs(np.fft.fft(np.exp(2j * np.pi * K1 * np.sin(np.arange(N1))) * np.hanning(N1))) ** 2
P1 /= P1.sum()
mask1 = np.zeros(N1, bool)
for m in ms[np.abs(ms) <= 70]:
    mask1[(int(round((m / TWO_PI) % 1.0 * N1)) + np.arange(-2, 3)) % N1] = True
E8["spectrum_K10"] = {"lines_above_1e-4": int((bes ** 2 > 1e-4).sum()), "largest_amplitude_error": float(np.abs(amp - bes).max()),
                      "power_near_lines_N4096": float(P1[mask1].sum()), "share_of_bins": float(mask1.mean())}
print("K = 10: amplitude at the frequency m / 2 pi against J_m(20 pi), |m| <= 90: largest difference %.1e; %d lines with J_m^2 > 1e-4; "
      "N = 4096 (Hann): %.2f %% of the power within two bins of a line (%.1f %% of the bins)"
      % (np.abs(amp - bes).max(), (bes ** 2 > 1e-4).sum(), 100 * P1[mask1].sum(), 100 * mask1.mean()))
E8["spectrum_short"] = []
n16 = np.arange(1, 2 ** 16 + 1)
for label, ph in (("sin-hash", sl.sin_hash(n16.astype(np.float64))), ("integer hash", sl.hash01(n16)), ("Roberts fract(n / phi)", (n16 / sl.PHI) % 1.0)):
    Pw = np.abs(np.fft.fft(np.exp(2j * np.pi * ph))) ** 2 / n16.size
    top = float(np.sort(Pw)[::-1][:n16.size // 100].sum() / Pw.sum())
    E8["spectrum_short"].append({"sequence": label, "largest_over_mean": float(Pw.max() / Pw.mean()), "top_1_percent_share": top})
    print("N = 2^16, %-22s largest ordinate / mean %8.1f (ln N = %.1f); the top 1 %% of the bins hold %.4f of the power (white: 0.056)"
          % (label + ":", Pw.max() / Pw.mean(), math.log(n16.size), top))
NBIG = 2 ** 24
nbig = np.arange(1, NBIG + 1, dtype=np.float64)
MM = int(2 * np.pi * KH) + 400
mm = np.arange(-MM, MM + 1)
fbin = np.round(((mm / TWO_PI) % 1.0) * NBIG).astype(np.int64) % NBIG
line_mask = np.zeros(NBIG, bool)
for q in (-2, -1, 0, 1, 2):
    line_mask[(fbin + q) % NBIG] = True
E8["spectrum_long"] = {"n": NBIG, "lines": int(mm.size), "share_of_bins": float(line_mask.mean()), "weights": []}
for label in ("sin-hash", "integer hash"):
    ph = sl.sin_hash(nbig) if label == "sin-hash" else sl.hash01(np.arange(1, NBIG + 1))
    Pw = np.abs(np.fft.fft(np.exp(2j * np.pi * ph) * np.hanning(NBIG))) ** 2
    Pw /= Pw.sum()
    E8["spectrum_long"][label] = {"power_near_lines": float(Pw[line_mask].sum()), "largest_over_mean": float(Pw.max() * NBIG)}
    print("N = 2^24 (Hann), %-13s %.2f %% of the power within two bins of the %d predicted lines (%.1f %% of the bins); largest ordinate / mean %.1f"
          % (label + ":", 100 * Pw[line_mask].sum(), mm.size, 100 * line_mask.mean(), Pw.max() * NBIG))
    if label == "sin-hash":
        P_keep = Pw[1000000:1000600] * NBIG
        for m in (0, 1, 1000, 100000, 250000, 274900, 275200):
            pw = float(Pw[(int(fbin[m + MM]) + np.arange(-2, 3)) % NBIG].sum())
            E8["spectrum_long"]["weights"].append({"m": m, "power": pw, "bessel_squared": float(special.jv(m, 2 * np.pi * KH) ** 2)})
        print("   weight of the line m against J_m(2 pi K)^2: " + ";  ".join("m = %d: %.3e / %.3e" % (w["m"], w["power"], w["bessel_squared"]) for w in E8["spectrum_long"]["weights"]))
del Pw, nbig, line_mask

fig, axes = plt.subplots(2, 2, figsize=(12.5, 7.6))
ax = axes[0, 0]
ax.plot(centres, dens, lw=0.4)
ax.set_xlabel("fract(h - fract(K))")
ax.set_ylabel("density")
ax.set_title("fract(K sin n), n = 1 .. 1e9: histogram in 10,000 bins", fontsize=9)
ax = axes[0, 1]
ax.plot(centres[-60:], dens[-60:], "o-", ms=3, label="just below fract(K)")
ax.plot(1 - (centres[JM:JM + 60] - JM / NB), dens[JM:JM + 60], "s-", ms=3, label="just above 1 - fract(K), mirrored")
ax.plot(centres[-60:], [1 + COEF * (zeta_mean(1 - (b + 1) / NB, 1 - b / NB) + zeta_mean((b - JM) / NB, (b + 1 - JM) / NB)) for b in range(NB - 60, NB)],
        "k-", lw=0.8, label="wrapped arcsine law")
ax.legend(fontsize=8)
ax.set_title("the two spikes", fontsize=9)
ax = axes[1, 0]
fr1 = np.fft.fftshift(np.fft.fftfreq(N1))
ax.semilogy(fr1, np.fft.fftshift(P1) + 1e-13, lw=0.5)
ax.set_xlabel("frequency (cycles per step)")
ax.set_title(r"K = 10, N = 4096: the comb $m/2\pi$ mod 1 with weights $J_m(20\pi)^2$", fontsize=9)
ax = axes[1, 1]
ax.semilogy(np.arange(600), P_keep + 1e-9, lw=0.6)
for b0 in fbin[(fbin >= 1000000) & (fbin < 1000600)]:
    ax.axvline(b0 - 1000000, color="r", lw=0.4, alpha=0.6)
ax.set_xlabel("bin - 1,000,000")
ax.set_title("K = 43758.5453, N = 2^24: 600 bins of the periodogram; red: predicted lines", fontsize=9)
fig.tight_layout()
sl.save_fig(fig, "E8_not_a_hash")
display(fig)
plt.close(fig)

# %% [markdown]
# - **Distribution (P2).** On $n = 1 \dots 10^9$ the characteristic function is $J_0(2\pi jK)$ for $j = 1 \dots 8$ to $1.5\times10^{-6}$ or better, twenty times closer than $1/\sqrt N$ (the integers mod $2\pi$ are a rotation, not a random sample). The histogram has the two predicted spikes: 21.5 % and 21.4 % too many values in the bin of width $10^{-4}$ next to $\operatorname{fract}(K)$ and to $1 - \operatorname{fract}(K)$ (predicted 21.6 %), 6.9 % and 6.8 % in the bin of width $10^{-3}$ (predicted 6.8 %). They are the fold of the sine, wrapped. Between them the density sits about 1 % above the rest.
# - **Echoes (P3).** The hash of $n + 710$ is correlated with the hash of $n$: $-0.1954$, predicted $-0.1954$. The hash of $n + 355$ is anticorrelated with it in the sense of the sum: $+0.0992$, predicted $+0.0992$. The next convergents of $\pi$ do the same: $-0.2696$ at 104,348 and $+0.1661$ at 208,696. Every lag in the table follows its Bessel value to $4\times10^{-4}$ or better; the integer hash stays below $10^{-3}$. $\sin(n + 710) - \sin n$ is at most $6.0\times10^{-5}$, and $K_h$ turns that into 2.6 turns: not enough to forget.
# - **Spectrum (P4).** For $K = 10$ the periodogram is a comb of 135 lines at $m/2\pi \bmod 1$ with the weights $J_m(20\pi)^2$ (amplitudes right to $2\times10^{-5}$). For $K_h$ the comb has 550,687 teeth. At $N = 2^{24}$ 99.98 % of the power lies within two bins of a predicted line (16.4 % of the bins; the integer hash has 16.4 % of its power there). The weights are $J_m(2\pi K)^2$ to four digits wherever they are not negligible. At $N = 2^{16}$ the teeth cannot be resolved and the periodogram is nearly flat, with one difference from the prediction: its largest ordinate is 17.4 times the mean against 10.9 for the integer hash, because the lines near $\lvert m\rvert = 2\pi K$ are a hundred times stronger than the rest ($1.0\times10^{-4}$ against $10^{-6}$).
# - **Roberts and the integer hash.** $\operatorname{fract}(n/\varphi)$ has all of its power in one line (99.94 % in the top 1 % of the bins). The integer hash has none.
#
# So lycium is right, and the reason can be stated: the shader hash is a sum of 550,000 sine waves with fixed weights. It passes for a hash while the sequence is too short to resolve them, and it has echoes at the lags where $\pi$ is nearly rational. TEttinger's noise "with a lot of sine waves and no hashes" is the same kind of object, said openly.
#
# ### Results 3: the circle-map family, from Roberts to the hash
#
# The standard circle map $F(x) = x + \Omega - (K/2\pi)\sin 2\pi x$ contains both ends: the rotation at $K = 0$, and the hash as one step at a very large $K$.

# %%
# P5: the real family F(x) = x + Omega - (K / 2 pi) sin(2 pi x)
OM = 1.0 / sl.PHI
err = 0.0
for m in list(range(1, 2001)) + [10 ** 4, 10 ** 5, 355, 710, 52174]:
    f, t = sl.circle_map_orbit(m / TWO_PI, OM, KC, 2)
    err = max(err, float(circ(((f[0] + t[0]) + OM - (f[1] + t[1])) % 1.0 - sl.sin_hash(np.array([float(m)]))[0])))
print("the shader hash as one step of the circle map at K = 2 pi K_h = %.1f: fract(x_n + Omega - F(x_n)) against fract(K_h sin n), x_n = n / 2 pi: largest difference %.1e on 2,005 values of n"
      % (KC, err))
E8["circle_hash_identity"] = {"K": KC, "largest_difference": err}


def orbit_stats(k, omega=OM, n=3000, burn=2000, x0=0.123):
    """Star discrepancy, rotation number and Lyapunov exponent of n points of the orbit, after a transient."""
    f, t = sl.circle_map_orbit(x0, omega, k, burn + n)
    fr = f[burn:]
    rot = (f[-1] + t[-1] - f[burn] - t[burn]) / (n - 1)
    lyap = float(np.mean(np.log(np.abs(1.0 - k * np.cos(TWO_PI * fr)) + 1e-300)))
    return sl.star_discrepancy_1d(fr), rot, lyap


LAW = (1 + abs(math.cos(math.pi * OM))) / (4 * math.pi * math.sin(math.pi * OM))
E8["circle_discrepancy"] = {"omega": OM, "first_order_law": LAW, "rows": []}
print("star discrepancy of the orbit at Omega = 1/phi (law for small K: %.4f K)" % LAW)
KS = (0, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0, 1.2, 1.5, 2, 3, 5, 10, 30, 100, 1e3, 1e4, KC)
for k in KS:
    d3, rot, ly = orbit_stats(k, n=3000)
    d30, _, _ = orbit_stats(k, n=30000)
    E8["circle_discrepancy"]["rows"].append({"K": k, "D3000": d3, "D30000": d30, "law": LAW * k, "rotation_number": rot, "lyapunov": ly})
    print("   K = %10.4g: D*(3,000) %.5f  D*(30,000) %.5f  law %9.5f  rotation number %10.6f  Lyapunov exponent %+.3f%s"
          % (k, d3, d30, LAW * k, rot, ly, "  (ln(K/2) = %+.3f)" % math.log(k / 2) if k >= 5 else ""))
rng = np.random.default_rng(5)
dr = [sl.star_discrepancy_1d(rng.random(3000)) for _ in range(200)]
dh = [orbit_stats(KC, omega=om, x0=x0)[0] for om, x0 in zip(rng.random(40), rng.random(40))]
E8["circle_discrepancy"]["random_mean"] = float(np.mean(dr))
E8["circle_discrepancy"]["hash_end_mean_40"] = float(np.mean(dh))
print("random numbers, N = 3,000: mean %.5f (%.3f / sqrt N), 10 to 90 %%: %.5f to %.5f.  K = 2 pi K_h, 40 pairs (Omega, x_0): mean %.5f (%.3f / sqrt N), largest %.5f"
      % (np.mean(dr), np.mean(dr) * math.sqrt(3000), np.percentile(dr, 10), np.percentile(dr, 90), np.mean(dh), np.mean(dh) * math.sqrt(3000), np.max(dh)))


def rot_number(omega, k, n=20000):
    f, t = sl.circle_map_orbit(0.1, omega, k, n + 1)
    return (f[-1] + t[-1] - 0.1) / n


def plateau_edge(k, target, lo, hi, tol=2e-4, it=40):
    """Edge of a plateau of the rotation number by bisection: lo is on the plateau, hi is off it."""
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if abs(rot_number(mid, k) - target) < tol:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


E8["tongues"] = []
for k in (0.25, 0.5, 0.8, 1.0):
    e0 = plateau_edge(k, 0.0, 0.0, 0.5 * (k / TWO_PI) + 0.25)
    wide = plateau_edge(k, 0.5, 0.5, 0.7) - plateau_edge(k, 0.5, 0.5, 0.3)
    E8["tongues"].append({"K": k, "half_width_0_1": e0, "K_over_2pi": k / TWO_PI, "width_1_2": wide, "K2_over_4pi": k * k / (4 * math.pi)})
    print("K = %.2f: the 0/1 tongue ends at Omega = %.5f (K / 2 pi = %.5f); width of the 1/2 tongue %.5f (K^2 / 4 pi = %.5f, ratio %.3f)"
          % (k, e0, k / TWO_PI, wide, k * k / (4 * math.pi), wide / (k * k / (4 * math.pi))))

oms = np.linspace(0, 1, 1201)
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.0))
for k in (0.0, 0.5, 1.0):
    axes[0].plot(oms, [rot_number(o, k, 4000) for o in oms], lw=0.8, label="K = %.1f" % k)
axes[0].legend(fontsize=8)
axes[0].set_xlabel(r"$\Omega$")
axes[0].set_ylabel("rotation number")
axes[0].set_title("mean advance of the integer part per step", fontsize=9)
rows = E8["circle_discrepancy"]["rows"]
kk = np.array([max(r["K"], 3e-4) for r in rows])
axes[1].loglog(kk, [r["D3000"] for r in rows], "o-", ms=3, label="N = 3,000")
axes[1].loglog(kk, [r["D30000"] for r in rows], "s-", ms=3, label="N = 30,000")
kl = np.logspace(-3, 0, 30)
axes[1].loglog(kl, LAW * kl, "k--", lw=0.8, label="0.116 K")
for nn_ in (3000, 30000):
    axes[1].axhline(0.84 / math.sqrt(nn_), color="grey", lw=0.6)
axes[1].legend(fontsize=8)
axes[1].set_xlabel("K (K = 0 drawn at 0.0003)")
axes[1].set_ylabel("star discrepancy")
axes[1].set_title(r"$\Omega = 1/\varphi$; grey: random numbers", fontsize=9)
for k, col in ((0.0, "C0"), (0.9, "C1"), (KC, "C3")):
    f, t = sl.circle_map_orbit(0.123, OM, k, 3000)
    axes[2].plot(np.sort(f), np.arange(3000) / 3000 - np.sort(f), lw=0.7, color=col, label="K = %.4g" % k)
axes[2].legend(fontsize=8)
axes[2].set_xlabel("x")
axes[2].set_title("empirical distribution minus uniform, 3,000 points", fontsize=9)
fig.tight_layout()
sl.save_fig(fig, "E8_circle_real")
display(fig)
plt.close(fig)

# %% [markdown]
# - **The hash is one step of the map.** At $K = 2\pi K_h = 274{,}943$ the displacement of one step from $x_n = n/2\pi$ is $K_h\sin n$, and its fractional part is the shader hash to $3\times10^{-7}$ (the rounding of $n/2\pi$).
# - **Discrepancy (middle panel).** At $K = 0$ the orbit is R1: 0.00071 for 3,000 points, 0.00007 for 30,000. The smallest nonlinearity ends that: the orbit stays quasi-periodic but its invariant density is no longer flat, and the discrepancy stops falling at $0.1163\,K$ (measured 0.0035, 0.0117, 0.0226 at $K = 0.03, 0.1, 0.2$; the law gives 0.0035, 0.0116, 0.0233). On a tongue the orbit is periodic (0.16 at $K = 0.7$, rotation number 5/8; 0.38 at $K = 1.2$, 2/3; 0.85 at $K = 3$). In the chaotic range it is 0.05 to 0.4. Only from about $K = 1000$ on does it reach the level of random numbers: 0.0150 at $K = 274{,}943$ over 40 starts, random numbers 0.0153. It never returns to the rotation's $1/N$.
# - **Stretch.** The Lyapunov exponent at the hash end is 11.85 ($\ln(K/2) = 11.83$): 17 bits per step. The lift of $z^{2.5}$ stretches the angle by $\log_2 2.5 = 1.3$ bits per level.
# - **The integer part is an output (left panel).** The rotation number is the mean advance of the integer part of $x$. The tongue 0/1 ends at $K/2\pi$ to five digits, and the tongue 1/2 has the width $K^2/4\pi$ times 0.998, 0.980, 0.952, 0.929 at $K = 0.25, 0.5, 0.8, 1$.
#
# This is the content of "the Roberts sequence is pretty difficult to beat": in this family every step away from the rigid rotation loses the $1/N$ rate at once, and the far end only buys back $1/\sqrt N$.
#
# ### Results 4: the circle map with a complex $\Omega$
#
# Now $\Omega$ is complex and the orbit starts at a critical point, $\cos 2\pi z = 1/K$. There are two of them (mod 1): $\pm\frac{i}{2\pi}\operatorname{arccosh}(1/K)$ for $K < 1$, real for $K > 1$. The window is one period of $\operatorname{Re}\Omega$. An orbit has escaped when $\lvert\operatorname{Im}z\rvert > 46/2\pi$; the other pixels are coloured by the period of the cycle found, as in E7.

# %%
# P6: complex Omega, the two critical points as starts
NXO = 700
g_om, ext_om = sl.grid_c(0j, 1.0, NXO)
PLANES = {}
E8["circle_complex"] = {"window": {"center": 0j, "width": 1.0, "px": NXO, "levels": 1500}, "rows": []}
for k in (0.5, 1.0, 2.0):
    rp = sl.circle_escape(g_om, k, 1500, crit=1, tol=1e-8)
    rm = sl.circle_escape(g_om, k, 1500, crit=-1, tol=1e-8)
    PLANES[k] = (rp, rm)
    esc = rp["n"] > 0
    s_ = np.sqrt(k * k - (TWO_PI * g_om) ** 2 + 0j)
    mult = np.minimum(np.abs(1 - s_), np.abs(1 + s_))          # the multiplier of the better fixed point
    p1 = (rp["per"] == 1) | (rm["per"] == 1)
    wrong = p1 != (mult < 1)
    r1 = sl.circle_escape(g_om + 1.0, k, 1500, crit=1, tol=1e-8, full=False)
    cyc = (~esc) & (rp["per"] > 0)
    row = {"K": k, "escaping": float(esc.mean()), "up": float((rp["end"] > 0).mean()), "down": float((rp["end"] < 0).mean()),
           "cycle_found": float(cyc.mean()), "no_cycle": float(((~esc) & (rp["per"] == 0)).mean()),
           "flagged": int((rp["nu"] > 0).sum() + (rm["nu"] > 0).sum()),
           "by_period_1_to_6": [float(v) for v in np.bincount(rp["per"][~esc], minlength=7)[1:7] / esc.size],
           "fixed_point_predicted": float((mult < 1).mean()), "period_1_found": float(p1.mean()),
           "disagree": int(wrong.sum()), "disagree_away_from_the_edge": int((wrong & (np.abs(mult - 1) >= 0.02)).sum()),
           "mirror_conj": float((rp["n"] == rm["n"][::-1, :]).mean()), "mirror_minus": float((rp["n"] == rm["n"][::-1, ::-1]).mean()),
           "omega_plus_1_index_equal": float((r1["n"] == rp["n"]).mean()), "omega_plus_1_period_equal": float((r1["per"] == rp["per"]).mean()),
           "rot_times_per_integer": float((np.abs(rp["rot"][cyc] * rp["per"][cyc] - np.round(rp["rot"][cyc] * rp["per"][cyc])) < 1e-9).mean())}
    E8["circle_complex"]["rows"].append(row)
    print("K = %.1f, critical point +: escaping %.1f %% (%.1f up, %.1f down), cycle found %.1f %%, none %.2f %%; flagged pixels (both critical points): %d"
          % (k, 100 * row["escaping"], 100 * row["up"], 100 * row["down"], 100 * row["cycle_found"], 100 * row["no_cycle"], row["flagged"]))
    print("      share of the window by period 1 .. 6: %s" % np.round(row["by_period_1_to_6"], 4))
    print("      attracting fixed point predicted on %.2f %% of the window, period 1 found (either critical point) on %.2f %%; they disagree on %d px, %d of them more than 2 %% away from |mu| = 1"
          % (100 * row["fixed_point_predicted"], 100 * row["period_1_found"], row["disagree"], row["disagree_away_from_the_edge"]))
    print("      escape index of c+ at Omega equal to that of c- at conj(Omega) on %.2f %%, of c- at -Omega on %.2f %%; at Omega + 1: index equal on %.2f %%, period on %.3f %%; rot * period an integer on %.1f %% of the cycles"
          % (100 * row["mirror_conj"], 100 * row["mirror_minus"], 100 * row["omega_plus_1_index_equal"], 100 * row["omega_plus_1_period_equal"], 100 * row["rot_times_per_integer"]))
E8["circle_centres"] = []
for k in (0.5, 0.8, 2.0, 3.0):
    c0 = 1j * math.sqrt(1 - k * k) / TWO_PI if k < 1 else complex(math.sqrt(k * k - 1) / TWO_PI)
    rr = sl.circle_escape(np.array([[c0]]), k, 400, crit=1)
    E8["circle_centres"].append({"K": k, "centre": c0, "period": int(rr["per"][0, 0]), "ln_multiplier": float(rr["lam"][0, 0])})
    print("K = %.1f: at the predicted centre Omega = %.5f%+.5fi the critical point has period %d, ln|multiplier| = %s"
          % (k, c0.real, c0.imag, rr["per"][0, 0], rr["lam"][0, 0]))

# %%
# Components: discs and tongues at K = 0.5, a small Mandelbrot copy at K = 2
def crit_orbit(om, k, q, crit=1):
    """F^q(z_c) - z_c and its derivative with respect to Omega."""
    z0 = sl.circle_critical_point(k, crit)
    z, d = z0, 0j
    with np.errstate(all="ignore"):
        for _ in range(q):
            d = (1 - k * np.cos(TWO_PI * z)) * d + 1
            z = z + om - k / TWO_PI * np.sin(TWO_PI * z)
    return z - z0, d


def newton_centre(om, k, q, crit=1, it=60):
    """A parameter at which the critical point has period q (mod 1), by Newton: (Omega, residual)."""
    g0, _ = crit_orbit(om, k, q, crit)
    if not np.isfinite(g0):
        return om, np.inf
    turns = round(g0.real)
    with np.errstate(all="ignore"):
        for _ in range(it):
            gq, d = crit_orbit(om, k, q, crit)
            step = (gq - turns) / d
            if not np.isfinite(step):
                return om, np.inf
            om = om - step
            if abs(step) < 1e-15:
                break
    gq, _ = crit_orbit(om, k, q, crit)
    return om, abs(gq - turns) if np.isfinite(gq) else np.inf


KD = 0.5
rp = PLANES[KD][0]
centres = []
for q in range(2, 13):
    idx = np.argwhere((rp["n"] == 0) & (rp["per"] == q) & (rp["lam"] < -0.7))
    for j, i in idx[:: max(1, len(idx) // 300)]:
        om, resid = newton_centre(g_om[j, i], KD, q)
        if resid < 1e-12 and abs(om.real) < 0.5 and abs(om.imag) < 0.5 and not any(q == q2 and abs(om - o2) < 1e-9 for q2, o2 in centres):
            centres.append((q, om))
th_ring = np.linspace(0, TWO_PI, 24, endpoint=False)


def component_shape(om, q, k):
    """Radius 1 / |d multiplier / d Omega| of the component around a centre, and how round it is: at how many of 24
    points at 0.85 of that radius the critical point still has the period q, and at how many at 1.25 of it."""
    r_ = sl.circle_escape(np.array([[om + 1e-10, om + 1e-10j]]), k, 400, crit=1, tol=1e-13, max_period=q)
    if not (r_["per"][0] == q).all():
        return None
    size = 1e-10 / math.exp(float(np.max(r_["lam"][0])))             # |multiplier| = distance / radius next to a centre
    ins = sl.circle_escape((om + 0.85 * size * np.exp(1j * th_ring))[None, :], k, 6000, crit=1, tol=1e-8)
    out = sl.circle_escape((om + 1.25 * size * np.exp(1j * th_ring))[None, :], k, 6000, crit=1, tol=1e-8)
    return size, int(((ins["n"][0] == 0) & (ins["per"][0] == q)).sum()), int(((out["n"][0] == 0) & (out["per"][0] == q)).sum())


shapes = []
for q, om in centres:
    sh_ = component_shape(om, q, KD)
    if sh_ is not None:
        shapes.append((q, om) + sh_)
discs = [t for t in shapes if t[3] >= 23 and t[4] <= 3]
cards = [t for t in shapes if t[3] <= 21 and t[4] >= 10]
E8["circle_components_K05"] = {"centres": len(shapes), "round": len(discs), "with_a_cusp": len(cards), "neither": len(shapes) - len(discs) - len(cards),
                               "round_radius_range": [float(min(t[2] for t in discs)), float(max(t[2] for t in discs))],
                               "cusp_radius_range": [float(min(t[2] for t in cards)), float(max(t[2] for t in cards))],
                               "cusp_below_the_real_axis": int(sum(1 for t in cards if t[1].imag < 0)),
                               "cusp_components": [{"period": t[0], "centre": t[1], "radius": t[2], "inside_at_0.85": t[3], "period_at_1.25": t[4]} for t in cards]}
print("K = 0.5, critical point +: %d centres of period 2 to 12 found by Newton from the picture. Round (the period at 23 or 24 of 24 points at 0.85 of the radius and at 3 or fewer at 1.25): %d, "
      "radius %.1e to %.1e. With a cusp (at most 21 inside, at least 10 outside): %d, radius %.1e to %.1e, %d of them below the real axis. Neither: %d"
      % (len(shapes), len(discs), min(t[2] for t in discs), max(t[2] for t in discs), len(cards), min(t[2] for t in cards), max(t[2] for t in cards),
         sum(1 for t in cards if t[1].imag < 0), len(shapes) - len(discs) - len(cards)))
print("   the same test on the two components of K = 2 below: period 3: %s, period 6: %s"
      % (component_shape(newton_centre(0.4637 + 0j, 2.0, 3)[0], 3, 2.0)[1:], component_shape(newton_centre(0.4614 + 0j, 2.0, 6)[0], 6, 2.0)[1:]))
TINY = max((t for t in cards if 0.05 < t[1].real < 0.45), key=lambda t: t[2])       # the largest component with a cusp, off the lines of symmetry
E8["circle_copy_K05"] = {"period": TINY[0], "centre": TINY[1], "radius": TINY[2], "inside_at_0.85": TINY[3], "period_at_1.25": TINY[4]}
print("   the largest with a cusp off the lines of symmetry: period %d at Omega = %.9f%+.9fi, radius %.2e (test: %d inside, %d outside)"
      % (TINY[0], TINY[1].real, TINY[1].imag, TINY[2], TINY[3], TINY[4]))
# K = 2: the real axis is a real one-parameter family with two real critical points; its period-3 window
K2 = 2.0
cen = {}
for q, guess in ((3, 0.4637), (6, 0.4614), (12, 0.46048), (24, 0.46026)):
    om, resid = newton_centre(complex(guess), K2, q)
    cen[q] = om.real
    print("K = 2: centre of period %2d on the real axis at Omega = %.9f (residual %.0e)" % (q, om.real, resid))
ratio_a = (cen[3] - cen[6]) / (cen[6] - cen[12])
ratio_b = (cen[6] - cen[12]) / (cen[12] - cen[24])
E8["circle_copy_K2"] = {"centres": cen, "ratio_3_6_12": ratio_a, "ratio_6_12_24": ratio_b, "mandelbrot_ratios": [1 / 0.3107, 0.3107 / 0.0708]}
print("   ratios of the gaps between the centres of periods 3, 6, 12, 24: %.3f and %.3f; the Mandelbrot set (centres 0, -1, -1.3107, -1.3815): %.3f and %.3f"
      % (ratio_a, ratio_b, 1 / 0.3107, 0.3107 / 0.0708))

fig, axes = plt.subplots(2, 3, figsize=(15, 10.2))
for col, k in enumerate((0.5, 1.0, 2.0)):
    axes[0, col].imshow(circle_rgb(PLANES[k][0]), origin="lower", extent=ext_om, interpolation="nearest")
    axes[0, col].set_title("K = %.1f, critical point +, one period of Re $\\Omega$" % k, fontsize=9)
ZOOMS = [(0.5, 0.338523 - 0.004j, 0.11, "K = 0.5: the tongue 1/3, a whole disc above the axis and a torn one below"),
         (0.5, TINY[1], 6.5 * TINY[2], "K = 0.5: a component of period %d with a cusp, about %.0e across" % (TINY[0], 2 * TINY[2])),
         (2.0, 0.4628 + 0j, 0.012, "K = 2: the period-3 window on the real axis is a Mandelbrot copy")]
ZIMG = []
for ax, (k, cz, wz, ttl) in zip(axes[1], ZOOMS):
    gz, ez = sl.grid_c(cz, wz, 520)
    rz = sl.circle_escape(gz, k, 8000 if wz < 1e-4 else 4000, crit=1, tol=1e-8)
    ZIMG.append(circle_rgb(rz))
    ax.imshow(ZIMG[-1], origin="lower", extent=ez, interpolation="nearest")
    ax.set_title(ttl, fontsize=9)
for ax in axes.ravel():
    ax.set_xlabel(r"Re $\Omega$")
    ax.set_ylabel(r"Im $\Omega$")
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E8_circle_complex")

# %% [markdown]
# - **No horizon (P6).** No pixel is flagged at any of the three $K$. At $\Omega + 1$ the period is the same on every pixel, and the escape index on 99.88 % to 99.98 % (the rest is rounding in orbits that escape late). The rotation number times the period is an integer on every cycle found. As in tetration, the integer part of $\operatorname{Re}z$ can be read off and is not used.
# - **The period-1 region is the predicted one.** The pixels on which it disagrees with $\Omega = \pm\frac{1}{2\pi}\sqrt{K^2 - (1-\mu)^2}$, $\lvert\mu\rvert < 1$, all lie within 2 % of $\lvert\mu\rvert = 1$, where 1,500 levels do not converge. For $K < 1$ it is two lobes joined on the real axis, with the centres at $\pm i\sqrt{1-K^2}/2\pi$ (multiplier zero there to rounding); for $K = 2$ the centres are on the real axis and the lobes sit side by side, with the period-2 region between them.
# - **Two critical points, two pictures.** For $K < 1$ the picture of the other critical point is the mirror image in the real axis (escape index equal on 99.94 % and 99.97 %). For $K = 2$ both critical points are real and it is the picture at $-\Omega$ (99.99 %).
# - **Tongues from the side (bottom left).** A tongue $p/q$ of the real map is a pair of discs joined on the real axis. For the critical point drawn, the upper disc is whole and the lower one is torn into fans: there the cycle attracts the other critical point, and this one escapes on most of it. Smaller tongues are strung along the axis.
# - **Components have centres, and some are Mandelbrot copies.** Newton's method from the picture finds 162 centres of period 2 to 12 at $K = 0.5$. 133 of them sit in round discs (tongues and their satellites, radius $3\times10^{-4}$ to 0.045). 27 have a cusp, the signature of a cardioid (radius $1.6\times10^{-9}$ to $1.4\times10^{-3}$; 18 of them below the real axis); the largest away from the lines of symmetry has the period 7 (bottom centre). Two fit neither class. At $K = 2$ the period-3 window of the real axis is a copy one can check: the gaps between the centres of period 3, 6, 12, 24 have the ratios 3.150 and 4.368, against 3.219 and 4.388 for the Mandelbrot set (bottom right).
# - **Both ends are escape routes.** 39.6 % of the window leaves upwards and 39.8 % downwards at $K = 0.5$.
#
# Rychveldir's remark can now be answered. $\sin$ is a rational map of $e^{iz}$, and it differs from $\exp$ in two ways that show at once: it has critical points, so its parameter plane has bounded components with centres and small Mandelbrot copies, which the exponential family of E7 cannot have; and its cylinder has two ends, so there are two ways out instead of one way out and a capture.
#
# ### Results 5: the hidden integer of the lift
#
# E3 found the sheet index $k_n$ of a winding orbit constant on patches and of the size $10^{79}$ at level 200, and E6 found the twists $\operatorname{fract}(p^n k)$ of a sheet. Here the index is followed as an exact integer, with `sl.lift_index_orbit`.

# %%
# P7: the lift is the principal power with one symbol per level, read from an integer that grows like p^n
def c_star(p):
    return (p - 1) / p ** (p / (p - 1))


N_SYM = 2000
o = sl.lift_index_orbit(complex(math.log(0.3), 3.0), P, 4000)
kk_ = o["k"]
par = np.array([abs(v) & 1 for v in kk_], dtype=np.int64)
bit1 = np.array([(abs(v) >> 1) & 1 for v in kk_], dtype=np.int64)
ok_rec = int((par[1:] == (bit1[:-1] ^ (o["m"] & 1))).sum())
cc = cmath.exp(complex(math.log(0.3), 3.0))
z = cc
dev = 0.0
for n in range(60):                                    # the principal power turned by the symbol gives the same orbit
    dev = max(dev, abs(math.log(abs(z)) - o["rho"][n]))
    z = cmath.exp(2j * math.pi * o["sym"][n]) * cmath.exp(P * cmath.log(z)) + cc
E8["hidden_integer"] = {"bit_recurrence_levels": int(o["m"].size), "bit_recurrence_holds": ok_rec, "bits_of_k_at_level_4000": int(abs(kk_[-1]).bit_length()),
                        "principal_power_with_symbols_largest_error": dev, "m_values": sorted(set(int(v) for v in o["m"]))}
print("one winding orbit of 5/2 (|c| = 0.3, arg c = 3.0), 4,000 levels: k_4000 has %d bits (4000 log2 2.5 = %.0f); the increments m_n take the values %s"
      % (abs(kk_[-1]).bit_length(), 4000 * math.log2(2.5), E8["hidden_integer"]["m_values"]))
print("   bit_0(k_(n+1)) = bit_1(k_n) xor bit_0(m_n) on %d of %d levels; z -> e^(2 pi i sym_n) Pow(z) + c reproduces ln|z_n| to %.0e over 60 levels" % (ok_rec, o["m"].size, dev))
tab = {}
for b0, m_, b_next in zip(par[20:-1], o["m"][20:], par[21:]):
    tab.setdefault((int(b0), int(m_)), []).append(int(b_next))
print("   frequency of an odd k_(n+1), given (parity of k_n, m_n): " + ", ".join("%s: %.3f (%d)" % (key, np.mean(v), len(v)) for key, v in sorted(tab.items())))

# how many different sequences are there below c*?
rng = np.random.default_rng(11)
seqs = {}
for _ in range(400):
    r = CS * rng.uniform(0.3, 0.99)
    th = rng.uniform(math.pi / 1.5 + 0.02, math.pi) * (1 if rng.random() < 0.5 else -1)
    oo = sl.lift_index_orbit(complex(math.log(r), th), P, 300)
    seqs.setdefault(tuple(int(abs(v) & 1) for v in oo["k"]), []).append((r, th))
sz = sorted((len(v) for v in seqs.values()), reverse=True)
E8["hidden_integer"]["below_c_star"] = {"pixels": 400, "different_sequences": len(seqs), "largest_groups": sz[:5]}
print("400 random winding pixels with |c| < c*: %d different parity sequences over 300 levels; the largest groups hold %s pixels" % (len(seqs), sz[:5]))

# fringe pixels: not escaped at 2,000 levels, |c| > c* + 0.03
c_fr, _ = sl.grid_c(-0.42 + 0j, 0.36, 240)
ex_fr = sl.lifted_escape(np.log(c_fr), P, N_SYM, backend="exact", full=False)
fringe = np.argwhere((ex_fr["n"] == 0) & (np.abs(c_fr) > CS + 0.03))
pick = fringe[rng.choice(len(fringe), 40, replace=False)]
st_l, heads = [], set()
for j, i in pick:
    oo = sl.lift_index_orbit(np.log(c_fr[j, i]), P, N_SYM)
    sym = np.array([abs(v) & 1 for v in oo["k"][20:-1]], dtype=np.int64)
    heads.add(tuple(sym[:400].tolist()))
    f_, ac_, run_, chi_ = seq_stats(sym, 2)
    st_l.append((f_[1], ac_, run_, chi_))
st_l = np.array(st_l)
st_h = np.array([(lambda r_: (r_[0][1], r_[1], r_[2], r_[3]))(seq_stats((sl.hash01(np.arange(N_SYM - 21), seed=s_) < 0.5).astype(np.int64), 2)) for s_ in range(40)])
E8["hidden_integer"]["fringe"] = {"pixels_available": int(len(fringe)), "different_sequences_of_40": len(heads)}
print("%d fringe pixels (not escaped at 2,000 levels, |c| > c* + 0.03); 40 of them have %d different sequences. Statistics of 1,979 symbols each (2 / sqrt N = %.3f):" % (len(fringe), len(heads), 2 / math.sqrt(N_SYM - 21)))
for label, st in (("parity of k_n, 40 fringe pixels", st_l), ("an integer hash, 40 seeds", st_h)):
    row = {"frequency_mean_min_max": [float(st[:, 0].mean()), float(st[:, 0].min()), float(st[:, 0].max())],
           "largest_autocorrelation_median_max": [float(np.median(st[:, 1])), float(st[:, 1].max())],
           "longest_run_min_max": [int(st[:, 2].min()), int(st[:, 2].max())], "chi2_median": float(np.median(st[:, 3])), "chi2_above_3.84": float((st[:, 3] > 3.84).mean())}
    E8["hidden_integer"][label] = row
    print("   %-32s frequency of 1: mean %.4f, %.4f to %.4f; largest autocorrelation (lags 1-20): median %.4f, max %.4f; longest run %d to %d; chi2 of pairs: median %.2f, above 3.84 on %.0f %%"
          % (label + ":", st[:, 0].mean(), st[:, 0].min(), st[:, 0].max(), np.median(st[:, 1]), st[:, 1].max(), st[:, 2].min(), st[:, 2].max(), np.median(st[:, 3]), 100 * (st[:, 3] > 3.84).mean()))
nlev = np.arange(1, N_SYM - 20)
E8["sequences_as_bits"] = []
for label, u in (("sin-hash fract(K sin n)", sl.sin_hash(nlev.astype(float))), ("Roberts fract(n / phi)", (nlev / sl.PHI) % 1.0), ("integer hash", sl.hash01(nlev))):
    f_, ac_, run_, chi_ = seq_stats(np.floor(u * 2).astype(np.int64), 2)
    E8["sequences_as_bits"].append({"sequence": label, "frequency_of_1": float(f_[1]), "largest_autocorrelation": ac_, "longest_run": run_, "chi2": chi_})
    print("   %-32s frequency of 1: %.4f; largest autocorrelation %.4f; longest run %d; chi2 of pairs %.2f" % (label + " as a bit:", f_[1], ac_, run_, chi_))

# other exponents: 3/2 and 7/3 (a hash), sqrt 3 and phi (a closed map of the symbol)
E8["hidden_integer"]["other_exponents"] = []
for name, p, fr, sheet in (("3/2", 1.5, Fraction(3, 2), 1), ("7/3", 7 / 3, Fraction(7, 3), 0)):
    nb = fr.denominator
    lo = max(math.pi / (p - 1), (2 * sheet - 1) * math.pi) + 0.05
    pool = []
    seen = set()
    while len(seen) < 6:
        oo = sl.lift_index_orbit(complex(math.log(c_star(p) * rng.uniform(0.5, 0.97)), rng.uniform(lo, (2 * sheet + 1) * math.pi) * (1 if rng.random() < 0.5 else -1)), p, N_SYM, exact_p=fr)
        sym = tuple((fr.numerator * abs(v)) % nb for v in oo["k"][20:-1])
        if oo["n"] == 0 and sym not in seen:
            seen.add(sym)
            pool.append(seq_stats(np.array(sym), nb))
    row = {"p": name, "sequences": len(pool), "largest_frequency_deviation": float(max(np.abs(r_[0] - 1 / nb).max() for r_ in pool)),
           "largest_autocorrelation_max": float(max(r_[1] for r_ in pool)), "longest_run_max": int(max(r_[2] for r_ in pool)),
           "chi2_median": float(np.median([r_[3] for r_ in pool])), "chi2_dof": (nb - 1) ** 2}
    E8["hidden_integer"]["other_exponents"].append(row)
    print("p = %s, %d different winding orbits of 2,000 levels: symbol frequencies within %.4f of 1/%d; largest autocorrelation %.4f; longest run %d; chi2 of pairs (%d dof) median %.2f"
          % (name, len(pool), row["largest_frequency_deviation"], nb, row["largest_autocorrelation_max"], row["longest_run_max"], row["chi2_dof"], row["chi2_median"]))
PHI_ORBIT = None
for name, p, ex_, law, label in (("sqrt 3", math.sqrt(3), (lambda: mp.sqrt(3)), (lambda s_, m_, p_: p_ * (m_ - s_)), "s' = fract(sqrt 3 (m - s))"),
                                 ("phi", sl.PHI, "phi", (lambda s_, m_, p_: p_ * m_ - s_ / p_), "s' = fract(phi m - s / phi)")):
    oo = sl.lift_index_orbit(complex(math.log(0.6 * c_star(p)), 6.5), p, 600, exact_p=ex_)
    s_, m_ = oo["sym"], oo["m"]
    closed = float(circ(s_[1:] - law(s_[:-1], m_[:-1], p)).max())
    u = np.abs(s_[20:])
    x_ = np.exp(2j * np.pi * u)
    x_ = x_ - x_.mean()
    ac_ = max(abs((x_[l:] * np.conj(x_[:-l])).mean()) / max((np.abs(x_) ** 2).mean(), 1e-30) for l in range(1, 21))
    dist = np.minimum(u, 1 - u)
    okd = dist > 1e-14
    slope = float(np.polyfit(np.arange(20, 20 + u.size)[okd][:60], np.log(dist[okd][:60]), 1)[0])
    row = {"p": name, "closed_map": label, "closed_map_largest_error": closed, "star_discrepancy": sl.star_discrepancy_1d(u), "random_level": 0.84 / math.sqrt(u.size),
           "largest_autocorrelation": float(ac_), "slope_of_ln_distance_from_an_integer": slope, "minus_ln_p": -math.log(p)}
    E8["hidden_integer"]["other_exponents"].append(row)
    print("p = %s, one winding orbit of 600 levels: the symbol obeys %s to %.0e; star discrepancy of the symbols %.4f (random numbers: %.4f); largest autocorrelation %.3f; "
          "ln(distance of the symbol from an integer) falls by %.4f per level (ln p = %.4f)" % (name, label, closed, row["star_discrepancy"], row["random_level"], ac_, -slope, math.log(p)))
    if name == "phi":
        PHI_ORBIT = dist

fig, axes = plt.subplots(1, 3, figsize=(14.5, 3.6))
axes[0].step(np.arange(1, 121), par[:120], where="mid", lw=0.8)
axes[0].set_xlabel("level n")
axes[0].set_title("p = 5/2: parity of the sheet index $k_n$ on one winding orbit", fontsize=9)
axes[1].plot([abs(v).bit_length() for v in kk_[:400]], lw=0.8)
axes[1].set_xlabel("level n")
axes[1].set_title("bits of $k_n$: 1.32 more per level, one read per level", fontsize=9)
axes[2].semilogy(np.arange(21, 21 + PHI_ORBIT.size), PHI_ORBIT + 1e-17, lw=0.8)
axes[2].set_xlabel("level n")
axes[2].set_title(r"$\varphi$: distance of fract($\varphi k_n$) from an integer", fontsize=9)
fig.tight_layout()
sl.save_fig(fig, "E8_hidden_integer")
display(fig)
plt.close(fig)

# %% [markdown]
# - **The lift is the principal map with one symbol per level (P7).** With the symbol $e^{2\pi i\,\mathrm{sym}_n}$ taken from $k_n$, the plain iteration $z \mapsto e^{2\pi i\,\mathrm{sym}_n}\operatorname{Pow}(z, p) + c$ reproduces $\ln\lvert z_n\rvert$ of the lift to $7\times10^{-16}$. For $5/2$ the symbol is the parity of $k_n$, and $\operatorname{bit}_0(k_{n+1}) = \operatorname{bit}_1(k_n) \oplus \operatorname{bit}_0(m_n)$ on 3,999 of 3,999 levels: the map is "multiply by 5, drop the last bit, add a small $m_n$", and the dropped bit is the symbol. $k_{4000}$ has 5,286 bits.
# - **Along $n$ the symbols are a hash.** Given the parity of $k_n$ and $m_n$, the next parity is odd with a frequency of 0.47 to 0.52. Forty pixels of the fringe have 38 different sequences, and their statistics are those of forty integer-hash sequences: frequency of an odd index 0.476 to 0.528 (hash 0.467 to 0.520), largest autocorrelation at the lags 1 to 20 a median 0.049 (0.046), longest run 8 to 14 (8 to 14). $3/2$ and $7/3$ behave the same way (frequencies within 0.022 and 0.017 of $1/b$).
# - **Across the picture they are not.** Below $c^*$, 400 random winding pixels share 24 sequences, and 321 of them share one. The symbols are a property of a patch, as E3 found for the index itself. Only at the fringe do the patches get small.
# - **Refuted for $\sqrt3$.** Its symbols are not equidistributed (star discrepancy 0.086 against 0.035 for random numbers) and are correlated (0.16). The reason is exact: $p^2 = 3$ is an integer, so the symbol obeys a closed map, $s' = \operatorname{fract}(\sqrt3\,(m - s))$, to $2\times10^{-16}$. The big integer is not needed: the symbol is the orbit of a small expanding map of the circle, with its own invariant density.
# - **$\varphi$ has a closed map too, and it contracts.** $p^2 = p + 1$ gives $s' = \operatorname{fract}(\varphi m - s/\varphi)$, to $2\times10^{-16}$. The distance of the symbol from an integer falls by 0.4812 $= \ln\varphi$ per level (right panel). This is the Pisot effect of E6 in one line: the symbols die out, so the lift turns into the principal map and $z_n$ converges.
#
# So C8's "phases that behave like $\operatorname{fract}(p^n x)$" has three cases. A rational exponent reads fresh digits of a growing integer: a hash along $n$. An algebraic integer of degree two has a closed symbol map: chaotic for $\sqrt3$, contracting for $\varphi$.
#
# ### Results 6: the frontier of the winding region
#
# If the symbols were free, which parameters could escape at all? `sl.branch_reach` follows every branch sequence. $M_{\text{all}}$ is the set where none escapes, $M_{\text{some}}$ the set where some sequence stays bounded. Any branch rule draws one path, so its non-escaping set lies between the two.

# %%
# P8 (a): every branch at once. M_all and M_some, and three rules between them
c_set, ext_set = sl.grid_c(0j, 3.6, 150)
t0 = time.time()
reach = sl.branch_reach(c_set, FR, max_iter=400, n_grid=512)
m_all, m_some = reach["first_out"] == 0, reach["all_out"] == 0
rad_set = np.abs(c_set)
E8["branch_sets"] = {"window": {"center": 0j, "width": 3.6, "px": 150}, "bitmap": 512, "seconds": time.time() - t0,
                     "M_all_share": float(m_all.mean()), "M_all_smallest_radius_outside": float(rad_set[~m_all].min()), "M_all_largest_radius_inside": float(rad_set[m_all].max()),
                     "M_some_share": float(m_some.mean()), "M_some_largest_radius": float(rad_set[m_some].max()), "not_closed": int((reach["closed"] == 0).sum()), "rules": []}
print("M_all (every branch sequence bounded): %.2f %% of the window, between the radii %.3f and %.3f (c* = %.4f). M_some (some sequence bounded): %.1f %%, out to |c| = %.3f (2^(1/(p-1)) = %.4f).  [%.0f s]"
      % (100 * m_all.mean(), rad_set[~m_all].min(), rad_set[m_all].max(), CS, 100 * m_some.mean(), rad_set[m_some].max(), R2, time.time() - t0))
RULES = {"lift": sl.lifted_escape(np.log(c_set), P, 400, backend="exact")["n"], "principal": sl.profile_escape(np.log(c_set), P, 400, index="principal")["n"],
         "c-anchored": sl.lifted_escape(np.log(c_set), P, 400, anchor="c")["n"]}
for name, n_ in RULES.items():
    ins = n_ == 0
    E8["branch_sets"]["rules"].append({"rule": name, "non_escaping": float(ins.mean()), "M_all_inside": int((ins & m_all).sum()), "M_all": int(m_all.sum()),
                                       "inside_M_some": int((ins & m_some).sum()), "pixels": int(ins.sum())})
    print("   %-10s does not escape on %.2f %% of the window; M_all lies inside that set on %d of %d pixels; the set lies inside M_some on %d of %d"
          % (name, 100 * ins.mean(), (ins & m_all).sum(), m_all.sum(), (ins & m_some).sum(), ins.sum()))


def reach_radius(deg, n_grid=1024, lo=0.30, hi=0.60, it=13):
    """Radius of M_all on the ray arg c = deg, by bisection."""
    u = cmath.exp(1j * math.radians(deg))
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if sl.branch_reach(np.array([[mid * u]]), FR, max_iter=600, n_grid=n_grid)["first_out"][0, 0] == 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


DEGS = np.arange(0.0, 120.01, 2.5)
RAD_ALL = np.array([reach_radius(d_) for d_ in DEGS])
E8["M_all_boundary"] = {"degrees": DEGS.tolist(), "radius": RAD_ALL.tolist(), "bitmap": 1024, "min": float(RAD_ALL.min()), "max": float(RAD_ALL.max()),
                        "mirror_defect": float(np.abs(RAD_ALL - RAD_ALL[::-1]).max())}
print("boundary of M_all by angle (one third of a turn, bitmap 1024): radius %.4f at 0 and 120 degrees, %.4f at 60, largest %.4f at %.1f degrees; mirror about 60 degrees to %.4f"
      % (RAD_ALL[0], RAD_ALL[24], RAD_ALL.max(), DEGS[RAD_ALL.argmax()], np.abs(RAD_ALL - RAD_ALL[::-1]).max()))
rs = np.arange(0.30, 0.62, 0.0004)
E8["rays"] = []
print("rays: radius of M_all | innermost radius at which the lift escapes, at 200 / 1,000 / 2,000 levels")
for deg in (120.5, 125, 130, 140, 150, 160, 170, 180):
    ra = reach_radius(deg, 2048)
    g_ray = (np.log(rs) + 1j * math.radians(deg))[None, :]
    inner = []
    for depth in (200, 1000, 2000):
        n_ = sl.lifted_escape(g_ray, P, depth, backend="exact", full=False)["n"][0]
        inner.append(float(rs[n_ > 0].min()))
    E8["rays"].append({"degrees": deg, "M_all_radius": ra, "lift_innermost_escape": inner})
    print("   %5.1f degrees: %.4f | %.4f  %.4f  %.4f" % (deg, ra, *inner))

# %%
# P8 (b): the creep on E3's frontier window: the lift, a walk with a hash, and symbol sequences
NXF = 500
c_f, ext_f = sl.grid_c(-0.42 + 0j, 0.36, NXF)
g_f = np.log(c_f)
DEPTHS = (200, 1000, 2000)
t0 = time.time()
reach_f = sl.branch_reach(sl.grid_c(-0.42 + 0j, 0.36, 100)[0], FR, max_iter=600, n_grid=1024)
ceiling = 1 - float((reach_f["first_out"] == 0).mean())
FRONT = {"lift": [sl.lifted_escape(g_f, P, d_, backend="exact", full=False)["n"] for d_ in DEPTHS]}
WALKS = [[sl.profile_escape(g_f, P, d_, index="pixel_hash", seed=s_, full=False)["n"] for d_ in DEPTHS] for s_ in (1, 2, 3)]
FRONT["walk"] = WALKS[0]
lev = np.arange(1, 2001)
SEQ = {"Roberts symbols": np.floor(2 * ((lev / sl.PHI) % 1.0)).astype(np.int64),
       "sin-hash symbols": np.floor(2 * sl.sin_hash(lev.astype(float))).astype(np.int64),
       "one integer-hash sequence": np.floor(2 * sl.hash01(lev, seed=7)).astype(np.int64),
       "all 0 (the principal rule)": np.zeros(2000, dtype=np.int64), "all 1": np.ones(2000, dtype=np.int64), "alternating": (lev % 2).astype(np.int64)}
for name, lv in SEQ.items():
    FRONT[name] = [sl.profile_escape(g_f, P, d_, index="levels", levels=lv, full=False)["n"] for d_ in DEPTHS]
E8["frontier"] = {"window": {"center": -0.42 + 0j, "width": 0.36, "px": NXF}, "depths": list(DEPTHS), "ceiling": ceiling,
                  "inside_c_star": float((np.abs(c_f) <= CS).mean()), "rows": [], "seconds": time.time() - t0}
print("E3's frontier window at %d px: M_all covers %.1f %% of it, so at most %.1f %% can ever escape (inside |c| <= c*: %.1f %%)   [%.0f s]"
      % (NXF, 100 * (1 - ceiling), 100 * ceiling, 100 * (np.abs(c_f) <= CS).mean(), time.time() - t0))
for name in ["lift", "walk"] + list(SEQ):
    ns = FRONT[name]
    share = [float((n_ > 0).mean()) for n_ in ns]
    if name == "walk":
        share = [float(np.mean([(w_[q] > 0).mean() for w_ in WALKS])) for q in range(3)]
    change = float(((ns[0] > 0) != (ns[2] > 0)).mean())
    run = int(np.diff(np.flatnonzero(np.concatenate(([True], SEQ[name][1:] != SEQ[name][:-1], [True])))).max()) if name in SEQ else None
    E8["frontier"]["rows"].append({"symbols": name, "escaping": share, "changed_200_to_2000": change, "longest_run": run})
    print("   %-28s escaping %.2f / %.2f / %.2f %% at 200 / 1,000 / 2,000 levels; %.2f %% of the pixels change between 200 and 2,000%s"
          % (name + ":", 100 * share[0], 100 * share[1], 100 * share[2], 100 * change, "" if run is None else "; longest run of one symbol %d" % run))
rad_f = np.abs(c_f)
E8["frontier"]["survival"] = []
print("share that has not escaped, in rings of |c|:  lift at 200 / 1,000 / 2,000 | walk (three seeds)")
for a_ in np.arange(0.38, 0.50, 0.01):
    m = (rad_f >= a_) & (rad_f < a_ + 0.01)
    row = [float((FRONT["lift"][q][m] == 0).mean()) for q in range(3)] + [float(np.mean([(w_[q][m] == 0).mean() for w_ in WALKS])) for q in range(3)]
    E8["frontier"]["survival"].append({"ring_from": float(a_), "lift": row[:3], "walk": row[3:]})
    print("   %.2f <= |c| < %.2f:  %.3f %.3f %.3f | %.3f %.3f %.3f" % ((a_, a_ + 0.01) + tuple(row)))


def blocks(mask, b=20):
    ny, nx = mask.shape
    return mask[:ny // b * b, :nx // b * b].reshape(ny // b, b, nx // b, b).mean(axis=(1, 3))


E8["frontier"]["blocks"] = []
for q, d_ in enumerate(DEPTHS):
    bl = blocks(FRONT["lift"][q] > 0)
    bw = np.mean([blocks(w_[q] > 0) for w_ in WALKS], axis=0)
    mid = (bw > 0.02) & (bw < 0.98)
    row = {"levels": d_, "rank_correlation": float(stats.spearmanr(bl.ravel(), bw.ravel())[0]), "mean_abs_difference": float(np.abs(bl - bw).mean()),
           "mixed_blocks": int(mid.sum()), "rank_correlation_mixed": float(stats.spearmanr(bl[mid], bw[mid])[0]), "mean_abs_difference_mixed": float(np.abs(bl - bw)[mid].mean())}
    E8["frontier"]["blocks"].append(row)
    print("blocks of 20 x 20 px, %4d levels: rank correlation of the escaped share, lift against walk: %.3f (%.3f in the %d blocks where the walk is between 2 and 98 %%); mean difference %.3f (%.3f there)"
          % (d_, row["rank_correlation"], row["rank_correlation_mixed"], row["mixed_blocks"], row["mean_abs_difference"], row["mean_abs_difference_mixed"]))

# %%
# P8 (c): white or not. The same fringe at three resolutions, and the unrolled picture with the boundary of M_all
def ring_corr(mask, rad, lo=0.40, hi=0.48, dr=0.004):
    """Correlation of 'escaped' between horizontal neighbours inside thin rings of |c| (the radial trend is removed)."""
    num = den = 0.0
    a, b = mask[:, :-1].astype(float), mask[:, 1:].astype(float)
    rm = 0.5 * (rad[:, :-1] + rad[:, 1:])
    for r0 in np.arange(lo, hi, dr):
        m = (rm >= r0) & (rm < r0 + dr)
        if m.sum() < 500:
            continue
        pm = 0.5 * (a[m].mean() + b[m].mean())
        if pm < 0.03 or pm > 0.97:
            continue
        num += ((a[m] * b[m]).mean() - a[m].mean() * b[m].mean()) * m.sum()
        den += pm * (1 - pm) * m.sum()
    return num / den if den > 0 else float("nan")


def mixed_share(n_, rad):
    """Share of the 2 x 2 blocks of the fringe 0.40 <= |c| < 0.48 that hold both escaped and non-escaped pixels."""
    e = n_ > 0
    ny, nx = e.shape
    fr_ = (rad >= 0.40) & (rad < 0.48)
    b = e[:ny // 2 * 2, :nx // 2 * 2].reshape(ny // 2, 2, nx // 2, 2).sum(axis=(1, 3))
    f2 = fr_[:ny // 2 * 2, :nx // 2 * 2].reshape(ny // 2, 2, nx // 2, 2).all(axis=(1, 3))
    return float(((b > 0) & (b < 4))[f2].mean())


E8["white"] = []
print("fringe 0.40 <= |c| < 0.48 of the same window, 200 levels: correlation of 'escaped' between horizontal neighbours, and share of mixed 2 x 2 blocks")
for nx in (600, 1200, 2400):
    cw, _ = sl.grid_c(-0.42 + 0j, 0.36, nx)
    rw = np.abs(cw)
    nl = sl.lifted_escape(np.log(cw), P, 200, backend="exact", full=False)["n"]
    row = {"px": nx, "lift_correlation": float(ring_corr(nl > 0, rw)), "lift_mixed": mixed_share(nl, rw)}
    txt = ""
    if nx <= 1200:
        nw_ = sl.profile_escape(np.log(cw), P, 200, index="pixel_hash", seed=3, full=False)["n"]
        n1_ = sl.profile_escape(np.log(cw), P, 200, index="levels", levels=SEQ["one integer-hash sequence"][:200], full=False)["n"]
        row.update({"walk_correlation": float(ring_corr(nw_ > 0, rw)), "walk_mixed": mixed_share(nw_, rw),
                    "one_sequence_correlation": float(ring_corr(n1_ > 0, rw)), "one_sequence_mixed": mixed_share(n1_, rw)})
        txt = ";  walk %.3f, %.3f;  one hash sequence for all pixels %.3f, %.3f" % (row["walk_correlation"], row["walk_mixed"], row["one_sequence_correlation"], row["one_sequence_mixed"])
    E8["white"].append(row)
    print("   %4d px: lift %.3f, %.3f%s" % (nx, row["lift_correlation"], row["lift_mixed"], txt))
dim = 2 - math.log2(E8["white"][0]["lift_mixed"] / E8["white"][2]["lift_mixed"]) / 2
E8["white_dimension"] = dim
print("   the mixed share of the lift falls by the factor %.2f per doubling: a boundary of dimension about %.2f" % (math.sqrt(E8["white"][0]["lift_mixed"] / E8["white"][2]["lift_mixed"]), dim))
del cw, rw, nl

gam_u, ext_u = sl.sheet_grid((-1.4, 0.2), (0, 2), 320, 192)
ex_u = sl.lifted_escape(gam_u, P, 400, backend="exact")
cls_u = sl.lift_classify(ex_u)
img_u = sl.palette(ex_u["mu"], phase=0.3)
img_u[cls_u == 2] = BROWN
img_u[cls_u == 0] = (0, 0, 0)
bound_u = np.log(np.interp(np.degrees(gam_u.imag[:, 0]) % 120.0, DEGS, RAD_ALL))
inside_u = gam_u.real < bound_u[:, None]
beyond = np.array([gam_u.real[0][ex_u["n"][j] == 0].max() - bound_u[j] for j in range(gam_u.shape[0]) if (ex_u["n"][j] == 0).any()])
E8["unrolled_frontier"] = {"re": [-1.4, 0.2], "sheets": [0, 2], "levels": 400, "inside_M_all_escaping": int((ex_u["n"][inside_u] > 0).sum()), "inside_M_all": int(inside_u.sum()),
                           "winding_reach_beyond_boundary_median_min_max": [float(np.median(beyond)), float(beyond.min()), float(beyond.max())]}
print("unrolled, sheets 0 to 2, 400 levels: %d of the %d pixels inside the boundary of M_all escape; the non-escaping set of a row ends %.3f beyond the boundary in ln|c| (median; %.3f to %.3f)"
      % ((ex_u["n"][inside_u] > 0).sum(), inside_u.sum(), np.median(beyond), beyond.min(), beyond.max()))

fig = plt.figure(figsize=(15.5, 13.2))
gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 0.72])
ax = fig.add_subplot(gs[0, 0])
img_s = np.ones(c_set.shape + (3,))
img_s[m_some] = (0.80, 0.84, 0.90)
img_s[RULES["principal"] == 0] = (0.55, 0.62, 0.74)
img_s[RULES["lift"] == 0] = (0.35, 0.18, 0.05)
img_s[m_all] = (0.0, 0.0, 0.0)
ax.imshow(img_s, origin="lower", extent=ext_set, interpolation="nearest")
tt = np.linspace(0, TWO_PI, 400)
for r_, ls in ((CS, ":"), (R2, "--")):
    ax.plot(r_ * np.cos(tt), r_ * np.sin(tt), color="k", lw=0.6, ls=ls)
ax.set_title("black: M_all; brown: lift; blue: principal; pale: M_some\ncircles: c* and $2^{1/(p-1)}$", fontsize=8)
PANELS = [("lift, 200 levels", FRONT["lift"][0]), ("lift, 2,000 levels", FRONT["lift"][2]), ("walk (hash of pixel and level), 2,000", FRONT["walk"][2]),
          ("one hash sequence for all pixels, 2,000", FRONT["one integer-hash sequence"][2]), ("Roberts symbols, 200", FRONT["Roberts symbols"][0]),
          ("Roberts symbols, 2,000", FRONT["Roberts symbols"][2]), ("all 1, 2,000", FRONT["all 1"][2])]
FIMG = {}
for q, (ttl, n_) in enumerate(PANELS):
    ax = fig.add_subplot(gs[(q + 1) // 4, (q + 1) % 4])
    FIMG[ttl] = count_pic(n_)
    ax.imshow(FIMG[ttl], origin="lower", extent=ext_f, interpolation="nearest")
    ax.set_title(ttl, fontsize=9)
ax = fig.add_subplot(gs[2, :])
ax.imshow(np.transpose(img_u, (1, 0, 2)), origin="lower", extent=(ext_u[2], ext_u[3], ext_u[0], ext_u[1]), aspect="auto", interpolation="nearest")
ax.plot(gam_u.imag[:, 0], bound_u, color="w", lw=0.9)
ax.axhline(math.log(CS), color="yellow", lw=0.6, ls="--")
ax.set_xlabel(r"Im $\gamma$ (three sheets)")
ax.set_ylabel(r"Re $\gamma = \ln|c|$")
ax.set_title("the lift unrolled, 400 levels: black trapped, brown winding; white: boundary of M_all; dashed: c*", fontsize=9)
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E8_frontier")

# %% [markdown]
# - **The two sets (top left).** $M_{\text{all}}$ is a rounded triangle: its boundary is at the radius 0.328 at $0^\circ$ and $120^\circ$ ($c^* = 0.3257$; the bitmap resolves 0.002), 0.373 at $60^\circ$ and $180^\circ$, and 0.388 at most. $M_{\text{some}}$ reaches $\lvert c\rvert = 1.49$, inside $2^{1/(p-1)} = 1.587$. Both have the threefold symmetry of $a - b = 3$. On every pixel $M_{\text{all}}$ lies inside the non-escaping set of the lift, of the principal rule and of the c-anchored rule, and each of those lies inside $M_{\text{some}}$. The rules of E1 to E5 differ only on $M_{\text{some}}$ without $M_{\text{all}}$.
# - **The winding region shrinks towards $M_{\text{all}}$.** On eight rays the innermost radius at which the lift escapes falls with the depth (0.466, 0.420, 0.402 at $180^\circ$ for 200, 1,000, 2,000 levels) and stays above the radius of $M_{\text{all}}$ (0.373 there; the gap at 2,000 levels is 0.024 to 0.037 on all eight). On the unrolled plane (bottom) no pixel inside the boundary of $M_{\text{all}}$ escapes (0 of 49,698), and the brown region ends a median 0.17 beyond it in $\ln\lvert c\rvert$ at 400 levels.
# - **The creep is a waiting time (P8).** E3's window again, at 500 px: the lift has 42.45 / 50.15 / 52.04 % escaping at 200 / 1,000 / 2,000 levels. Replace the symbol by an integer hash of (pixel, level): 43.92 / 50.41 / 52.18 %. The shares in rings of $\lvert c\rvert$ agree as well (0.483 against 0.514 not escaped at 2,000 levels in the ring from 0.42; 0.169 against 0.152 in the next), and the escaped share in blocks of 20 px has a rank correlation of 0.956 to 0.986 between the two. $M_{\text{all}}$ covers 36.6 % of the window, so at most 63.4 % can ever escape.
# - **A sequence without long runs creeps five times less.** With Roberts symbols, the same for every pixel, 19.5 / 21.3 / 21.5 % escape, and 1.95 % of the pixels change between 200 and 2,000 levels, against 9.6 % for the lift, 8.2 % for the per-pixel hash and 12.8 % for one hash sequence used by all pixels. The prediction said under 1 %; it is 2 %. A constant symbol does not creep at all (0.02 %), and "all 1" lets 58.85 % escape, the nearest any sequence tried comes to the ceiling.
# - **Not white.** In the fringe the lift's escaped mask has a neighbour correlation of 0.79, 0.88, 0.93 at 600, 1,200, 2,400 px; the per-pixel hash has 0.004. The share of mixed 2 x 2 blocks falls by the factor 1.75 per doubling (8.5, 4.9, 2.8 %): a boundary of dimension about 1.2 that the picture resolves better and better, not noise. The per-pixel hash keeps 46 % mixed blocks at every resolution.
#
# The picture of the frontier is therefore a halftone drawn with two different screens. The lift and the per-pixel hash reproduce the same grey level, the survival probability of a random walk on the branches; the hash does it with white static (top right), the lift with shards that are coherent wherever its symbols are shared (the two panels before it). One hash sequence for all pixels (second row, left) gives a third screen with the same frontier, and a Roberts sequence gives another set altogether.
#
# ### Results 7: twist profiles
#
# One kernel now holds every pointwise rule. An index rule says on which sheet the next power is taken; a twist adds a real number of turns to its phase. Scores are those of E3 to E5: cut edges from the 600 px and 1,200 px fields, escaping share, and seam edges in use for the rules that are branch rules (by continuation along every edge, 28 levels).

# %%
# P9: one kernel, every pointwise rule. Scores on scene A and on the test window of E4
N_C = 28
FULL = 1 << 14
cA, extA = sl.scene_grid("A", 600)
cA2, _ = sl.scene_grid("A", 1200)
gA, gA2 = np.log(cA), np.log(cA2)
gW, extW = sl.grid_gamma((-0.75, 0.55), (1.35, 3.05), 600, 785)
gW2, _ = sl.grid_gamma((-0.75, 0.55), (1.35, 3.05), 1200, 1570)
PROFILES = [("lift (T = 0)", dict()), ("principal (j = 0)", dict(index="principal")),
            ("sheet hash as a branch (j = hash(k) mod 2)", dict(index="sheet_hash", seed=1)),
            ("walk (j = hash(pixel, level) mod 2)", dict(index="pixel_hash", seed=1)),
            ("sheet hash as a rotation (T = h(k))", dict(twist="sheet_hash", amp=1.0, seed=1)),
            ("value noise (T = noise(k + t + 1/2))", dict(twist="value_noise", amp=1.0, seed=1)),
            ("sine twist, K = 1", dict(twist="sine", k_sine=1.0)), ("sine twist, K = 4", dict(twist="sine", k_sine=4.0)),
            ("sine twist, K = 2 pi K_h", dict(twist="sine", k_sine=KC)),
            ("uniform phases (hash of pixel, level)", dict(twist="pixel_hash", amp=1.0, seed=1))]
PICS = {}
E8["profiles"] = {"scene_A": [], "E4_window": []}
print("%-44s | scene A: cut edges, eligible, escaping | E4 window: cut edges, eligible, escaping, seam edges in use" % "profile")
for name, kw in PROFILES:
    out_row = []
    for scene, g_lo, g_hi in (("scene_A", gA, gA2), ("E4_window", gW, gW2)):
        lo = sl.profile_escape(g_lo, P, 200, **kw)
        hi = sl.profile_escape(g_hi, P, 200, full=False, **kw)
        met = sl.cut_metric(lo["mu"], hi["mu"])
        seam = None
        if "index" in kw and scene == "E4_window":                     # a branch rule: its seams by continuation along every edge
            it = sl.profile_escape(g_lo, P, N_C, n_itin=N_C - 1, **kw)
            used = sl.seams_in_use(sl.branch_seam_levels(it["gamma"], P, it["itin"], None, budget=FULL), lo["n"])
            seam = int((used["lvl_h"] > 0).sum() + (used["lvl_v"] > 0).sum())
        E8["profiles"][scene].append({"profile": name, "cut_edges": met["cut_edges"], "eligible_edges": met["eligible_edges"],
                                      "escaped_share": float((lo["n"] > 0).mean()), "seam_edges": seam, "flagged": int((lo["nu"] > 0).sum())})
        PICS[(scene, name)] = lo
        out_row.append((met["cut_edges"], met["eligible_edges"], 100 * (lo["n"] > 0).mean(), seam))
    print("%-44s | %5d %7d %6.2f %% | %5d %7d %6.2f %%  %s" % (name, out_row[0][0], out_row[0][1], out_row[0][2], out_row[1][0], out_row[1][1], out_row[1][2],
                                                                 "-" if out_row[1][3] is None else "{:,}".format(out_row[1][3])))
ZREFS = (("scene_A", gA, gA2, (("z-form, bounded reference c = 0.3i", cmath.log(0.3j), "principal"), ("z-form, escaping reference c = 1.9 + 1.9i", cmath.log(1.9 + 1.9j), "principal"))),
         ("E4_window", gW, gW2, (("z-form, trapped reference", complex(-0.699, 1.501), "lift"), ("z-form, exterior reference", complex(0.5012, 2.1978), "lift"))))
for scene, g_lo, g_hi, refs in ZREFS:
    for name, gref, rrule in refs:
        ref = sl.ref_orbit(gref, P, 200, rule=rrule)
        lo = sl.perturb_escape(g_lo, P, 200, ref, form="eps", rule="z")
        met = sl.cut_metric(lo["mu"], sl.perturb_escape(g_hi, P, 200, ref, form="eps", rule="z")["mu"])
        E8["profiles"][scene].append({"profile": name, "cut_edges": met["cut_edges"], "eligible_edges": met["eligible_edges"], "escaped_share": float((lo["n"] > 0).mean()),
                                      "seam_edges": None, "reference_escapes_at": int(ref["n_escape"])})
        PICS[(scene, name)] = lo
        print("%-44s on %s: cut edges %d, eligible %d, escaping %.2f %% (the reference escapes at level %d)" % (name, scene, met["cut_edges"], met["eligible_edges"], 100 * (lo["n"] > 0).mean(), ref["n_escape"]))
la = sl.lifted_escape(gA, P, 200, backend="exact")
_, n_pA, _ = sl.scene_principal("A", 600)
E8["profiles"]["controls"] = {"lift_differs_px": int((PICS[("scene_A", "lift (T = 0)")]["n"] != la["n"]).sum()),
                              "principal_differs_px": int((PICS[("scene_A", "principal (j = 0)")]["n"] != n_pA).sum())}
print("controls on scene A: the profile kernel against sl.lifted_escape: %d pixels differ; with index='principal' against sl.principal_escape: %d of 360,000 differ"
      % (E8["profiles"]["controls"]["lift_differs_px"], E8["profiles"]["controls"]["principal_differs_px"]))

# the fade: continuous on the cover, and what it costs
eps = 1e-7
pair = np.array([[0.3 + 1j * (math.pi - eps), 0.3 + 1j * (math.pi + eps)]])
jump = {}
for tw in ("value_noise", "sheet_hash"):
    w2 = sl.profile_escape(pair, P, 2, twist=tw, amp=1.0, seed=1)["b"] * P          # w_2 = B p
    jump[tw] = float(abs(w2[0, 1] - w2[0, 0]))
hstep = 1e-5
belt = []
for g0 in (0.4 + 0.05j, 0.2 + TWO_PI * 1j + 0.1j, -0.3 + 2 * TWO_PI * 1j - 0.2j, 0.6 - TWO_PI * 1j + 0.3j, 0.0 + 3 * TWO_PI * 1j, 0.5 + 4 * TWO_PI * 1j + 0.4j):
    pts = np.array([[g0 - hstep, g0 + hstep, g0 - 1j * hstep, g0 + 1j * hstep]])
    w2 = sl.profile_escape(pts, P, 2, twist="value_noise", amp=1.0, seed=1)["b"] * P
    d_a, d_b = (w2[0, 1] - w2[0, 0]) / (2 * hstep), (w2[0, 3] - w2[0, 2]) / (2 * hstep)
    measured = (d_a + 1j * d_b) / (d_a - 1j * d_b)
    xq = g0.imag / TWO_PI + 0.5
    tp = float((sl.value_noise(np.array([xq + 1e-6]), 1)[0] - sl.value_noise(np.array([xq - 1e-6]), 1)[0]) / 2e-6)
    u_ = P * g0 + 2j * math.pi * sl.value_noise(np.array([xq]), 1)[0]
    pred = -tp / (2 * P + tp + 2 * np.exp(g0 - u_))
    belt.append({"gamma": g0, "T_prime": tp, "measured": complex(measured), "predicted": complex(pred)})
E8["fade"] = {"jump_of_w2_across_the_sheet_edge": jump, "beltrami": belt, "largest_possible_T_prime": 1.875}
print("across the edge of sheets 0 and 1 (Im gamma = pi): w_2 jumps by %.1e with the value noise and by %.3f with the plain hash of the sheet index" % (jump["value_noise"], jump["sheet_hash"]))
print("Beltrami coefficient of gamma -> w_2 under the value noise, measured against -T' / (2p + T' + 2 X_1): "
      + "; ".join("|mu| = %.3f (T' = %+.2f, error %.0e)" % (abs(b_["measured"]), b_["T_prime"], abs(b_["measured"] - b_["predicted"])) for b_ in belt))

# the sine twist at K = 2 pi K_h is static, and it is the walk with uniform phases
st_, un_ = PICS[("scene_A", "sine twist, K = 2 pi K_h")], PICS[("scene_A", "uniform phases (hash of pixel, level)")]
radA = np.abs(cA)
angA = np.degrees(np.angle(cA))
E8["static"] = {"profile": []}
print("sine twist at K = 2 pi K_h against independent uniform phases, scene A: share that has not escaped, by |c|")
for a_, b_ in ((0.0, CS), (CS, 0.40), (0.40, 0.44), (0.44, 0.48), (0.48, 0.52), (0.52, 0.60), (0.60, R2), (R2, 2.0)):
    m = (radA >= a_) & (radA < b_)
    E8["static"]["profile"].append({"from": a_, "to": b_, "sine": float((st_["n"][m] == 0).mean()), "uniform": float((un_["n"][m] == 0).mean()), "px": int(m.sum())})
    print("   %.3f <= |c| < %.3f: %.4f against %.4f  (%d px)" % (a_, b_, (st_["n"][m] == 0).mean(), (un_["n"][m] == 0).mean(), m.sum()))
ringA = (radA >= 0.40) & (radA < 0.48)
sect = [float((st_["n"][ringA & (angA >= a_) & (angA < a_ + 45)] == 0).mean()) for a_ in range(-180, 180, 45)]
walk_sect = [float((PICS[("scene_A", "walk (j = hash(pixel, level) mod 2)")]["n"][ringA & (angA >= a_) & (angA < a_ + 45)] == 0).mean()) for a_ in range(-180, 180, 45)]


E8["static"]["sectors_sine"] = sect
E8["static"]["sectors_walk"] = walk_sect
E8["static"]["neighbour_correlation"] = {name: float(ring_corr(PICS[("scene_A", name)]["n"] > 0, radA, 0.40, 0.48, 0.01)) for name in
                                         ("sine twist, K = 2 pi K_h", "uniform phases (hash of pixel, level)", "walk (j = hash(pixel, level) mod 2)", "lift (T = 0)", "sine twist, K = 4", "sine twist, K = 1")}
print("ring 0.40 <= |c| < 0.48, share that has not escaped in eight sectors of 45 degrees: sine twist %s (spread %.3f); walk with two symbols %s (spread %.3f)"
      % (np.round(sect, 3), max(sect) - min(sect), np.round(walk_sect, 3), max(walk_sect) - min(walk_sect)))
print("correlation of 'escaped' between horizontal neighbours in that ring (in rings 0.01 wide, the radial trend removed): " + "; ".join("%s %.4f" % (k_, v_) for k_, v_ in E8["static"]["neighbour_correlation"].items()))
lev_diff = {}
for lv_ in (2, 3):
    d_s = np.abs(np.diff(sl.profile_escape(gA, P, lv_, twist="sine", k_sine=KC)["rho"], axis=1))
    d_l = np.abs(np.diff(sl.profile_escape(gA, P, lv_)["rho"], axis=1))
    lev_diff[lv_] = [float(np.nanmedian(d_s)), float(np.nanmedian(d_l))]
E8["static"]["median_neighbour_difference_of_ln_z"] = lev_diff
print("median |difference of ln|z_n|| between horizontal neighbours: level 2: %.4f (lift %.4f); level 3: %.4f (lift %.4f)" % (lev_diff[2][0], lev_diff[2][1], lev_diff[3][0], lev_diff[3][1]))

# P10: twists that depend on the level only (sl.twisted_escape)
nt = np.arange(1, 200)
wrap = lambda u: u - np.ceil(u - 0.5)
TWISTS = [("zero (the lift)", np.zeros(199)), ("sheet 1 of 5/2: fract(2.5^n)", sl.sheet_twists(1, 2.5, 200)),
          ("random", np.random.default_rng(3).random(199) - 0.5), ("Roberts: fract(n / phi)", wrap((nt / sl.PHI) % 1.0)),
          ("sin-hash: fract(K sin n)", wrap(sl.sin_hash(nt.astype(float)))), ("integer hash", wrap(sl.hash01(nt, seed=2))),
          ("decaying: 0.3 phi^-n", 0.3 * sl.PHI ** (-nt.astype(float))), ("constant 0.3", np.full(199, 0.3))]
E8["level_twists"] = []
TW_RES = {}
print("twists that depend on the level only, scene A: trapped / escaping / winding share, star discrepancy of the twists")
for name, tw in TWISTS:
    r_ = sl.twisted_escape(gA, P, 200, tw)
    cls = sl.lift_classify(r_)
    TW_RES[name] = (r_, cls)
    E8["level_twists"].append({"twists": name, "trapped": float((cls == 0).mean()), "escaping": float((cls == 1).mean()), "winding": float((cls == 2).mean()),
                               "star_discrepancy": sl.star_discrepancy_1d(tw % 1.0), "largest_non_escaping_radius": float(radA[r_["n"] == 0].max())})
    print("   %-30s %.4f / %.4f / %.4f   D* = %.3f   largest |c| that does not escape %.3f" % ((name,) + tuple(E8["level_twists"][-1][k_] for k_ in ("trapped", "escaping", "winding", "star_discrepancy", "largest_non_escaping_radius"))))

SHOW = ["lift (T = 0)", "principal (j = 0)", "sheet hash as a branch (j = hash(k) mod 2)", "walk (j = hash(pixel, level) mod 2)",
        "sheet hash as a rotation (T = h(k))", "value noise (T = noise(k + t + 1/2))", "sine twist, K = 1", "sine twist, K = 4",
        "sine twist, K = 2 pi K_h", "z-form, bounded reference c = 0.3i", "z-form, escaping reference c = 1.9 + 1.9i"]
fig, axes = plt.subplots(4, 4, figsize=(15.5, 16.2))
PIMG = {}
rowsA = {r_["profile"]: r_ for r_ in E8["profiles"]["scene_A"]}
for ax, name in zip(axes.ravel()[:11], SHOW):
    PIMG[name] = sl.palette(PICS[("scene_A", name)]["mu"])
    ax.imshow(PIMG[name], origin="lower", extent=extA, interpolation="nearest")
    ax.set_title("%s\ncut edges %d, escaping %.1f %%" % (name, rowsA[name]["cut_edges"], 100 * rowsA[name]["escaped_share"]), fontsize=8)
for ax, name in zip(axes.ravel()[11:], ["sheet 1 of 5/2: fract(2.5^n)", "random", "Roberts: fract(n / phi)", "sin-hash: fract(K sin n)", "decaying: 0.3 phi^-n"]):
    r_, cls = TW_RES[name]
    img = sl.palette(r_["mu"])
    img[cls == 2] = BROWN
    ax.imshow(img, origin="lower", extent=extA, interpolation="nearest")
    ax.set_title("level twists: %s\nescaping %.1f %%, trapped %.1f %%" % (name, 100 * (cls == 1).mean(), 100 * (cls == 0).mean()), fontsize=8)
for ax in axes.ravel():
    ax.set_xlim(-1.6, 1.6)
    ax.set_ylim(-1.6, 1.6)
    ax.set_xticks([])
    ax.set_yticks([])
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E8_profiles")

# %% [markdown]
# - **Controls.** With its defaults the kernel is `sl.lifted_escape` on every pixel of scene A (813 cut edges, as in E3); with `index="principal"` it differs from `sl.principal_escape` on 73 of 360,000 pixels (159 cut edges, as in E1), and its itinerary gives 146,951 seam edges on E4's window (E5: 146,945).
# - **A hash of the sheet index, as a branch rule** ($j = \operatorname{hash}(k) \bmod 2$): a picture of the principal type with other cuts and other decorations. 487 cut edges on scene A, 90.6 % escaping; 1,412 and 113,726 seam edges on E4's window. It is one more member of the family of E4 and E5, neither better nor worse.
# - **The same hash as a rotation** ($T = h(k)$, any real number): 1,136 cut edges, the most of any profile. It is cut on every $z_n \in \mathbb{R}^-$, and it is not mirror symmetric, so the seam of level 1 on the negative real axis shows.
# - **Perlin's fade.** Blending $h(k)$ into $h(k+1)$ across the sheet removes the jump at the sheet edge: $w_2$ jumps by $4\times10^{-7}$ across $\operatorname{Im}\gamma = \pi$ with the value noise and by 0.199 with the plain hash. The price is exact: the Beltrami coefficient of $\gamma \mapsto w_2$ is $-T'/(2p + T' + 2X_1)$ to $4\times10^{-10}$ at six points, up to 0.19 there. The map is no longer conformal. 738 cut edges remain on scene A (the seams of the sum, as for the lift), and in the c-plane the seam of level 1 is still there: the two sides of the negative real axis are a whole sheet apart on the cover.
# - **The sine twist.** $K = 1$ deforms the lift (663 cut edges). $K = 4$ is past the fold $K = p$: the angle map is no longer monotone, and the picture is a body with a comb (222 cut edges, 93.5 % escaping). At $K = 274{,}943$ the picture is static: the median difference of $\ln\lvert z_2\rvert$ between neighbours is 0.30 against 0.008 for the lift. Its survival profile in $\lvert c\rvert$ is that of independent uniform phases to 0.009 in every ring, it is circular (spread 0.027 over eight sectors, against 0.25 for the walk with two symbols, which has three corners), and its neighbour correlation is 0.02. Inside $c^*$ nothing escapes, as predicted; the prediction's outer radius is far too generous, because beyond 0.6 everything escapes within 200 levels.
# - **Twists by level (P10, the last five panels).** Sheet 1 of $5/2$, a random sequence, Roberts, the sin-hash and an integer hash give pictures that cannot be told apart by their classes: no trapped pixel in any, 96.10 to 96.24 % escaping. The star discrepancy of the twists runs from 0.007 (Roberts) to 0.068 and makes no difference. A decaying sequence keeps a trapped body of 1.1 % of the scene, a third of the lift's 3.65 %; a constant twist keeps 0.8 %.
# - **The z-forms of E5** are the principal twist with its cut turned at every level; their scores are E5's (473 and 756 on scene A).
#
# No profile lowers the cut edges of the principal rule on scene A without changing what is drawn, and the two that have none (the hash walk and the sine twist at the hash end) are static.
#
# ### Results 8: the Julia set as a sum of cosines
#
# C9 says that a Julia set near the circle is a sum of cosines. The point of the Julia set of $z^2 + c$ with the external angle $\theta$ is found by backward iteration, with the angles $2^k\theta$ formed in integers.

# %%
# P11 (C9): z^2 + c for a small c, over the external angle
MJ = 4096
JJ = np.arange(MJ)
THJ = TWO_PI * JJ / MJ


def julia_by_angle(c, n_back=60):
    """The point of the Julia set of z^2 + c with the external angle 2 pi j / MJ, by backward iteration.
    The angles 2^k theta are formed in integers, so nothing is lost in doubling them."""
    z = np.exp(1j * TWO_PI * ((JJ * pow(2, n_back, MJ)) % MJ) / MJ)
    for k in range(n_back - 1, -1, -1):
        guide = np.exp(1j * TWO_PI * ((JJ * pow(2, k, MJ)) % MJ) / MJ)
        r = np.sqrt(z - c + 0j)
        z = np.where((r * np.conj(guide)).real >= 0, r, -r)
    return z


A1 = np.zeros(MJ, dtype=complex)
for n in range(1, 60):
    A1 -= 2.0 ** (-n) * np.exp(-1j * TWO_PI * ((JJ * pow(2, n, MJ)) % MJ) / MJ)
B2 = np.zeros(MJ, dtype=complex)
for n in range(0, 60):
    B2 -= 2.0 ** (-n - 1) * A1[(JJ * pow(2, n, MJ)) % MJ] ** 2
E8["julia"] = {"angles": MJ, "sup_a": float(np.abs(A1).max()), "sup_b": float(np.abs(B2).max()), "rows": []}
for c in (0.1, 0.05, 0.025, 0.0125):
    z = julia_by_angle(c)
    u = z * np.exp(-1j * THJ)
    Fc = np.fft.fft(u - 1) / MJ
    lines = np.zeros(MJ, bool)
    for n in range(1, 12):
        lines[(-2 ** n) % MJ] = True
    row = {"c": c, "functional_equation": float(np.abs(z[(2 * JJ) % MJ] - (z ** 2 + c)).max()), "first_order_error": float(np.abs(u - (1 + c * A1)).max()),
           "second_order_error": float(np.abs(u - (1 + c * A1 + c * c * B2)).max()), "radius_error": float(np.abs(np.abs(z) - (1 + c * A1.real)).max()),
           "amplitude": float(np.abs(np.abs(z) - 1).max()),
           "coefficient_ratio_error_n1_to_8": [float(abs(Fc[(-2 ** n) % MJ] / (-c * 2.0 ** (-n)) - 1)) for n in range(1, 9)],
           "power_on_the_lines": float((np.abs(Fc) ** 2)[lines].sum() / (np.abs(Fc) ** 2).sum())}
    E8["julia"]["rows"].append(row)
    print("c = %.4f: z(2 theta) = z(theta)^2 + c to %.0e; first order off by %.5f = %.3f c^2; with the second term %.6f = %.2f c^3; |z| against 1 - c sum 2^-n cos(2^n theta): %.5f, of an amplitude %.4f"
          % (c, row["functional_equation"], row["first_order_error"], row["first_order_error"] / c ** 2, row["second_order_error"], row["second_order_error"] / c ** 3, row["radius_error"], row["amplitude"]))
    print("      Fourier coefficient at the frequency -2^n over -c 2^-n, n = 1 .. 8: off by %s; %.3f %% of the power on these lines"
          % (np.round(row["coefficient_ratio_error_n1_to_8"], 3), 100 * row["power_on_the_lines"]))
rj = E8["julia"]["rows"]
print("halving c divides the first-order error by %.2f and %.2f" % (rj[1]["first_order_error"] / rj[2]["first_order_error"], rj[2]["first_order_error"] / rj[3]["first_order_error"]))
zj = julia_by_angle(0.05)
phj = np.angle(zj)
polar = np.zeros(MJ)
for n in range(1, 41):
    polar -= 0.05 * 2.0 ** (-n) * np.cos((2.0 ** n) * phj)
E8["julia"]["polar_reading_error_c_0.05"] = float(np.abs(np.abs(zj) - 1 - polar).max())
print("c = 0.05, the same formula read over the polar angle of the point: off by %.5f (over the external angle: %.5f)" % (E8["julia"]["polar_reading_error_c_0.05"], rj[1]["radius_error"]))

# the same for z^(5/2) + c on the cover: the coast w(Theta) = i Theta + omega(Theta), from w(p Theta) = p w + Log(1 + c e^(-p w))
cJ, NTJ, SHJ, NBJ = 0.05, 1024, 8, 34
numJ = np.arange(NTJ * SHJ)                             # Theta_j = 2 pi j / NTJ over SHJ sheets
PHJ = [np.array([((int(j) * 5 ** k) % (NTJ * 2 ** k)) / (NTJ * 2 ** k) for j in numJ]) for k in range(1, NBJ + 1)]     # p^k Theta / 2 pi mod 1, exactly
omJ = np.zeros(numJ.size, dtype=complex)
for k in range(NBJ, 0, -1):
    e_ = np.exp(-1j * TWO_PI * PHJ[k - 1])
    prev = omJ / P
    for _ in range(40):
        prev = (omJ - np.log(1 + cJ * e_ * np.exp(-P * prev))) / P
    omJ = prev
predJ = np.zeros(numJ.size)
for n in range(1, NBJ + 1):
    predJ -= cJ * P ** (-n) * np.cos(TWO_PI * PHJ[n - 1])
shifts = {s_: float(np.abs(omJ.real[: NTJ * (SHJ - s_)] - omJ.real[NTJ * s_:]).max()) for s_ in (1, 2, 4)}
wJ = 1j * TWO_PI * numJ / NTJ + omJ


def forward_lift(w0, n=14):
    w = w0.copy()
    with np.errstate(all="ignore"):
        for _ in range(n):
            w = P * w + np.log(1 + cJ * np.exp(-P * w))
    return w


fin, fout = forward_lift(wJ[:2048:7] - 0.02).real, forward_lift(wJ[:2048:7] + 0.02).real
E8["julia_cover"] = {"p": "5/2", "c": cJ, "sheets": SHJ, "error": float(np.abs(omJ.real - predJ).max()), "error_over_c2": float(np.abs(omJ.real - predJ).max() / cJ ** 2),
                     "amplitude": float(np.abs(omJ.real).max()), "shift_differences": shifts, "forward_inside_median": float(np.median(fin)), "forward_outside_median": float(np.median(fout))}
print("z^(5/2) + 0.05 on the cover, %d sheets of the unrolled angle: ln|z| of the coast against -c sum p^-n cos(p^n Theta): off by %.5f = %.2f c^2 (amplitude %.4f)"
      % (SHJ, E8["julia_cover"]["error"], E8["julia_cover"]["error_over_c2"], E8["julia_cover"]["amplitude"]))
print("   the coast one, two, four sheets further differs by %.4f, %.4f, %.4f; 14 levels of the lift from 0.02 inside / outside it: Re w = %.1f / %.0f (median)"
      % (shifts[1], shifts[2], shifts[4], np.median(fin), np.median(fout)))

fig, axes = plt.subplots(1, 3, figsize=(15, 4.0))
axes[0].plot(THJ, np.abs(zj), lw=0.7, label=r"$|z(\theta)|$ of the Julia set")
axes[0].plot(THJ, 1 + 0.05 * A1.real, lw=0.7, label=r"$1 - c\sum 2^{-n}\cos 2^n\theta$")
axes[0].legend(fontsize=8)
axes[0].set_xlabel(r"external angle $\theta$")
axes[0].set_title(r"$z^2 + 0.05$", fontsize=9)
Fj = np.fft.fft(zj * np.exp(-1j * THJ) - 1) / MJ
axes[1].loglog(np.arange(1, 2048), np.abs(Fj[::-1][:2047]) + 1e-18, lw=0.5)
axes[1].loglog(2.0 ** np.arange(1, 11), 0.05 * 2.0 ** (-np.arange(1, 11)), "ro", ms=3, label=r"$c\,2^{-n}$ at $2^n$")
axes[1].legend(fontsize=8)
axes[1].set_xlabel("frequency")
axes[1].set_title("Fourier amplitudes: octaves with the gain 1/2", fontsize=9)
axes[2].plot(numJ[: NTJ * 4] / NTJ, omJ.real[: NTJ * 4], lw=0.6, label="coast of the lift")
axes[2].plot(numJ[: NTJ * 4] / NTJ, predJ[: NTJ * 4], lw=0.6, label=r"$-c\sum p^{-n}\cos p^n\Theta$")
axes[2].legend(fontsize=8)
axes[2].set_xlabel(r"$\Theta / 2\pi$ (four sheets)")
axes[2].set_title(r"$z^{5/2} + 0.05$ on the cover: lacunarity 5/2, no two sheets alike", fontsize=9)
fig.tight_layout()
sl.save_fig(fig, "E8_julia")
display(fig)
plt.close(fig)

# %% [markdown]
# - **First order (P11).** $z(\theta)e^{-i\theta} = 1 + c\,a(\theta)$ with $a = -\sum 2^{-n}e^{-i2^n\theta}$ is off by $1.115\,c^2$ at $c = 0.05$ (0.0028 of an amplitude of 0.053) and by $1.05\,c^2$ and $1.03\,c^2$ at 0.025 and 0.0125; halving $c$ divides the error by 4.23 and 4.11. 99.97 % of the power is on the lines $2^n$, and the coefficients are $-c\,2^{-n}$ to 2.5 % ($n = 2$) and 6 % ($n = 8$).
# - **Second order.** With $b = -\sum 2^{-n-1}a(2^n\theta)^2$ the error is $2.3\,c^3$. Both $a$ and $b$ are bounded by 1.
# - **The angle matters.** Read over the polar angle of the point instead of the external angle, the same formula is off by 0.0052, nearly twice as much at 4,096 points.
# - **Lacunarity $p$.** For $z^{5/2} + 0.05$ on the cover the coast of the lift is $-c\sum p^{-n}\cos(p^n\Theta)$ to $0.85\,c^2$. Its octaves have the frequencies $2.5^n$ on the unrolled angle, so no two sheets are alike: the coast one, two, four sheets further differs by 0.056, 0.023, 0.010 (level $n$ repeats every $2^n$ sheets, and its amplitude is $c\,p^{-n}$).
#
# So the Julia set of $z^2 + c$ is, to first order, the fBm of a shader with cosines for noise: gain 1/2, lacunarity 2. What replaces the hash is the doubling map, and for a non-integer exponent the lacunarity is the exponent.
#
# ### Results 9: views and gallery candidates
#
# Two pictures from the noise family that stand on their own.

# %%
# The noise family as pictures
gv, ext_v = sl.grid_c(0j, 1.0, 900)
rv = sl.circle_escape(gv, 1.0, 1500, crit=1, tol=1e-8)
img_v = circle_rgb(rv)
gh, ext_h = sl.grid_c(0j, 2.2, 900)
rh = sl.profile_escape(np.log(gh), P, 400, index="pixel_hash", seed=1)
img_h = count_pic(rh["n"], period=32.0, inside=(0.0, 0.0, 0.0))
E8["views"] = {"circle_K1": {"escaping": float((rv["n"] > 0).mean()), "flagged": int((rv["nu"] > 0).sum())},
               "walk_halo": {"escaping": float((rh["n"] > 0).mean()), "largest_non_escaping_radius": float(np.abs(gh)[rh["n"] == 0].max())}}
fig, axes = plt.subplots(1, 2, figsize=(14.5, 7.4))
axes[0].imshow(img_v, origin="lower", extent=ext_v, interpolation="nearest")
axes[0].set_title(r"the circle map at K = 1 over complex $\Omega$: Arnold tongues as a necklace of discs", fontsize=9)
axes[0].set_xlabel(r"Re $\Omega$")
axes[0].set_ylabel(r"Im $\Omega$")
axes[1].imshow(img_h, origin="lower", extent=ext_h, interpolation="nearest")
axes[1].set_title(r"$z^{5/2} + c$ with the branch drawn by a hash at every level: a halftone of the survival probability", fontsize=9)
axes[1].set_xlabel("Re c")
axes[1].set_ylabel("Im c")
fig.tight_layout()
_ = sl.show_as_jpeg(fig, "E8_views")

CIRCLE_NOTE = "escaping pixels by the smooth count (ember: upper end, dusk: lower end, period 6); the others by the period of their cycle, shaded by ln|multiplier| (circle_rgb in entry E8)"
sl.add_candidate("E8_circle_necklace", "E8",
                 {"map": "circle map z -> z + Omega - (K / 2 pi) sin(2 pi z)", "K": 1.0, "view": "Omega", "center": [0.0, 0.0], "width": 1.0, "max_iter": 1500,
                  "kernel": "sl.circle_escape(omega, 1.0, 1500, crit=1, tol=1e-8)", "backend": "float64 (the map is entire)", "colouring": CIRCLE_NOTE},
                 thumb(img_v, "E8_cand_circle_necklace", (480, 480)),
                 "The Arnold tongues of the circle map seen from the complex plane: a period-1 region with a necklace of discs, and fans of escape to both ends of the cylinder. "
                 "One period of Re Omega; K = 0.5 and K = 2 are other members.")
sl.add_candidate("E8_circle_copy", "E8",
                 {"map": "circle map", "K": 2.0, "view": "Omega", "center": [0.4628, 0.0], "width": 0.012, "max_iter": 4000,
                  "kernel": "sl.circle_escape(omega, 2.0, 4000, crit=1, tol=1e-8)", "colouring": CIRCLE_NOTE},
                 thumb(ZIMG[2], "E8_cand_circle_copy", (480, 480)),
                 "A small Mandelbrot copy on the period-3 window of the circle map at K = 2: what a critical point gives and the exponential family cannot.")
sl.add_candidate("E8_tongue", "E8",
                 {"map": "circle map", "K": 0.5, "view": "Omega", "center": [0.338523, -0.004], "width": 0.11, "max_iter": 4000,
                  "kernel": "sl.circle_escape(omega, 0.5, 4000, crit=1, tol=1e-8)", "colouring": CIRCLE_NOTE},
                 thumb(ZIMG[0], "E8_cand_tongue", (480, 480)),
                 "The tongue 1/3 at K = 0.5: two discs joined on the real axis, one whole and one torn into fans, with the smaller tongues strung along the axis.")
sl.add_candidate("E8_walk_halo", "E8",
                 {"map": "power", "p": 2.5, "view": "c", "center": [0.0, 0.0], "width": 2.2, "max_iter": 400, "branch": "index='pixel_hash': the branch of z^p drawn by an integer hash of (pixel, level)",
                  "kernel": "sl.profile_escape(np.log(c), 2.5, 400, index='pixel_hash', seed=1)", "colouring": "escape index, sl.palette period 32; not escaped: black"},
                 thumb(img_h, "E8_cand_walk_halo", (480, 480)),
                 "Every branch at once, sampled by a hash: a three-cornered core (the set where every branch stays bounded) in a halo of static. Supersampling turns the static into a smooth survival probability.")
sl.add_candidate("E8_frontier_shards", "E8",
                 {"map": "power", "p": 2.5, "view": "c", "center": [-0.42, 0.0], "width": 0.36, "max_iter": 2000, "branch": "z-anchored lift, pointwise", "backend": "exact",
                  "colouring": "escape index, sl.palette period 24; not escaped: brown"},
                 thumb(FIMG["lift, 2,000 levels"], "E8_cand_frontier_shards", (480, 480)),
                 "The frontier of the winding region again (candidate E3_winding_frontier), now with its explanation: the lift dithers a survival probability with the digits of its own sheet index.")
E8["defaults"] = {"twist_profile": "none by default; sl.profile_escape(gamma, p, n, index=..., twist=...) holds the whole family",
                  "branch_rules_agree": "outside |c| = 2^(1/(p-1)) and inside M_all (sl.branch_reach); they can differ only between",
                  "hash": "sl.hash01 (integer mixer); sl.sin_hash is kept as a specimen",
                  "circle_map": "sl.circle_escape(omega, K, n): float64, both critical points, period colouring"}
sl.save_result("E8", E8)
print("wrote results/E8.json and five gallery candidates")

# %% [markdown]
# Left: the circle map at $K = 1$, where the two critical points merge; no pixel is flagged. Right: $z^{5/2} + c$ with the branch drawn by an integer hash at every level and every pixel, 400 levels: the black core is $M_{\text{all}}$ with its three corners and the survivors around it (nothing beyond $\lvert c\rvert = 0.49$), and the halo is a halftone of the survival probability.
#
# **Verdict.**
#
# **Do the noise threads belong to the same theory? Yes, and the sheet index is the link in each of them.**
#
# - **The sin-hash keeps the fractional part and throws the integer part away.** It is the argument of the entire function $\exp(2\pi iK\sin z)$, exact to $8.5\times10^{-12}$. Because the function is smooth, the hash is not one: its characteristic function, its correlations and its spectrum are Bessel functions of $K$, with no parameter to fit, and all three were measured ($J_0$ to $1.5\times10^{-6}$; $-0.1954$ at the lag 710; 99.98 % of the power on 550,687 lines). In float32 it has 8 bits.
# - **The Roberts sequence throws nothing away.** It is the circle map at $K = 0$, where the integer part is only counted. Any $K > 0$ costs the $1/N$ rate ($0.116\,K$), and the hash end of the same family reaches $1/\sqrt N$.
# - **The lift of $z^{a/b} + c$ feeds the integer part back, one base-$b$ digit per level.** Along $n$ those digits pass every test an integer hash passes. Across the picture they are shared by patches, so the frontier of the winding region is a resolved fractal (dimension about 1.2), not noise. Its grey level is the survival probability of a random walk on the branches (42.45 / 50.15 / 52.04 % against 43.92 / 50.41 / 52.18 %), and its limit is the set $M_{\text{all}}$ where every branch stays bounded.
# - **Perlin's fade is what a repair of a branch cut would be, and it costs analyticity.** The blended hash of the sheet index is continuous on the cover and has the Beltrami coefficient $-T'/(2p + T' + 2X_1)$.
# - **A Julia set near the circle is an fBm of cosines** with the dynamics as its octave doubling: error $1.1\,c^2$.
#
# **Does a twist profile or the circle map earn a place in the final parameter set?** A twist profile does not: none of those tried repairs a picture, and the informative ones are already rules of E1 to E5 under other names. The kernel `sl.profile_escape` earns a place as the one implementation of the pointwise rules. The circle map earns a place in the gallery as the member of the noise family with pictures of its own, and `sl.branch_reach` earns a place in the final solution: it says where the choice of a branch rule can matter at all.
#
# **Claims.**
#
# | Clause | Outcome |
# |---|---|
# | C1: $\operatorname{fract}(K\sin x)$ is the branch cut of an entire function | Confirmed to $8.5\times10^{-12}$. Consequences measured: 8 bits in float32; $J_0$ distribution with two spikes; echoes at 355 and 710; a line spectrum |
# | C1: its branch-consistent version is the smooth $K\sin x$ | Confirmed in the sense that matters here: as a twist the two cannot be told apart ($e^{2\pi i\operatorname{fract}T} = e^{2\pi iT}$), and the static of the picture is sampling, not a discontinuity |
# | C1: Roberts' $\operatorname{fract}(n\alpha)$ is a rigid rotation | Confirmed as the member $K = 0$ of the circle-map family, the only one with a discrepancy of order $1/N$ (0.00071 at 3,000 points; $0.116\,K$ beyond) |
# | C1: Perlin noise is a hash of the sheet index, interpolated within the sheet | Confirmed as a construction (`sl.value_noise`), and as a twist: continuous across the sheet edge ($4\times10^{-7}$ against 0.199), not conformal |
# | C8: winding orbits receive phases that behave like $\operatorname{fract}(p^n x)$ | Confirmed for rational exponents along $n$ (38 sequences as good as 40 hash sequences). Corrected for algebraic integers of degree two: a closed symbol map, chaotic for $\sqrt3$, contracting for $\varphi$ |
# | C8: the same stretch-and-wrap mechanism as $\operatorname{fract}(K\sin x)$ | Confirmed, with the rates: 1.3 bits per level against 17 bits per step. The sine twist at the hash end and the lift's frontier have the same kind of survival profile; one is static, the other shards |
# | C8: twist profiles unify the options | Confirmed: one kernel reproduces the lift (0 pixels differ) and the principal rule (73 of 360,000), and holds the hash, the value noise and the sine twist. None is a repair |
# | C9: the Julia set of $z^2 + c$ is the circle with the radius $1 - c\sum2^{-n}\cos2^n\theta$ | Confirmed with $\theta$ the external angle: error $1.115\,c^2$ at $c = 0.05$, ratio 4.2 on halving $c$; second-order term found ($2.3\,c^3$) |
# | C9: an fBm whose octave doubling is replaced by the dynamics | Confirmed, and extended: for $z^{5/2} + c$ on the cover the lacunarity is $5/2$ (error $0.85\,c^2$) |
#
# | # | Prediction | Outcome |
# |---|---|---|
# | P1 | Identity to $K2^{-52}$; float32 steps of 1/256 on 46 % | Confirmed: $8.5\times10^{-12}$; 46.0 %, 259 values (256 predicted; a few inputs at the edge of the range) |
# | P2 | $J_0(2\pi jK)$; spikes of 21 % and 6.8 % | Confirmed: $1.5\times10^{-6}$; 21.5 and 21.4 %, 6.9 and 6.8 % |
# | P3 | $-0.195$ at 710, $+0.099$ at 355 | Confirmed: $-0.1954$, $+0.0992$; also $-0.2696$ at 104,348 and $+0.1661$ at 208,696 |
# | P4 | A comb; over 95 % of the power on the lines at $2^{24}$; nothing at $2^{16}$ | Confirmed (99.98 % on 550,687 lines), with one correction: at $2^{16}$ the largest ordinate is 17.4 times the mean, not the 11 of a hash |
# | P5 | Hash identity; $0.116\,K$; the rotation alone is low-discrepancy | Confirmed: $3\times10^{-7}$; 0.0035 / 0.0117 / 0.0226; 0.0150 at the hash end |
# | P6 | No horizon; the period-1 region; tongue widths; centres; Mandelbrot copies | Confirmed: 0 pixels flagged; disagreement only within 2 % of $\lvert\mu\rvert = 1$; 0.998 to 0.929 of $K^2/4\pi$; 27 components with a cusp at $K = 0.5$ and a checked copy at $K = 2$ (3.150 and 4.368) |
# | P7 | One symbol per level; fair for $5/2$, $3/2$, $7/3$; random for $\sqrt3$; dying for $\varphi$ | Confirmed except for $\sqrt3$, which is refuted: discrepancy 0.086, autocorrelation 0.16, a closed map |
# | P8 | $M_{\text{all}} \subseteq$ rule $\subseteq M_{\text{some}}$; the frontier tends to $M_{\text{all}}$; the walk within 5 points; Roberts under 1 %; not white | Confirmed (walk within 1.5 points; correlation 0.79 to 0.93), except the Roberts number: 1.95 %, five times less than the lift but not under 1 % |
# | P9 | Controls; the fade against the cut; the sine twist static and circular at the hash end | Confirmed (Beltrami to $4\times10^{-10}$; survival profile to 0.009; neighbour correlation 0.02). The outer radius of the static was overestimated: nothing survives beyond 0.6 |
# | P10 | No trapped class unless the twists die out; hash and Roberts alike | Confirmed: 0 trapped pixels, 96.10 to 96.24 % escaping. The decaying sequence keeps a third of the lift's body, not all of it |
# | P11 | First order to $c^2$, ratio 4; second order; lacunarity $p$ | Confirmed: $1.115\,c^2$, 4.23 and 4.11, $2.3\,c^3$, $0.85\,c^2$ |
#
# **Refuted and abandoned along the way.**
#
# - *$\operatorname{fract}(\sqrt3\,k_n)$ as random numbers* (P7). $p^2 = 3$ closes the symbol map. The same algebra explains $\varphi$.
# - *"No line stands out at $N = 2^{16}$"* (P4). The Bessel weights peak at $\lvert m\rvert = 2\pi K$, and those lines show a little.
# - *Roberts symbols stop the creep* (P8). They cut it by a factor of five. Runs of length 2 are enough for some escapes.
# - *The static of the sine twist reaches out to $2^{1/(p-1)}$* (P9). That radius bounds what can survive under some phases; with random phases nothing survives beyond 0.6 for 200 levels.
# - *A decaying twist keeps the lift's body* (P10). It keeps a third.
# - *"No cardioid at $K = 0.5$"*, a reading during exploration. The first search looked at the upper right quarter and ranked components by radius; the copies are small (up to $1.4\times10^{-3}$) and two thirds of them are below the real axis.
# - *A test for satellites by the periods found on a ring around a component.* It misfiled components at the edge of the window. Replaced by a roundness test, checked on the two components of $K = 2$.
# - *The ratio of the centres of periods $q$, $2q$, $4q$ for a copy at $K = 0.5$.* Newton's method for the period $4q$ returns the centre of period $2q$, which solves the same equation. Done at $K = 2$ on the real axis, where the centres can be told apart.
# - *The neighbour correlation of the static in a wide ring* (0.37, all of it the radial trend). Thin rings give 0.02.
# - *The Beltrami coefficient at points chosen at random.* Near the middle of a sheet the fade is steep and the coefficient large; near its edge both vanish.
# - *`sl.branch_reach` at 1,024 cells for a whole picture* (53 s for 240 x 240 parameters). The picture uses 512 cells and the radii use 1,024 and 2,048.
# - *Not run:* the 2-D shader hash $\operatorname{fract}(\sin(\operatorname{dot}(p, (12.9898, 78.233)))\,43758.5453)$; gradient (as opposed to value) noise; a rotation-number colouring of the circle-map plane; $M_{\text{all}}$ and $M_{\text{some}}$ for $3/2$ and $7/3$; the creep beyond 2,000 levels; twist profiles for a complex exponent.
#
# **Carried forward.**
#
# - **The tools.** `sl.profile_escape` (every pointwise rule: index rules and twists), `sl.branch_reach` ($M_{\text{all}}$ and $M_{\text{some}}$), `sl.lift_index_orbit` (the sheet index as an integer), `sl.circle_escape` and `sl.circle_map_orbit`, `sl.hash01`, `sl.sin_hash`, `sl.value_noise`. `circle_rgb`, `count_pic`, `seq_stats`, `ring_corr`, `component_shape` and `julia_by_angle` live in this entry.
# - **For the final solution (F1).** The branch rules agree outside $\lvert c\rvert = 2^{1/(p-1)}$ and inside $M_{\text{all}}$; they can differ only between. A rule is a choice of one symbol per level; the lift's choice is a hash of its own making. "Twist profile" need not be a parameter of the final render: no profile repairs a cut, and Perlin's fade shows why (continuity of a twist and analyticity exclude each other unless the twist is constant). The horizon of E3 has a one-line relative in every shader: the float32 sin-hash has 8 bits.
# - **For E9.** `sl.hash01` is the integer hash for white jitter and white dither; `sl.sin_hash` should not be used for either (spikes at 0.4547 and 0.5453, echoes at 355 and 710, 8 bits in float32). The hash walk (`index="pixel_hash"`) turns into a smooth picture of the survival probability under supersampling: a test case for sampling patterns, since its error is pure sampling noise. `circle_rgb` is a period colouring for the circle map; it uses two palettes for the two ends.
# - **For F2.** Candidates `E8_circle_necklace`, `E8_circle_copy`, `E8_tongue`, `E8_walk_halo`, `E8_frontier_shards`. All are pointwise kernels. The circle map needs no exact arithmetic.

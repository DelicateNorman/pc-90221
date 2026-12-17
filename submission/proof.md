# A common stabilizer span with exponent below 0.3899

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90221 — 17 December 2026

**Theorem 1.** Write $r_n$ for the fewest pure stabilizer rays whose complex span contains $\operatorname{Sym}^n(\mathbb C^2)$. Then
$$
\gamma_{\rm sym}=\lim_{n\to\infty} n^{-1}\log_2 r_n < 3899/10000.
$$
This is a computer-assisted partial result. We do not determine the limit. The bound is for a *single* list covering every Dicke vector, without approximation.

**What changes.** Tang, Zhu, Bai and Wang [1, Theorem 1] give $\gamma_{\rm sym}<0.39$ with an unspecified strict saving. We use their balanced interpolation and face-state estimate, and replace the face part of their mask construction. Some face rows now sample from just one of two pools of bits, depending on arity. We use only 18 fixed (pool, arity) pairs. A two-variable certificate retains the effect of the imbalance between the pools. Theorem 2 below separates this from just optimizing the arities with uniform slot sampling: at our trial price even the *actual expected mask sum* in that restricted family is exponentially large along a subsequence. This does not bound the price attainable by other arguments.

## 1. Reduction to a mask estimate

Put $b=3899/10000$, $q=2^{-b}$, $p=(\log_2 1339)/28$ and $c=1-q\,1339^{1/28}$. All entropies and logs in the mask analysis use natural logarithms. We use two results of [1, version 1]:

* Proposition 5 and Appendix B: at width $N=14U$, for all but finitely many qubit rays there is a vector polynomial of degree at most $N/2+115$ evaluating at zero to the desired tensor power (up to scaling). Near each of seven distinct nodes it is a sum of at most $24^5$ analytically weighted products on five registers of widths $2U,2U,2U,4U,4U$. Each register contains copies of one analytic spinor. At the node, $6U$ sites have Pauli rays, $8U$ have face rays (Bloch directions $(\pm1,\pm1,\pm1)/\sqrt3$). The spinors and register assignments can depend on the branch.
* Proposition 13: any $f$ face sites together cost at most $C_F 2^{pf}$ stabilizers, by local Clifford equivalence and the 1339-fold substitution for 28 extra physical sites. We use the exact price $p$, not a downward decimal rounding.

Here is the reduction, to specify exactly which mask estimate is needed. Use
$$
m=10^7\ell,\qquad U=9\,999\,890\ell,\qquad a=100\ell,\qquad \ell\ge2.
$$
The node coefficients of orders $0$ through $U+16$ suffice by Hermite interpolation: $7(U+17)>7U+115$. Also $m-a-U=10\ell\ge16$.

Write a spinor near a node as $v_i+\Delta_i(t)$ with $t$ local and $\Delta_i(0)=0$. A row at this site specifies a list of slots from $m$ Boolean variables $y_j$, with multiplicity. Replace $\Delta_i$ by $(1-\sum_{\rm slots}y_j)\Delta_i$. A row is fixed if its slot sum is exactly one. An empty row never fixes. In order $h$ the vector coefficient is a polynomial in the bits of degree at most $h$, since each displacement costs at least one order. After multilinearization a monomial of degree $j$ averages on layer $w$ to $\binom wj/\binom mj$. Thus the layer means for $w=a,\ldots,m$ determine the coefficient at the zero mask by ordinary interpolation. This holds simultaneously for every required order.

Let $f_P,f_F$ count fixed sites of each type. For a layout define
$$
Z_b=\sum_{|y|\ge a} q^{f_P(y)}(1-c)^{f_F(y)} .
$$
We prove $\mathbb E Z_b\le {\rm poly}(m)\exp(-10^{-11}m)$. For each width choose a layout no more costly than its mean and assign its rows to the corresponding site types on each branch separately.


To see why this suffices, write $\gamma=\gamma_{\rm sym}$, which exists by submultiplicativity. Suppose $\gamma\ge b$. For every $\epsilon>0$ there is a constant $C_\epsilon\ge1$ such that $r_s\le C_\epsilon\,2^{(\gamma+\epsilon)s}$ at every width, including zero with $r_0=1$. Group moving sites by register and multiplier. The number of groups is bounded by an absolute constant $K$ because arities are bounded, even though that bound is large. All orders in each group lie in the same symmetric space and share one list. Tensor these lists with the fixed Pauli states and the fixed face list. Tensor products of stabilizers are stabilizers. The cost per mask is at most
$$
 C_F C_\epsilon^K\,2^{(\gamma+\epsilon)N}q^{f_P}(1-c)^{f_F}.
$$
Products, scalar weights and coefficient extraction introduce no new basis elements in this span. Use $N+1$ distinct finite slopes outside the exceptional set. Vandermonde inversion recovers all unnormalized Dicke vectors on the union of their lists. Consequently
$$
 2^{\gamma N}\le r_N\le (N+1)\,7\cdot24^5 C_F C_\epsilon^K\,
 2^{(\gamma+\epsilon)N}{\rm poly}(m)e^{-10^{-11}m}.
$$
The first inequality follows from the infimum characterization in the question. Since $N<14m$, taking $\epsilon=10^{-13}$ and then $\ell\to\infty$ is a contradiction. This argument only needs the constructed subsequence; it avoids any effective threshold for starting a recursion.

## 2. The layout

Split the bits into $A$ of size $2m/5$ and $B$ of size $3m/5$. The Pauli rows follow [1, Appendix D.1] with a different omission count. All shuffles and choices in distinct steps are independent.

1. Use one singleton per $A$ bit except for a uniform subset of $660\ell$ omissions.
2. Uniformly permute ten labelled copies of each $A$ bit as one stream, and likewise for $B$ as a separate stream. Deal $4m$ ordered $AB$ pairs and $m$ ordered $BB$ pairs from these streams.
3. Shuffle three copies per $A$ bit and five per $B$ bit together into $3m/5$ rows of seven.

These use exactly $6U$ sites. The **face rows** sample each slot independently and uniformly with replacement from the named pool. Each entry below is (arity, row count divided by $\ell$).


| $A$ only | $B$ only | $A\cup B$ | $A\cup B$ (continued) |
|:---|:---|:---|:---|
| 7, 10085212 | 1, 1889154 | 60, 12445000 | 10400, 57793 |
| 21, 13917150 | 2, 815231 | 160, 4595424 | 23000, 27004 |
| 22, 3725132 | 5, 7539062 | 400, 1689947 | 51000, 11295 |
| | 20, 21463830 | 935, 676424 | 110000, 7220 |
| | 55, 629663 | 2100, 292989 | |
| | | 4700, 131580 | |

The remaining $10\ell$ face sites use empty rows. Write $\rho_{I,k}$ for each tabulated count divided by $10^7$, so the actual row count is $m\rho_{I,k}$.

For a fixed mask let $u,v$ be its marked fractions in $A,B$, and put
$$
 x=(2u+3v)/5,\qquad w=(2u+5v)/7,\qquad
 A_k(z)=kz(1-z)^{k-1}.
$$
Then $x$ is the total density, $w$ the seven-slot stream density. A face row fixes with probability $A_k(z_I)$, where $z_A=u,z_B=v,z_{A\cup B}=x$. Keeping $u,v$ distinct is crucial.

## 3. Upper bound for each profile

For arbitrary positive $V,W,T$ define
$$
\begin{aligned}
P&=(1-u)(1-v)+qVu(1-v)+qWv(1-u)+VWuv,\\
R&=(1-v)^2+2qWv(1-v)+W^2v^2,\\
h&=1+(T-1)w,\qquad S=h^7-7(1-q)Tw(1-w)^6.
\end{aligned}
$$
Let $H(t)=-t\ln t-(1-t)\ln(1-t)$ with the usual continuous endpoints. Set
$$
\begin{aligned}
F(u,v)={}&(2H(u)+3H(v))/5+4\ln P+\ln R+(3/5)\ln S\\
 &-4u\ln V-6v\ln W-(21/5)w\ln T\\
 &+u\big[(2/5)\ln q+(660/10^7)(1/q-1)\big]\\
 &+\sum_{I,k}\rho_{I,k}\ln(1-c A_k(z_I)).
\end{aligned}
$$

The contribution at this profile to $\mathbb E Z_b$ is at most
$$
 (4m+1)(6m+1)(21m/5+1)e^{mF(u,v)}.
$$
Indeed the entropy term bounds the log number of masks divided by $m$. For each stream of length $n$ and density $s$ the marks after shuffling are uniform given count $ns$. Give unmarked slots weight $1-s$ and marked slots weight $sL$, for $L=V,W,T$ respectively. The total weight of the desired count is at least $L^{ns}/(n+1)$ since $ns$ is a binomial mode at parameter $s$. In the numerator insert one factor $q$ per hit and drop the count conditions. This gives the row polynomials $P,R,S$ and the three linear corrections. This proof includes constant streams.

For the singletons start with $q^{2mu/5}$. The omission multiplier is the product over a sample without replacement from values $1/q$ on marked bits and $1$ elsewhere. Its expectation is at most $(1+u(1/q-1))^{660\ell}$ by the elementary symmetric mean inequality (pairwise averaging preserves the sum and can only increase the elementary symmetric sum). Use $\ln(1+t)\le t$. The last line of $F$ is exact by independence of the face rows.


## 4. Certificate over the closed square

**Finite lemma.** On $[0,1]^2$ wherever $x\ge 10^{-5}$ one can choose the three positive parameters so that $F<-10^{-11}$. The parameters are for the bound only; they do not modify the sampling law.

Here are the full enclosure rules used in `check.py`. Bisect both axes. On each retained square choose positive dyadic $V,W,T$ at the center and keep them constant on that square. The choice heuristic approximates tilted marginal matching by ten fixed-point iterations, but only positivity is required. Write $u,v,w,z_I$ now for the center values and $r$ for the half-side. Every convex combination of the two coordinates varies by at most $r$. Define
$$
 D=1-q(V+W)+VW,\quad E=1-2qW+W^2,\quad [t]_+=\max(0,t),
$$
$$
\begin{aligned}
J={}&42(T-1)^2(h+|T-1|r)^5\\
 &+42(1-q)T(1-w+r)^4[2-7(w-r)]_+,\\
B_k(z)={}&ck(k-1)(1-z+r)^{k-3}[2-k(z-r)]_+\quad(k\ge2),\quad B_1=0.
\end{aligned}
$$
The following is an upper bound on the whole square, all unshifted functions evaluated at its center:
$$
\begin{aligned}
F+r(|F_u|+|F_v|)+r^2\left(
 \frac{4|D|}{P}+\frac{|E|}{R}+\frac{3J}{10S}
 +\sum_{I,k}\frac{\rho_{I,k} B_k(z_I)}{2(1-cA_k(z_I))}
 \right).
\end{aligned}
$$
Indeed, use tangents for the concave entropies (also valid at the endpoints) and $\ln f'\le \ln f+(f'-f)/f$ for positive values at a displaced point and the center. The exact remainders for $P,R$ are $D\,\Delta u\,\Delta v$ and $E(\Delta v)^2$. For $S$ the second derivative in $w$ is
$$
42(T-1)^2 h^5+42(1-q)T(1-w)^4(2-7w),
$$
bounded above by $J$ throughout. Similarly $(1-c A_k)''=ck(k-1)(1-z)^{k-3}(2-kz)$ for $k\ge2$, bounded above by $B_k$. For $k=2$ cancel the apparent pole to get exactly $2c$; for $k=1$ the row polynomial is affine. These calculations justify a one-sided Taylor bound without second derivatives of entropy at the boundary.

Starting from the unit square, discard only squares with maximum $x<10^{-5}$, strictly. Stop on a square if the upper enclosure is strictly below $-10^{-11}$, otherwise subdivide or fail at the depth cap. With 96-bit Arb arithmetic, 5,162 squares pass, 56 are discarded and the maximum depth is 25. The integral dyadic areas sum to one. All tests use the exact rational exponent and the positive 28th root, enclosed outwards. Floating point is used only to select trial dyadics. This proves the finite lemma. There are at most $(m+1)^2$ profiles, so Section 3 gives the claimed exponential saving, proving Theorem 1.


## 5. Why changing the face sampling matters

**Theorem 2 (restricted obstruction).** Keep the same pair and seven-slot random shuffles and at most one singleton per $A$ bit, none on $B$. Allow at most $8m$ face rows. Fix their arities arbitrarily, with all face slots sampled independently, uniformly from the full set of $m$ bits, independently of the Pauli shuffles. Random choices of arities made independently of these shuffles and slot draws are also allowed. Include at least all masks with $x>1/4000$. At the prices of Section 1, for all sufficiently large $m$ divisible by a fixed integer,
$$
 \mathbb E Z_b \ \ge\ e^{10^{-5} m}/{\rm poly}(m).
$$
In particular this covers the uniform-slot layout of [1, Appendix D.1] including its random capped tail, on its compatible widths. The most favorable case for lowering this sum uses all $A$ singletons. We analyze that case. This statement concerns a particular expected cost, not every layout drawn from the distribution, a different Pauli construction, a better face price, or the minimum stabilizer span.

**Proof.** Use 13 rational profiles in `profiles.csv`. Divide all entries including weights by $10^{30}$. Each row gives a positive weight $\alpha$, probability vectors $P_*,R_*$ on ordered outcomes $00,01,10,11$ of the two pair types, and a probability vector $D_*$ on counts $0,\ldots,7$. These are frequencies of shuffle outcomes, not trial polynomials. With subscripts for the cells define
$$
 u=P_{10}+P_{11},\qquad
 6v=4(P_{01}+P_{11})+R_{01}+R_{10}+2R_{11}.
$$
The checker verifies $\sum_j jD_j=2u+5v=7w$ and $x=(2u+3v)/5>1/4000$. Choose $m$ along multiples of common denominators, so all mask and row counts are integral. For instance multiples of $35\cdot10^{30}$ suffice, using the divisibility test for $v$.


For each mask with this profile the probability of the designated pair frequencies equals
$$
\frac{\binom{4m}{4m P_*}\binom{m}{mR_*}}
     {\binom{4m}{4mu}\binom{6m}{6mv}}.
$$
Numerators here and below with vector arguments are multinomial coefficients. The denominator counts all marked-slot patterns of the two streams, equally likely even when bit labels repeat, and the numerator arranges the prescribed ordered outcomes. For the independent seven-slot shuffle the probability is
$$
 \frac{\binom{3m/5}{(3m/5)D_*}
 \prod_{j=0}^7\binom7j^{(3m/5)D_j}}
 {\binom{21m/5}{(21m/5)w}}.
$$
Let $\mathcal H$ denote natural-log entropy of a vector. By the factorial formula (or Stirling's estimate), multiplying these probabilities by the number of masks and their Pauli discount gives $\exp(mL+O(\ln m))$, where
$$
\begin{aligned}
L={}&(2H(u)+3H(v))/5+4\mathcal H(P_*)+\mathcal H(R_*)-4H(u)-6H(v)\\
 &+\tfrac35\left(\mathcal H(D_*)+\sum_{j=0}^7 D_j\ln\binom7j-7H(w)\right)\\
 &+\ln q\left(2u/5+4(P_{01}+P_{10})+R_{01}+R_{10}+3D_1/5\right).
\end{aligned}
$$
Each fixed choice of face arities $k_s$ adds $m^{-1}\sum_s\ln(1-cA_{k_s}(x))$ to the rate at this profile. Pad to $8m$ rows with $A_0=0$. This factor is exact even when slots can repeat.

With $i$ indexing profiles, `barrier.py` verifies
$$
 \sum_i\alpha_i<10,\qquad
 \sum_i \alpha_i [L_i+8\ln(1-cA_k(x_i))]>10^{-4}
 \quad (k=0,1,\ldots,4000).
$$
The minimum weighted value is enclosed near $0.00015498956414118$. For $k\ge4000$, $A_{k+1}/A_k=(1+1/k)(1-x_i)<1$ on every listed profile. The inequality thus holds for **all** nonnegative integer arities. Average it over the $8m$ padded rows. Some profile then has rate exceeding $10^{-5}$, and its contribution alone suffices. The polynomial factors are uniform because the list of types is finite. Conditioning on arities and averaging proves the random version as well. This proves Theorem 2.

## 6. Scope and reproduction

The finite certificates use Python 3 and python-flint. Run `submission/check.py` for the bound in Section 4 and `submission/barrier.py` for the rational witness in Section 5. Only the former is required for Theorem 1. Further checks and limitations are described in the README. The proof is asymptotic and the constants are large; it is not a practical small-width list generator.

**References**

1. Z. Tang, C. Zhu, G. Bai and X. Wang, [Recursive Stabilizer Decompositions for Faster Classical Simulation of Quantum Circuits](https://arxiv.org/abs/2612.26983v1), version 1, 16 December 2026. In particular Section 3, Propositions 5 and 13 and Appendices B–E.
2. Q. Qian, [Physics Commons problem proposal #2000](https://github.com/OpenRSI-Foundation/physics-commons/issues/2000), definitions and submultiplicativity.

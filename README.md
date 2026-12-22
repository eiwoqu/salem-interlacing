# A Salem polynomial with no monic trace interlacer after any cyclotomic supplement

**Xuchen Zhang** · 22 December 2026 · Computer-assisted research note

Xuchen Zhang directed the project and coordinated the release. AI systems led the mathematical investigation, implementation, verification and drafting. This note has not been peer reviewed. No priority claim is made.

## Result

Consider the known Salem polynomial

$$
P(z)=z^{44}-z^{43}-z^{37}-z^{33}+z^{25}+z^{22}+z^{19}-z^{11}-z^7-z+1
     =z^{22}F(z+z^{-1}).
$$

Write $u$ for its root above one and $A=u+u^{-1}$. For each positive integer $j$, let $\Psi_j$ be the minimal polynomial of $\zeta+\zeta^{-1}$ for a primitive $j$-th root of unity $\zeta$. In particular $\Psi_1=X-2$ and $\Psi_2=X+2$. Given any finite set $I$ of positive integers, put $Q=F\prod_{j\in I}\Psi_j$. An integer polynomial of degree $\deg Q-1$ interlaces strictly if it has a root in every open gap between consecutive roots of $Q$.

**Theorem.** There is no positive Borel probability measure $\nu$ supported on $[-2,2]\cup\{A\}$ with $\nu(\{A\})>0$ and $\int X^j\,d\nu\in\mathbb Z$ for every integer $j\ge 0$. Consequently **no** such $Q$ has a monic strict integer interlacer. The minimum positive leading coefficient over all these supplements is **two**, attained for $I=\varnothing$.

This gives a negative answer to the existence question in [Chen, §9.5](https://hexagonmath.org/pdf/2612.04248v1#page=22), with the [definitions on p. 2](https://hexagonmath.org/pdf/2612.04248v1#page=2). Here $u>1.285>20/17$, outside the interval of Chen's small-spectrum classification. The strong Lehmer problem remains unresolved.

## Relation to previous work

The polynomial is [Boyd's no. 31](https://www.cecm.sfu.ca/organics/papers/boyd/paper/html/Salem.html) and [Mossinghoff's no. 32](https://github.com/mossinghoff/Mahler-Measure-Database/blob/27df0451b18cf711c9ff2a5dacbc46eec33a15a4/SalemList.txt#L108). [Boyd (1978), §5, p. 1255](https://doi.org/10.1090/S0025-5718-1978-0491587-8) already identified its absence from his exponent-two construction. [McKee and Smyth, Theorem 7.3](https://arxiv.org/pdf/1008.0731#page=16) obtain every Salem number through an interlacing quotient in a different equation. Their denominator need not be the prescribed trace product here.

The closest comparison is [T. A. Salem, *Salem's construction with exponent one*, v4](https://doi.org/10.5281/zenodo.25525497). In Corollary 19 the correspondence with exponents at least two has extra requirements including finite support, exclusion of the atom at $2$ and $\int(2-X)^{-1}\,d\nu\le 1/2$. Example 22 illustrates that dropping the inequality matters. The final paragraphs of §9 single out this degree-44 number among three cases unresolved by searches including every cyclotomic polynomial of degree at most six. The argument below removes the supplement bound for this one number. It uses neither completeness of a list of Salem numbers nor a converse from general measures to Pisot inputs.

## Proof

### 1. The algebraic data and the interlacing reduction

[verify.py](verify.py) recovers $F$ by subtracting the terms $z^{22}(z+z^{-1})^j$ with their required coefficients in descending order. It checks irreducibility modulo $127$ by testing $X^{127^{22}}=X\bmod F$ and coprimality with $X^{127^r}-X$ for $r=1,2,11$. Indeed the first test permits only simple factors of degrees dividing $22$, and the others exclude every proper divisor.

There are sign changes of $F$ in the disjoint open intervals $((j-1)/16,j/16)$ for

$$
j\in\{-31,-30,-29,-28,-25,-22,-18,-15,-8,-5,-1,2,8,15,17,21,25,27,29,30,32\}
$$

and in $(2063288689,2063288690)/10^9$. This exhausts the degree. Under an interior real embedding of $\mathbb Q(A)$ the discriminant $A^2-4$ is negative, so $z^2-Az+1$ is irreducible over that field. Thus $P$ is irreducible and $u$ is Salem. Exact signs at the two dyadic endpoints give

$$
1.285<W/2^{89}<u<(W+1)/2^{89}<1.286,\qquad W=795499761197667005241578191 .
$$

For the upper bound, take the following polynomial $G$ by coefficients in **ascending** degree.

```text
0 7 19 -276 -609 1606 2964 -4399 -6168 6812 6894 -6392
-4526 3747 1798 -1376 -425 307 55 -38 -3 2
```

Bisect the sign brackets of $F$ until $G$ has sign $(-1)^{21-i}$ at both ends of bracket $i$, numbered from zero. The script checks this with rational arithmetic. Between successive brackets $G$ must therefore have a zero, accounting for all 21 roots.

All roots of $Q$ are simple since each cyclotomic trace determines its pair of inverse roots and hence their order. For a monic strict interlacer $h$, the residues $h(r)/Q'(r)$ at these roots are positive by alternation. Their sum is one by the leading terms of $h/Q$. The expansion at infinity has integer coefficients by monic division, and the coefficient of $X^{-j-1}$ is the $j$-th moment of these residues. This produces a measure as in the theorem, including positive mass at $A$. We now rule it out.

### 2. Short initial moments

Suppose that such a measure exists. Write $s_j=\int X^j\,d\nu$, $a=\nu(\{A\})$ and $c_j=\int C_j\,d\nu$ with $C_0=2$, $C_1=X$, $C_{j+1}=XC_j-C_{j-1}$. These are integers and $C_j(z+z^{-1})=z^j+z^{-j}$.

**Prefix calculation.** [prefix.cpp](prefix.cpp) proves that $c_{164}\le319553$ and that the first 57 terms starting at $c_1$ have one of three forms.

* All vanish.
* Only $c_f=\sigma$ is nonzero, with $\sigma=\pm1$.
* At the multiples of $f$ the values are $c_{hf}=\sigma^h$, with all other entries zero.

Here is the enumeration and its justification. Set $D=10^9$ and

$$
(y_0,y_1,y_2,y_3)=(-2D-1,2D+1,2063288689,2063288690)/D.
$$

Use the six weights $1,L,U,LU,J,LJ$ where $L=X-y_0$, $U=y_3-X$, $J=(X-y_1)(X-y_2)$. All are strictly positive on the allowed support, including its endpoints. With $\ell(p)=\int p\,d\nu$, the matrices $H_m(g)=(\ell(g X^{i+j}))_{0\le i,j<m}$ are positive definite whenever there are at least $m$ support points, by integrating a square. Starting with $s_0=1$, at step $j$ require $\det H_m(g)>0$ for each weight with $j=2m-2+\deg g$, $m\ge1$. Only the last diagonal entry involves $s_j$. The code intersects the strict affine inequalities and tries **every integer** in the resulting interval, using floor division.

There is one exception to check before imposing strict positivity. With exactly $m\le82$ support points, $H_{m+1}(1)$ is first singular at step $2m$. Put $\Delta_n=\det H_n(1)$, $\Delta_0=1$, and let $p_n=\Delta_n q_n$ for the monic orthogonal polynomial $q_n$ of degree $n$. Then $p_n$ has integral coefficients by the bordered moment determinant, and $\ell(X^n p_n)=\Delta_{n+1}$. At each even step test whether the unique value making this last expression zero is integral. If so, a terminating measure would have $\ell(q_n^2)=0$, hence $F\mid p_n$ since $q_n(A)=0$. The code checks this divisibility directly before branching. All earlier matrices for such a measure have sizes at most $m$. With more than 82 support points, even infinitely many, strict positivity suffices throughout this search of necessary conditions.

**Implementation of the determinants.** Write $d=\Delta_n$, $b=\Delta_{n+1}$ and $T=d\ell(X^{n+1}p_n)+[X^{n-1}]p_n\,b$. The usual three-term recurrence gives

$$
d^2p_{n+1}=(dbX-T)p_n-b^2p_{n-1}
$$

with $p_0=1$, $p_{-1}=0$ and the missing coefficient zero. Indeed the monic recurrence has middle coefficient $T/(db)$ by orthogonality and last coefficient $\beta_n=b\Delta_{n-1}/d^2$ for $n>0$ by the ratio of squared norms.

For $g=\prod_{i=1}^k(X-x_i)$ with ordered distinct roots,

$$
\det H_m(g)=(-1)^{mk}\Delta_m
\frac{\det(q_{m+j-1}(x_i))_{i,j=1}^k}{\prod_{i<j}(x_j-x_i)}.
$$

To see this, apply the functionals $\ell(X^i\cdot)$ for $0\le i<m$ followed by evaluation at the $k$ points to the monomial basis through degree $m+k-1$. Compute the determinant in the monic orthogonal basis, then in the basis $1,\ldots,X^{k-1},g,\ldots,X^{m-1}g$. Both changes have determinant one. The simplified formulas below extend by continuity if a later orthogonal polynomial is undefined, since only already positive determinants remain in the denominators.

At step $2n$ the two-point determinant at $x<y$ becomes

$$
(y-x)q_n(x)q_n(y)+\beta_n(q_{n-1}(x)q_n(y)-q_n(x)q_{n-1}(y)).
$$

Use sign $(-1)^n$ for $(y_0,y_3)$ and $+1$ for $(y_1,y_2)$. At step $2n+1$ require $(-1)^{n+1}p_{n+1}(y_0)>0$ and $p_{n+1}(y_3)>0$. For $n>0$, also require sign $(-1)^n$ for the three-column determinant evaluated at $y_0,y_1,y_2$ with columns $q_n,q_{n+1},Xq_{n+1}$. The recurrence justifies replacing the last column $q_{n+2}$ this way. The slope in the second column is proportional to the first, so its minors with the first are constant in the unknown moment. This explains the linear test in `odd`. The program stores $D^np_n(y_i)$ and clears positive denominators.

There are 4,949,776 nodes, 70,566 integral singular candidates and zero divisible kernels. Of 70,913 leaves the three forms above account for 56,272, 12,812 and 1,829 in that order, counting overlaps only once. The program evaluates $C_n$ using the coefficient $(-1)^j n\binom{n-j}{j}/(n-j)$ at $X^{n-2j}$ for $n>0$, which follows by induction. The largest $c_{164}$ is 319553. Since $|C_n|\le2$ on $[-2,2]$,

$$
a u^{164}\le c_{164}+2\le319555<5\cdot10^{-13}u^{164}.
$$

Thus $0<a<5\cdot10^{-13}$. The next calculation works uniformly down to arbitrarily small positive $a$.

### 3. A shift that detects any positive exterior mass

Add the two pushforwards of the restriction to $[-2,2]$ under $X\mapsto(X\pm i\sqrt{4-X^2})/2$. The resulting circle measure $\mu$ has mass $2-2a$, counting both images even at an endpoint. Its Fourier moments $m_i=\int z^i\,d\mu$ are real, with $m_{-i}=m_i$. Thus $c_i=m_i+a(u^i+u^{-i})$.

Choose the least $k\ge0$ with $b=au^k\ge1/100$. Then $k>0$, $b<u/100<1286/100000$ and $\delta=a^2/b<a/2$. Define

$$
e_j=c_{k+j}=m_{k+j}+bu^j+\delta u^{-j}\in\mathbb Z,\qquad 0\le j\le102.
$$

In particular $|e_j-bu^j|<2$. This step eliminates any need to bound $k$.

Take $t=0,1$, $s=\pm1$, $0\le i,l\le n$ and $2n+t\le102$. The matrix with entries $m_{i-l}+s m_{k+t+i+l}$ is positive semidefinite by integrating $|p|^2+s\operatorname{Re}(z^{k+t}p^2)$ for real-coefficient polynomials $p$ of degree at most $n$. Put

$$
K_{il}=c_{|i-l|},\quad E_{il}=e_{i+l+t},\quad w_i=u^i,\quad v_i=u^{-i}.
$$

Let $D$ now denote the lower bidiagonal matrix with diagonal 1 and subdiagonal $-u$. Then $Dw=\mathbf e_0$ and $h=Dv$ satisfies $h_0=1$, $h_i=(1-u^2)u^{-i}$ for $i>0$, so $\|h_{>0}\|^2\le u^2-1<1$. Set

$$
B=D(K+s(E-bu^tww^\top))D^\top .
$$

Subtracting the congruence by $D$ of the positive semidefinite matrix above gives exactly

$$
a(\mathbf e_0 h^\top+h\mathbf e_0^\top)+s\delta u^{-t}hh^\top .
$$

On $(x_0,y)$ its quadratic form is at least $a(x_0^2-\|y\|^2)-2\delta(x_0^2+\|y\|^2)$ by Cauchy–Schwarz. Hence $B+\operatorname{diag}(0,2aI_n)$ is **positive definite**, and $b$ occurs only in its top left entry.

### 4. Exhausting the shifted windows

[shift.cpp](shift.cpp) works with scaled integers. Let $S=2^{57}$, $V=\lfloor Su\rfloor=185216721426152392$, $q=Sb$, and let $\operatorname{tr}$ truncate towards zero. The program calls $S,W$ by the names `R,H`. Define

$$
\begin{aligned}
M(x)&=\operatorname{tr}(Vx/S),\\
d_j&=Se_j-\operatorname{tr}(We_{j-1}/2^{32}) &&(j\ge1),\\
b_j&=d_j-M(d_{j-1}) &&(j\ge2),\\
T_r&=(S+M(V))c_r-V(c_{|r-1|}+c_{r+1}).
\end{aligned}
$$

**Integer choices.** We have $|e_j|<2+(1286/100000)u^{102}<2^{36}$ and $e_0\in\{-1,0,1,2\}$. Since $|e_j-u e_{j-1}|<2(1+u)$ and $|d_j-S(e_j-u e_{j-1})|<1+2^{36}/2^{32}=17$, necessarily $|d_j|<5S$ and $|b_j|<12S$. The routine `grow` tries all integers satisfying the first of these strict bounds and $|e_j|<2^{36}$, using exact floor and ceiling at the endpoints.

**Rounding the input.** The symmetric matrix below must be positive definite, with $i,l>0$ for the last two lines.

$$
\begin{aligned}
A_{00}&=S(2+s e_t)+1-s q u^t,\\
A_{i0}&=Sc_i-Vc_{i-1}+s d_{i+t},\\
A_{il}&=T_{|i-l|}+s b_{i+l+t}+2^{21}[i=l].
\end{aligned}
$$

Compare with $SB$ before adding the diagonal allowances $1,2^{21}$. The corner is exact. For the other entries the error in $M(V)$ relative to $Su^2$ is less than $1+2u<4$, hence the error in $T_r$ is less than 12. The second difference $b_j$ has error below $17+1+5+17u<45$ using $|d_{j-1}|<5S$. The first column has error below $2+17$. Thus every entry error is below 64. The lower block has error norm at most $64n$ and the coupling error column $r$ has squared norm at most $64^2 n$. Use $2|x_0r^\top y|\le x_0^2+\|r\|^2\|y\|^2$ and

$$
2aS+51(64+64^2)<2^{21}
$$

to absorb all errors and the correction from §3.

**Rounding elimination.** Eliminate indices $1,\ldots,n$ in that order, retaining index zero. For a pivot $p=A_{hh}>0$ update the remaining entries by

$$
A_{il}\gets A_{il}-\operatorname{tr}(A_{ih}A_{lh}/p)+[i=l]\,(1+127[i>0]).
$$

Each truncation error relative to the Schur complement has magnitude below one, and the corner truncation error is nonnegative. The same quadratic-form estimate works since $128>51+51$. Inductively each pivot and the final corner must be positive.

The remaining scalar inequalities are $C_{s,t}-squ^t>0$ with integral $C_{s,t}$. Thus for $x=-C_{-,0}, y=C_{+,0}, p=-C_{-,1}, r=C_{+,1}$ we need $x<q<y$ and $p<qu<r$. The routine `consistent` checks the following necessary conditions from $S/100\le q<1286S/100000$ and $V<Su<V+1$, using the first line alone until the second parity appears.

$$
\begin{aligned}
x&<y,&100000x&<1286S,&100y&>S,\\
p&<r,&100000p&<1286(V+1),&100r&>V,\\
xV&<rS,&pS&<y(V+1).
\end{aligned}
$$

The strict test $100y>S$ follows from $y>q$ even when $q=S/100$.

**Traversal and bounds.** The 57-term possibilities in §2 form $1+2\cdot57+2\cdot28=171$ distinct templates. Their prefixes through length 51 form a tree of 4,004 vertices including the empty prefix. At step $j=2n+t$ the two signs for parity $t$ acquire a new row and column with index $n$. Choose $c_n$ from the tree when first needed at $j=2n>0$. No higher index is used, since the lower block only uses $T_r$ with $r\le n-1$. For each parity and sign the previous eliminations are unchanged on the old principal block. The new $e_j$ enters only the last diagonal, so earlier updates of the new row are shared by the candidates. Deeper calls write only higher rows of the same parity. This visits every possible window, even allowing extra choices if shifted and initial moments overlap.

For clarity, the early exits in `row` and `eval` use these bounds.

* Lower diagonal entries start below $8S+12S+2^{21}$ and increase by at most $51\cdot128$ during all eliminations. The actual corner is below $5S$ throughout since $|e_0|,|e_1|\le2$ for a true solution. Positive definiteness bounds every off-diagonal entry in magnitude by $24S$.
* A provisional diagonal still missing $s b_j$ cannot become positive if it is at most $-12S-51\cdot128$. A corner integer part at most $-S$ cannot be rescued by $-squ^t$.
* Signed 64-bit integers hold magnitudes below $64S$. The routine `fit` checks narrowed updates. Products are taken in signed 128-bit arithmetic, with $W|e_j|<2^{126}$ and products of elimination entries below $(24S)^2<2^{124}$. Each division uses a positive pivot. The replay enables undefined-behavior checks.

The search fails with a nonzero exit on either a surviving length-103 window or a two-million-node cutoff. It finishes after 1,131,014 shared nodes. The counts at lengths 98 through 103 are $47,14,8,4,2,0$. Every proposed measure would yield a window of length 103, a contradiction. This proves the theorem.

## Reproducing the calculation

Use Python 3.9 or later with the standard library, a C++17 compiler supporting signed 128-bit integers and the undefined-behavior sanitizer, and the GMP development files including the C++ interface. Run from the repository root.

```sh
python3 -I -B -S verify.py
```

If GMP is outside the default compiler search path, set `GMP_PREFIX` to the directory containing `include` and `lib`. For example, on macOS with Homebrew GMP installed,

```sh
GMP_PREFIX="$(brew --prefix gmp)" CXX=clang++ python3 -I -B -S verify.py
```

The driver compiles in a temporary directory, reconstructs all inputs locally and runs both trees. No network, external data files or saved search logs are needed. Expect these lines before the final success message.

```text
prefix nodes 4949776, integral boundaries 70566, divisible by F 0
leaves 70913, forms 56272 12812 1829, maximum 319553
shift trie 4004, nodes 1131014, depths 98..103: 47 14 8 4 2 0
```

The numerical conclusions depend on these exhaustive computations and the correctness of the implementations. This is a computer-assisted proof without formal proof-assistant verification.

[Licensing](LICENSE.md) · Original text CC BY 4.0 · Original code MIT

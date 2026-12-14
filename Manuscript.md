# A cubic sky residue for Yang–Mills and the fifth-order Bach obstruction

**Abstract.** A null direction evaluates the Yang–Mills equation as a linear form and the Bach tensor as a quadratic form. Their formal orders differ. We compute the cubic bundle obstruction by a four-chart calculation on the sky of a point. A normalized double residue recovers the entire covariant current, with a factor of twelve fixed by the incidence coordinates. We identify the same current by contracting a first-order gauge complex and evaluate it on a noncommuting solution. For gravity we combine the fifth-order Poisson extension theorem with a fourth-derivative curvature calculation. Three metrics with both Weyl spinors separate Einstein representatives, Bach-flat representatives and obstructed conformal structures. An explicit counterexample rules out a third-order gravitational criterion in this hierarchy.

## 1. Two extension problems

Work on a sufficiently small complex analytic four-dimensional domain, with holomorphic complexifications of the real examples below. Shrink the domain so the null-geodesic quotient is regular, the correspondence fibres along rays are contractible and the spacetime base is Stein. A sky is the quadric $Q=\mathbb P^1\times\mathbb P^1$ of null directions at one point. Put $L=\mathcal O_Q(1,1)$. We use order $j$ for reduction modulo the $(j+1)$st power of the defining ideal.

For flat spacetime, the incidence hypersurface $\mathbb A$ lies in the product of projective twistor space with its dual. A connection determines a bundle on $\mathbb A$ by taking solutions of $n^aD_a s=0$ along each null line. It is trivial on every sky. Witten [1] and Isenberg, Yasskin and Green [2] relate the full Yang–Mills equations to third-order bundle extension. The finite calculation below fixes the identification of its obstruction space, including sign and normalization.

For curved spacetime the space of rays itself varies. LeBrun [3] relates its geometry to the conformal structure. Baston and Mason [4] treated perturbations through second order in the metric. The curved result used here is LeBrun’s Poisson thickening theorem [5]. Extension through order four is automatic in that setting. The Bach test enters at order five. Perturbation order, derivative order and ideal power are separate indices.

**Theorem 1.** In the flat local correspondence above, use the lift through order two and the square orientation specified below. Write $z_x$ for the sky restriction of the third-order obstruction divided by the local generator $t^3$. In the coordinates of Section 2 one has

$$
\begin{aligned}
-12\,\mathrm{Res}_{U,V}\big[(U-u)(V-v)z_x(U,V)\big]
 &=n^b D^aF_{ab}(x)\\
 &=n^b\mathrm{MC}(A)_b(x).
\end{aligned}
$$

Here the residue extracts the coefficient of $U^{-1}V^{-1}$, and $\mathrm{MC}$ is computed by the explicit contraction in Section 4. Vanishing for every point and direction is equivalent to third-order extension. The equality is between transformed classes and evaluated currents. A raw cochain depends on trivializations.

## 2. Incidence coordinates and the lower lifts

Use coordinates $x=(a,b,c,d)$, metric $2(da\,dd-db\,dc)$ and $n=(1,u,v,uv)$, a rank-one spinor product. Two pairs of fibre coordinates and the incidence equation are

$$
\begin{aligned}
 Z=b-ua,\quad Y=d-uc,\qquad W=c-va,\quad H=d-vb,\\
 t=Y-vZ-H+uW=0 .
\end{aligned}
$$

Thus $t$ represents the pairing of twistor and dual twistor in these frames. The ambient bundle over $Q$ near the zero sky is $E=\mathcal O(1,0)^2\oplus\mathcal O(0,1)^2$. Its incidence subbundle $K$ has two descriptions,

$$
0\to K\to E\xrightarrow{t}L\to0,\qquad
0\to L^{-1}\xrightarrow{n}\mathcal O^4\to K\to0 .
$$

For transition matrices $g_{ij}$ lift each entry in powers of $t$. After solving through order $j-1$, the coefficient of $t^j$ in the oriented product around a face minus the identity represents a class in $H^2(\mathbb A,\mathrm{End}\,\mathcal E\otimes L^{-j})$, where $\mathcal E$ is the ray bundle. A change of lifts adds the twisted coboundary of its order-$j$ coefficients. The square-zero ideal makes this an additive problem at each step.

**Why the sky detects the class.** Pull back to the correspondence space and resolve ray-constant sections by the two-term relative complex with differential $n^aD_a$ in the adjoint representation. On a sky the terms have twists $L^{-j}$ and $L^{1-j}$, tensored with the endomorphisms at the point. Exactness along rays follows by the holomorphic ordinary differential equation. Fibrewise cohomology and the Stein hypothesis compute the hypercohomology. For $j=1$ the first term is acyclic and the second contributes only degree zero. Thus the first lift exists and its choices form a torsor for endomorphism fields. For $j=2,3$ both terms have zero first cohomology and zero sections. Degree two therefore injects into the family of sky $H^2$ groups, and degree one vanishes. For $j=2$ the target term is acyclic, so every sky scalar occurs.

**Fixing the first lift.** A first-order change at a point is represented to leading degree by $t$ times a linear incidence cochain. Its coefficient class belongs to $H^1(L^{-1}K^*)$. Indeed the dual of the second sequence tensored by $L^{-1}$ identifies this group with constants via the connecting map, exactly the local primitive of the relative equation. The change of second obstruction is the connecting map of

$$
0\to L^{-2}\to L^{-1}E^*\to L^{-1}K^*\to0.
$$

It is an isomorphism since the middle term is acyclic. To see why only this jet enters, center the sky at the point, use a gauge with $A(x)=0$, and choose lifted sky frames. The change has no constant coefficient after division by $t$ since $H^1(L^{-1})=0$. Its square has total fibre degree at least four. Terms of degree above two cannot contribute to the restricted second obstruction. Hence the pointwise isomorphism fixes the unique first-lift class with zero second obstruction. The lift through order two is then unique up to equivalence. The family of inverse maps is holomorphic by translation of the centered calculation.

## 3. Computing the cubic residue

**Reduction to linear algebra.** Center the point at zero. Ray transport in the chosen gauge starts in fibre degree two. Any degree-one term in a lifted cochain which restricts to zero on incidence is a multiple of $t$ with coefficients in $L^{-1}$ and can be removed by a frame change. Products of positive-degree terms now start in degree four. Consequently the degree-three obstruction uses only the homogeneous quadratic part of the potential in that gauge. At the center $D^aF_{ab}$ also reduces to its linear expression in that quadratic jet. Conjugation transports the answer back to arbitrary gauges.

Put $T_2=\mathrm{Sym}^3E^*/(t^3L^{-3})$, using $t$ to denote multiplication by the incidence form. The kernel of $T_2\to\mathrm{Sym}^3K^*$ is the quotient of $L^{-1}\mathrm{Sym}^2 E^*$ by $t^2L^{-3}$. It is acyclic. In fact the two source bundles have cohomology only in degree two and multiplication by $t^2$ identifies the two four-dimensional groups. The mixed coefficients of $2(Y-vZ)(uW-H)$ select the four Laurent modes independently. Thus the cubic class on incidence has a unique lift in $H^1(T_2)$.

The sequence with kernel $L^{-3}$ and middle term $\mathrm{Sym}^3E^*$ now gives an exact row

$$
0\to\mathbb C^{16}\to H^1(T_2)
 \xrightarrow{\partial} H^2(L^{-3})\to0 .
$$

The first space comes from the pure cubics in each pair of fibre coordinates. The last has basis $U^{-i}V^{-j}$ for $i,j=1,2$. Meanwhile the dual incidence sequence gives

$$
0\to\mathrm{Sym}^3K^*\to\mathrm{Sym}^3(\mathbb C^4)^*\otimes\mathcal O
 \xrightarrow{n\cdot\partial_x} L\otimes\mathrm{Sym}^2(\mathbb C^4)^*\to0 .
$$

Thus the middle cohomology in the row is quadratic potentials modulo gradients of cubics. A primitive $p$ with $n\cdot\partial_x p=n\cdot A$ gives a parallel frame $1-p$ through the linearized term. We orient a transition by the inverse target frame times the source frame, giving target primitive minus source primitive.

**Explicit inversion of the row.** On the product of the two standard two-chart covers take horizontal differences $h_0,h_1$ and vertical differences $v_0,v_1$. Set $\delta e=h_0+v_1-h_1-v_0$. For each Laurent mode split $t^3U^{-i}V^{-j}$ monomial by monomial. A term of exponents $(p,q)$ and fibre bidegree $(k,l)$ goes to the first admissible signed edge in the list

$$
 h_0:\ q\ge0,\quad v_1:\ p\le-k,\quad
 -h_1:\ q\le-l,\quad -v_0:\ p\ge0.
$$

There is always an admissible edge since $k+l=3$. Substitute incidence, so $\delta e=0$. Let $p_{00}$ be minus the part of $h_0$ with positive $U$ exponent minus the part of $v_0$ with zero $U$ and positive $V$ exponent. Add $h_0,v_0,h_0+v_1$ respectively to obtain $p_{10},p_{01},p_{11}$. All four primitives have the required chart supports. Differentiation by $n\cdot\partial_x$ gives the same $(1,1)$ polynomial on every chart. Read off the four components of $A$ and apply $\partial^a(\partial_aA_b-\partial_b A_a)$.

In row order $(11,12,21,22)$ and column order $(a,b,c,d)$ the resulting currents are

$$
\begin{pmatrix}
0&0&0&-12\\0&12&0&0\\0&0&12&0\\-12&0&0&0
\end{pmatrix}.
$$

The ambient kernel uses $h_0=h_1=Z^jY^{3-j}/U^i$ or $v_0=v_1=W^jH^{3-j}/V^i$, with $0\le j\le3$ and $1\le i\le2$. The same differentiation gives zero in every case. Together with twenty cubic gradients these representatives have rank forty. Contracting the displayed matrix with $n$ gives precisely the residue in Theorem 1. Translation, gauge covariance and the sky injection finish the geometric calculation.

## 4. A finite transfer on spacetime

Use the shifted symmetric convention. The four slots of degrees $-1,0,1,2$ are a gauge parameter $c$, a field $(A,G)$, an equation $(E,H)$ and a scalar identity $s$. Here $A,E$ are one-forms and $G,H$ two-forms, all Lie algebra valued. Use $\delta G_b=\partial^aG_{ab}$ and $\delta E=\partial^a E_a$. Write $A\cdot G_b=[A^a,G_{ab}]$, $A\cdot E=[A^a,E_a]$, and

$$
 K(A,X)_{ab}=[A_a,X_b]-[A_b,X_a],\qquad
 [H,G]_2=\tfrac12[H^{ab},G_{ab}].
$$

The following degree-one symmetric operations describe the suspension of a differential graded Lie algebra. The differential acts successively by

$$
 c\mapsto(dc,0),\quad (A,G)\mapsto(\delta G,dA-G),\quad
 (E,H)\mapsto\delta E,\quad s\mapsto0.
$$

The binary operation $b$ satisfies $b(c,c')=-[c,c']$ and $b(c,X)=[X,c]$ in every other slot. Its remaining nonzero entries are

$$
\begin{aligned}
 b((A,G),(X,Y))&=(A\cdot Y+X\cdot G,K(A,X)),\\
 b((A,G),(E,H))&=A\cdot E+[H,G]_2 .
\end{aligned}
$$

Use Koszul symmetry for reversed entries. The field equations are $\delta_A G=0$ and $F-G=0$, where $F=dA+K(A,A)/2$ and $\delta_A=\delta+A\cdot$. Their identity follows from $\delta_A\delta_A G=-[F,G]_2$. Gauge covariance and Lie Jacobi give the remaining binary identities. This complex retains both projections $G^\pm=(G\pm *G)/2$ on a complex Euclidean frame. It is a spacetime resolution of the current obtained from the sky calculation. The auxiliary two-form is fixed by curvature and does not parametrize the scalar freedom of the first lift.

**Contraction.** Delete the two-form slots. On fields and equations respectively the inclusion and projection are

$$
\begin{aligned}
 \iota A=(A,dA),\qquad &\iota E=(E,0),\\
 p(A,G)=A,\qquad &p(E,H)=E+\delta H .
\end{aligned}
$$

Both maps are identity on the two outer slots. The homotopy is $h(E,H)=(0,-H)$ and zero elsewhere. Writing $d_V$ for the four-slot differential, substitution gives

$$
 p\iota=1,\quad d_Vh+hd_V=1-\iota p,\quad
 h^2=h\iota=ph=0 .
$$

For example the right side on fields is $(0,G-dA)$ and on equations $(-\delta H,H)$. The reduced differential is $d,\delta d,\delta$ successively. The maps intertwine the differentials by $d_V\iota=\iota\ell_1$ and $pd_V=\ell_1p$. The reduction is generally nonminimal because $\ell_1$ survives.

**Trees and identities.** The symmetric brackets are $\ell_2=p b(\iota,\iota)$ and

$$
 \ell_3(X,Y,Z)=-\sum_{\mathrm{Sh}(2,1)}\epsilon\,
 p b\big(hb(\iota X,\iota Y),\iota Z\big),
$$

with permuted arguments in each summand. Every internal $h$ outputs a pure two-form field. For a second $h$ to survive, its input must have a two-form equation component, which requires two one-form fields. A root with two pure auxiliary fields also vanishes. This proves truncation. Equivalently the field inclusion solves the tree recursion $I=\iota A-hb(I,I)/2$ exactly by $I=(A,F)$. In particular

$$
\begin{aligned}
 \ell_2(A,X)&=\delta K(A,X)+A\cdot dX+X\cdot dA,\\
 \ell_3(A,X,Y)&=A\cdot K(X,Y)+X\cdot K(Y,A)+Y\cdot K(A,X),\\
 \mathrm{MC}(A)&=\ell_1 A+\tfrac12\ell_2(A,A)+\tfrac16\ell_3(A,A,A)\\
 &=\delta dA+\tfrac12\delta K(A,A)+A\cdot dA+\tfrac12 A\cdot K(A,A)\\
 &=D^a F_{ab}\,dx^b .
\end{aligned}
$$

The transferred gauge brackets retain the adjoint action, and $\ell_2(A,E)=A\cdot E$. These formulas finish Theorem 1. The cubic vertex alone is only the last term of the current after division by six.

For precision let $i\circ j$ mean the sum of $\ell_i(\ell_j(\ldots),\ldots)$ over $(j,i-1)$ unshuffles with shifted Koszul signs. The complete list of possibly nonzero identities is

$$
\begin{aligned}
1\circ1&=0, &1\circ2+2\circ1&=0,\\
1\circ3+2\circ2+3\circ1&=0, &2\circ3+3\circ2&=0,\\
3\circ3&=0 .
\end{aligned}
$$

A finite polynomial proof expands commutators in the free associative algebra. Give input $j$ arbitrary polarization and momentum $k_j$, with differentiation of a block acting by the sum of its momenta. For the coefficient of the ordered word, each inner bracket occupies a consecutive interval. Moving that degree-one operation past the preceding inputs contributes $(-1)^{\sum_{\mathrm{before}}|X|}$. This follows by moving the interval to the front and then moving its output back. The input degree signs cancel in pairs. Enumerating all ordered degree profiles therefore tests all words by relabeling. The exact coefficient checks in the primary script give zero. Formal exponentials here are symbols of constant-coefficient multilinear differential operators, so these polynomial identities hold on arbitrary jets.

## 5. A noncommuting exact field

Take a Euclidean chart $(\tau,x^1,x^2,x^3)$ with $\tau>0$, and $[T_i,T_j]=\epsilon_{ijk}T_k$ in $\mathfrak{su}(2)$. For a real parameter $k$ set

$$
 A_0=A_3=0,\qquad A_i=\phi T_i\ (i=1,2),\qquad
 \phi=\sqrt{2}\,k/\tau .
$$

The independent nonzero curvatures are $F_{01}=\phi'T_1$, $F_{02}=\phi'T_2$, $F_{12}=\phi^2T_3$. In particular $F^\pm_{01}=\phi'T_1/2$ and $[F_{01},F_{02}]=(\phi')^2T_3$. The only possible nonzero equations are

$$
 J_i=(\phi''-\phi^3)T_i=2(1-k^2)A_i/\tau^2,\qquad i=1,2.
$$

At $k=1$ both chiralities occur and the full residue vanishes. At $k=2$ the null vector $(1,i,0,0)$ gives $-12\sqrt{2}\,iT_1/\tau^3$. This field is local and singular at the excluded boundary. The independent calculation uses $s=\tau/\sqrt{2}$ and $y=x^1+s$, so $A=k((dy-ds)T_1+dx^2T_2)/s$. In this chart every Laurent coefficient is rational for the two tests.

## 6. The conformal obstruction

**Theorem 2.** For the canonical curved Poisson thickening of [5], let the obstruction be expressed by its Bach transform. Its null symbol is $B_{ab}n^an^b$ at order five. For a specified representative the separate Einstein test is $S_{ab}n^an^b$, where $S=\mathrm{Ric}-Rg/4$. The first vanishes on both of the first two families in Section 7 and fails on the third. The second vanishes only on the first. In particular the third family admits the order-three thickening despite its nonzero Bach symbol.

The geometric extension equivalence here is the input of [5]. We compute its spacetime test, without fixing a scalar convention for a gravitational cochain. The restriction of any symmetric tensor to all null squares determines its trace-free part, since a quadratic vanishing on the nonsingular projective quadric is a multiple of the defining quadratic. Thus the two null tests are faithful. By contracted Bianchi, $S=0$ forces $R$ constant. A prescribed cosmological constant additionally requires $R=4\Lambda$.

**Conventions.** Use $[\nabla_c,\nabla_d]v^a=R^a{}_{bcd}v^b$, $\mathrm{Ric}_{bd}=R^a{}_{bad}$ and $P=(\mathrm{Ric}-Rg/6)/2$. Write $W=\mathrm{Riem}-g\diamond P$, where the first two terms of the subtracted product are $g_{ac}P_{bd}-g_{ad}P_{bc}$ and the other two follow by antisymmetry in $a,b$. For $C_{abc}=\nabla_cP_{ab}-\nabla_bP_{ac}$ the contracted Bianchi identity gives

$$
\begin{aligned}
 T_{acb}&=\nabla^dW_{acbd}=\nabla_cP_{ab}-\nabla_aP_{cb}=C_{bac},\\
 B_{ab}&=\nabla^cT_{acb}+P^{cd}W_{acbd}\\
 &=\nabla^c\nabla^dW_{acbd}+\tfrac12\mathrm{Ric}^{cd}W_{acbd}.
\end{aligned}
$$

Inserting $C_{acb}$ instead of $C_{bac}$ reverses the divergence contribution after contraction. The index convention affects the nonvacuum examples.

**Algebraic verification.** The trace is zero by the traces of $W$ and $T$. The antisymmetric part of the derivative term reduces to commutators $-[\nabla^c,\nabla_a]P_{cb}$ antisymmetrized in $a,b$, since $\nabla^cP_{cb}=\nabla_b\mathrm{tr}\,P$. The Ricci contraction commutes with $P$ and pair interchange kills the remaining antisymmetrization. For conservation use

$$
 \nabla^a B_{ab}
 =\tfrac12[\nabla^a,\nabla^c]T_{acb}
 +(\nabla^aP^{cd})W_{acbd}-P^{cd}T_{bdc}=0 .
$$

The last equality follows by the curvature action on the three covariant slots and $R_{abcd}=W_{abcd}+(g\diamond P)_{abcd}$. To make this cancellation reproducible, the general calculation starts with a symmetric matrix on the six bivectors, removes its four-form and Ricci parts to generate arbitrary $W$, then adds arbitrary $P$. For $Q_{abc}=\nabla_aP_{bc}$ it starts with arbitrary last-pair symmetric data and adds $g_{bc}(Q^i{}_{ia}-Q_{ai}{}^i)/3$. This enforces exactly the contracted Bianchi trace, fixing every tensor already satisfying it. Polynomial reduction of the displayed commutator gives four zero components.

For $\hat g=e^{2\omega}g$ put $U=d\omega$, $H=\nabla U$ and $L^k{}_{ij}=\delta_i^kU_j+\delta_j^kU_i-g_{ij}U^k$. Changing the connection by $L$ gives

$$
\begin{aligned}
 \hat P&=P-H+U\otimes U-\tfrac12|U|^2g,\qquad \hat W=e^{2\omega}W,\\
 \hat T_{acb}&=T_{acb}+W_{acbd}U^d .
\end{aligned}
$$

For the latter identity commute the two derivatives of $U_b$ after antisymmetrization. In $e^{2\omega}\hat B-B$ the Hessians cancel directly. The remaining expression in a unit frame, with repeated indices summed, is

$$
 T_{bda}U_d+W_{acbd}U_cU_d
 -L^d{}_{ca}\hat T_{dcb}-L^d{}_{cc}\hat T_{adb}-L^d{}_{cb}\hat T_{acd}=0 .
$$

Expanding $L$ and using cyclic symmetry and the traces gives zero for arbitrary $U,H,P,W,Q$. This proves covariant weight $-2$. The mixed tensor has weight $-4$.

**Spinors.** Choose $\epsilon_{01}=1$ and $g_{AA'BB'}=\epsilon_{AB}\epsilon_{A'B'}$. Use the soldering rows $(1,i,0,0),(0,0,1,i),(0,0,-1,i),(1,-i,0,0)$ divided by $\sqrt2$ in a unit frame. Contracting the primed alternating pairs of $W$ and dividing by four gives $\Psi$ and the opposite contraction gives $\widetilde\Psi$. In particular

$$
 W_{AA'CC'BB'DD'}=
 \Psi_{ACBD}\epsilon_{A'C'}\epsilon_{B'D'}
 +\widetilde\Psi_{A'C'B'D'}\epsilon_{AC}\epsilon_{BD}.
$$

Write $\mathcal B(W)_{ab}=(\nabla^c\nabla^d+P^{cd})W_{acbd}$. Then $\mathcal B(*W)=0$. Indeed twice its value in a unit frame is

$$
 \epsilon_{acij}\big(-R^k{}_{icj}P_{kb}-R^k{}_{bcj}P_{ik}+P_{ck}W_{ijbk}\big)=0 .
$$

The first term vanishes by Bianchi and the others cancel by Weyl symmetries after removal of the Schouten traces. Thus each Hodge projection contributes half of $B$. The soldering form is parallel, so applying the two ordered derivative slots to the decomposition yields

$$
\begin{aligned}
 B_{ABA'B'}&=2(\nabla^C{}_{A'}\nabla^D{}_{B'}+\Phi^{CD}{}_{A'B'})\Psi_{ABCD}\\
 &=2(\nabla_A{}^{C'}\nabla_B{}^{D'}+\Phi_{AB}{}^{C'D'})\widetilde\Psi_{A'B'C'D'} .
\end{aligned}
$$

Here the index order on the left groups like spinor indices and $\Phi$ denotes the spinor of $P_0=S/2$, the trace-free Schouten tensor. The verifier checks the soldering, both Hodge projections, total symmetry and both contractions with an arbitrary ordered coefficient matrix. No interchange of spin covariant derivatives is needed.

## 7. Three metrics with both Weyl spinors

In a Euclidean patch let $r>0$, $|z|<1$, $f>0$ and $O>0$. We continue the expressions holomorphically away from poles and degenerate frames. Set

$$
\begin{aligned}
 g&=O^2\left(f\,dt^2+\frac{dr^2}{f}
 +r^2\left(\frac{dz^2}{1-z^2}+(1-z^2)d\varphi^2\right)\right),\\
 f&=1-\frac{2m}{r}-\frac{\Lambda r^2}{3}+\frac{\alpha}{r^2},\qquad O=1+hr .
\end{aligned}
$$

Take $m\Lambda\ne0$ and avoid $mr=\alpha$. Use the unit frame in coordinate order and $n_{ij}=e_i+\mathrm{i} e_j$, where $\mathrm{i}^2=-1$. Both middle spinor entries equal $-(mr-\alpha)/(r^4O^2)$, and only the permutations of $0011$ survive in this frame. The following projections suffice.

**I. Einstein vacuum.** For $\alpha=h=0$ direct contraction gives $\mathrm{Ric}=\Lambda g$ and $B=0$. This is the Schwarzschild–(anti-)de Sitter family in a Riemannian section.

**II. Bach-flat in a non-Einstein scale.** For $\alpha=0$, $h\ne0$, the full Bach tensor vanishes and

$$
 S(n_{01},n_{01})=-4h^2 f/O^4 .
$$

In particular the specified representative fails the Einstein test. The conformal class still contains the vacuum of I. In general an Einstein scale is a nonvanishing solution of $(\nabla_a\nabla_b\sigma+P_{ab}\sigma)_0=0$, as follows by transforming $P$ to $\sigma^{-2}g$. Here $\sigma=O$ works. This example separates a representative from its class. It cannot rule out the existence of Einstein scales or establish an independent infinity-twistor construction.

**III. Obstructed conformal structure.** For $h=0$, $\alpha\ne0$ the same calculation gives

$$
 B(n_{01},n_{01})=-4\alpha f/r^6,\qquad
 S(n_{02},n_{02})=-2\alpha/r^4 .
$$

A radial null direction alone would miss the scale defect in III because $S_{00}=S_{11}$ in the unit frame. All directions matter. By conformal covariance a nonzero Bach tensor also precludes any local Einstein scale there. The automatic fourth-order extension in [5] proves the counterexample asserted in Theorem 2.

**Second derivation.** The coordinate calculation uses the Levi-Civita symbols from the diagonal metric with arbitrary functions $f(r),O(r)$ before substitution. For an independent Cartan computation put $D=\sqrt f\,O^{-1}\partial_r$, $a=O\sqrt f$, $b=Or$, $k_0=D\log a$ and $k_2=k_3=D\log b$. Write $I=\{0,2,3\}$. In the coframe $a\,dt,O\,dr/\sqrt f,b\,d\theta,b\sin\theta\,d\varphi$ the radial connection forms are $\omega^i{}_1=k_i e^i$ and the sphere contributes $\omega^3{}_2=(\cot\theta/b)e^3$. Cartan’s curvature equation gives

$$
 K_{1i}=-Dk_i-k_i^2,\quad K_{02}=K_{03}=-k_0k_2,\quad
 K_{23}=b^{-2}-k_2^2 .
$$

Set $p_i=P_{ii}$ in this frame, $w_{ij}=K_{ij}-p_i-p_j$ for distinct indices and $w_{ii}=0$. Then $t_i=T_{i1i}=Dp_i-k_i(p_1-p_i)$ for $i\in I$. Radial differentiation and the frame rotations give

$$
\begin{aligned}
 B_{ii}&=Dt_i+\left(\sum_{j\in I}k_j-k_i\right)t_i+\sum_j p_j w_{ij},\quad i\in I,\\
 B_{11}&=\sum_{j\in I} k_jt_j+\sum_j p_jw_{1j}.
\end{aligned}
$$

Time reflection and sphere isotropy leave no off-diagonal terms. These formulas reproduce the three projections, the mixed conformal weight and the divergence identity.

## 8. Verification and scope

The primary calculation checks 63 groups containing 3,727 scalar residuals. The independent calculation checks 15 groups containing 464 residuals. Counts include structural zeros and redundant tensor components. The two calculations reject nine and seven mutations respectively. The receipts record the nonzero witnesses. They include changes to the three homotopy side conditions, the ternary sign, the source, the lapse, the conformal weight and the scale test. The independent gauge calculation uses ordinary rational arithmetic, all signed unshuffles on representative degree profiles and a sheared coordinate chart. The primary free-word check is the universal one.

The finite contraction concerns a bosonic spacetime complex. Borsten and collaborators [6] treat an infinite auxiliary tower in supersymmetric CR ambitwistor theory. Kunz [7] studies a massive worldsheet model. Adamo and collaborators [8] construct Schwarzschild from twistor data. The conformal Cartan and twinor analyses of Chien [9,10] concern different reconstruction questions. Our calculation uses a classical bundle correspondence, an explicit cubic residue and a metric test of the curved theorem. It gives no global reconstruction of general nonchiral Einstein metrics.

## References

[1] E. Witten, An interpretation of classical Yang–Mills theory, Physics Letters B 77 (1978), 394–398. DOI 10.1016/0370-2693(78)90585-3.

[2] J. Isenberg, P. B. Yasskin and P. S. Green, Non-self-dual gauge fields, Physics Letters B 78 (1978), 462–464. DOI 10.1016/0370-2693(78)90486-0.

[3] C. LeBrun, Spaces of complex null geodesics in complex-Riemannian geometry, Transactions of the American Mathematical Society 278 (1983), 209–231.

[4] R. J. Baston and L. J. Mason, Conformal gravity, the Einstein equations and spaces of complex null geodesics, Classical and Quantum Gravity 4 (1987), 815–826.

[5] C. LeBrun, Thickenings and conformal gravity, Communications in Mathematical Physics 139 (1991), 1–43. Main theorem and Section 9.

[6] L. Borsten, B. Jurčo, H. Kim, C. Sämann and M. Wolf, Ambitwistor Yang–Mills Theory Revisited, Annales Henri Poincaré (2025). arXiv:2408.16727.

[7] C. Kunz, Extended Massive Ambitwistor String. arXiv:2406.01907.

[8] T. Adamo, B. Araneda, S. Seet and A. Sharma, Schwarzschild black holes from twistor space. arXiv:2607.06236.

[9] C.-H. Chien, Holomorphic Conformal Cartan Geometry: Conformal Gravity, Twistors, and Ambitwistors. arXiv:2609.22861.

[10] C.-H. Chien, Curvature Integrability in Twinor Theory: An Ambitwistor Approach to the Twinor Googly Problem. arXiv:2611.26399.

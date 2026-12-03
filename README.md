# varietas

[![ci](https://github.com/HanielUlises/varietas/actions/workflows/ci.yml/badge.svg)](https://github.com/HanielUlises/varietas/actions/workflows/ci.yml) [![docs](https://github.com/HanielUlises/varietas/actions/workflows/docs.yml/badge.svg)](https://hanielulises.github.io/varietas/)

**Algebraic kinematics for ROS 2.** Exact inverse kinematics, workspace implicitization, and singularity variety decomposition via Gröbner bases and elimination theory.

<p align="center">
  <img src="docs/figures/solve_all.gif" alt="Every configuration of an arm with three pairwise skew axes, drawn beside a damped least squares iteration that follows one and stalls" width="980">
</p>

<p align="center">
  <em>One target, two copies of an arm whose three axes are pairwise skew. On the left, every
  configuration that reaches the target, from a solver varietas reconstructed from the URDF during the
  build and checked exactly over the rationals; there are four, then two, then none as the target
  leaves the workspace. On the right, damped least squares warm-started from its last answer, drawn in
  the colour of the branch it happens to be on. It finds one configuration at most, stalls while two
  configurations exist, and lands on a different branch when it recovers. The captions are written from the
  node's own trace and the build's own record. <code>ros2 launch varietas_demo solve_all.launch.py</code></em>
</p>

varietas treats robot kinematics as what it is, _a system of polynomial equations over a finite-dimensional quotient ring_, and solves it with the tools of computational algebraic geometry rather than with numerical iteration or structural pattern matching.

Given a URDF, the library recovers the chain exactly over $\mathbb{Q}$, rationalizes the forward kinematics map, and computes a Gröbner basis of the resulting ideal. Solutions are complete: the shape of the ideal certifies that no branch has been missed, and the same ideal yields the implicit equations of the reachable workspace and the singular locus as a variety with a dimension and an image.

Where IKFast pattern-matches known kinematic structures and fails silently outside them, varietas either produces a solution set with a proof of completeness or reports precisely which hypothesis of the Extension Theorem was violated.

**Documentation:** https://hanielulises.github.io/varietas/ for the theory, the user guide, and the API reference.

<p align="center">
  <img src="docs/figures/pipeline.svg" alt="The varietas pipeline, from a robot description to the three constructions the ideal supports" width="980">
</p>

<p align="center">
  <em><strong>Figure 1.</strong> The pipeline. A robot description is recovered exactly over the rationals, rationalised
  into an ideal, and reduced to a Gröbner basis; that one basis then supports all three constructions:
  the configurations, the workspace closure, and the singular locus. Everything up to the last step is
  exact, and the only numerical operation in the library is the eigendecomposition that reads the
  configurations off the action matrix.</em>
</p>

---

### Contents

| | |
|---|---|
| **[I. The problem, stated algebraically](#i-the-problem-stated-algebraically)** | the map, the substitution, the ideal |
| **[II. The library](#ii-the-library)** | packages, representation, orders, ideals, solving |
| **[III. Exactness](#iii-exactness)** | rationals, the chain, the URDF front end |
| **[IV. The kinematic constructions](#iv-the-kinematic-constructions)** | saturation, rationalisation, workspace, singularities |
| **[V. Status](#v-status)** | what is done, what is not |

---

## I. The problem, stated algebraically

<p align="center">
  <img src="docs/figures/kinematics.png" alt="Algebraic formulation of the kinematics of a planar serial chain" width="880">
</p>

<p align="center">
  <em><strong>Figure 2.</strong> Kinematics of a planar serial chain with revolute joints, and its formulation as a
  zero-dimensional polynomial system. Forward kinematics evaluates the map; inverse kinematics
  computes the fibre, which varietas realises as the variety of an ideal in a quotient ring of
  finite dimension.</em>
</p>

Let the manipulator have $n$ revolute joints with configuration $\boldsymbol{q}=(q_1,\dots,q_n)\in\mathbb{T}^{n}$ and link parameters $L_1,\dots,L_n$. The forward kinematics is the analytic map

$$\mathcal{F}:\mathbb{T}^{n}\longrightarrow SE(m),\qquad \boldsymbol{q}\longmapsto \boldsymbol{p},$$

with $\boldsymbol{p}=(x,y,\theta)$ for $m=2$ and $\boldsymbol{p}\in SE(3)$ in the spatial case. Inverse kinematics is the determination of the fibre $\mathcal{F}^{-1}(\boldsymbol{p})$ for a prescribed pose $\boldsymbol{p}$, a problem that is transcendental as stated and therefore not directly amenable to exact methods.

#### Rationalisation

Under the tangent half-angle substitution $t_i=\tan(q_i/2)$ one has

$$\cos q_i=\frac{1-t_i^{2}}{1+t_i^{2}},\qquad \sin q_i=\frac{2t_i}{1+t_i^{2}},$$

so that, after clearing the denominators $1+t_i^{2}$, the pose equations become polynomial. Writing $f_x,f_y,f_\theta\in k[t_1,\dots,t_n]$ for the resulting numerators of the pose residuals, the inverse kinematics problem at $\boldsymbol{p}$ is the affine variety of the ideal

$$I_{\boldsymbol{p}}=\big\langle f_x,\;f_y,\;f_\theta\big\rangle\;\subseteq\;k[t_1,\dots,t_n],\qquad \mathcal{F}^{-1}(\boldsymbol{p})\;\cong\;\mathbf{V}\!\left(I_{\boldsymbol{p}}\right),$$

the correspondence being bijective away from the locus $q_i=\pi$, which the substitution sends to infinity and which is removed by saturating with respect to $\prod_i\left(1+t_i^{2}\right)$.

#### Resolution

Let $\prec$ be a monomial order and $G=\mathrm{GB}_{\prec}(I_{\boldsymbol{p}})$ the reduced Gröbner basis, and let $A=k[\boldsymbol{t}]/I_{\boldsymbol{p}}$ be the quotient algebra.

By the Finiteness Theorem, $\dim_k A<\infty$ if and only if $\mathbf{V}(I_{\boldsymbol{p}})$ is finite, a condition decidable from the leading terms of $G$ alone; in that case $\dim_k A$ bounds the number of solutions counted with multiplicity, so the basis itself certifies that no branch of the inverse kinematics has been omitted.

For a generic linear form $\ell\in A$, the points of $\mathbf{V}(I_{\boldsymbol{p}})$ are recovered from the spectrum of the multiplication operator $M_\ell:A\to A$ in the standard monomial basis: by the theorem of Stetter and Möller the left eigenvectors of $M_\ell$ are the evaluation functionals at those points, and each coordinate is obtained by applying the functional to the normal form of $t_i$.

#### Derived objects

The same ideal, treated over the pose coordinates, yields two further constructions.

**The workspace.** Elimination of the joint variables under a block order,

$$I\cap k[x,y,\theta],$$

is the ideal of the Zariski closure of the reachable workspace, by the Closure Theorem; its generators are the implicit equations of that region.

**The singular locus.** It is the variety of the ideal generated by $I$ together with the maximal minors of the manipulator Jacobian, an object the same machinery then measures: its dimension is read off the leading terms, it is separated into branches by saturation, and it is pushed forward into the workspace by a second elimination, where it is the surface the arm cannot cross without losing rank. Singularities are thereby exhibited as a variety with a shape and a location rather than as an undifferentiated set of ill-conditioned configurations.

---

## II. The library

| Package | Role | Depends on |
|---|---|---|
| `varietas_core` | Monomials, polynomials, orders, ideals, quotient algebra, solving | Eigen |
| `varietas_codegen` | Exact rationals over GMP; the offline field; code emission | `varietas_core` |
| `varietas_kinematics` | Chains, rationalisation, workspace, singularities | `varietas_core` |
| `varietas_ik` | Inverse kinematics posed over $\mathbb{Q}(\boldsymbol{p})$, ready to emit | `varietas_kinematics`, `varietas_codegen` |
| `varietas_urdf` | URDF → exact chain over $\mathbb{Q}$, with an audit; `urdf_codegen` | `varietas_ik` |
| `varietas_demo` | RViz demonstrations: the recovered chain driving a robot, every branch the generated solver returns, and every configuration beside one iteration | ROS 2 |
| `varietas_moveit` | MoveIt kinematics plugin for arms of six revolute joints or more | `varietas_urdf`, MoveIt |

`varietas_core` is header-only and depends on Eigen alone. It is templated on the coefficient field so that the same code runs over `double` at runtime and over an exact rational type in the offline generator. Build and test instructions are in [BUILD.md](BUILD.md), and the full documentation is in [`docs/`](docs/).

#### Representation

Exponent vectors with a cached total degree (`monomial`), and sparse polynomials whose terms are kept sorted and reduced with the monomial order carried in the type (`polynomial`), so that two polynomials written under different orders cannot be combined.

#### Monomial orders

Lexicographic, graded lexicographic, graded reverse lexicographic, block orders `block_order<Split, First, Second>` for elimination, and weighted orders `weight_order<Weights, TieBreak>`.

Each order records an `order_id`, which a generated header stores so that a mismatch between the order used offline and the one assumed at runtime is caught rather than silently producing a wrong solution set.

#### Ideals

The multivariate division algorithm with quotients and remainder; Buchberger's algorithm with the normal selection strategy and both Buchberger criteria, reporting how many critical pairs each criterion discarded; minimalisation and full reduction to the unique reduced Gröbner basis; ideal membership; detection of the unit ideal, that is, of an empty variety.

The `ideal` class caches the basis and exposes `eliminate(split)`, whose output generates the elimination ideal whenever the order is an elimination order for that split, and `dimension()`, which is $\dim\mathbf{V}(I)$ read off the leading terms: a subset of the variables is independent modulo $I$ when no leading monomial is supported inside it, and the dimension is the size of the largest such subset.

The empty variety falls out of the same statement rather than needing a case, since the unit ideal's leading monomial $1$ is supported inside every subset, and it is reported as empty rather than as dimension zero, which is what a point would be. Saturation additionally gives the splitting $\mathbf{V}(I)=\mathbf{V}(I:h^\infty)\cup\mathbf{V}(I+\langle h\rangle)$, exact and exhaustive for any $h$.

#### Quotient algebra

Standard monomials by Macaulay's theorem, together with the finiteness verdict: the quotient is finite dimensional exactly when some leading monomial is a pure power of each variable. Multiplication operators on the quotient are assembled as dense action matrices in that basis.

#### Solving

Zero-dimensional systems are solved by the eigendecomposition of the action matrix of a generic linear form, in the formulation of Stetter and Möller: the left eigenvectors are the evaluation functionals at the points of the variety, and each coordinate is recovered by applying the functional to the normal form of the corresponding variable.

Complex and real points are reported separately, a residual is available to certify any point, and every failure mode is named, whether empty variety, positive dimension or a defective eigenstructure, rather than returning a quietly truncated solution set.

---

## III. Exactness

#### Exact arithmetic

`varietas_codegen` is the offline half of the library. It supplies the field the Gröbner computation actually runs over, namely `varietas::rational`, arbitrary precision rationals backed by GMP, together with the `coefficient_traits` specialisation that the core algorithms consult, and, above it, `rational_function<P>`, which adjoins the pose to that field so a basis can be computed once for every pose rather than once per pose. `emit` writes the result out as a header. The same Buchberger implementation runs over all three fields without modification, which is the parameterisation paying for itself twice.

Nothing in `varietas_core` changes, since the ideal, quotient and solving layers were already templated on the coefficient type, so the same Buchberger implementation runs over $\mathbb{Q}$ offline and over `double` at runtime, and the two are exercised by the same test bodies instantiated twice.

The distinction is not fastidiousness. Buchberger's algorithm terminates a critical pair when the S-polynomial reduces to zero, and reduction to zero is a structural test: the term list is empty. Over a floating point field cancellation leaves a residue of the order of the rounding error, the pair is never discarded, the basis accretes spurious elements, and the finiteness verdict read off the leading monomials is then a statement about a different ideal.

`test_exact_groebner` exhibits this on an ideal with non-dyadic coefficients, where an explicit combination $a g_0 + b g_1$ of basis elements is certified as a member over $\mathbb{Q}$ and reported as a non-member over `double`, the obstruction being a single constant term of magnitude $10^{-18}$. Correspondingly, `polynomial::prune`, which discards negligible terms, is now rejected at compile time for an exact coefficient type rather than silently changing the ideal.

The bridge between the two fields is deliberate and narrow: `to_double` and `from_double` are crossed only where the numerics belong, in the assembly of the action matrix and in the eigendecomposition that recovers the points.

#### Robot description

`varietas_kinematics` holds the structure the algebra consumes, and holds nothing else: a `chain<Coeff>` of revolute, prismatic and fixed joints, each carrying its axis and the fixed placement of its frame as an element of SE(3) over the coefficient field, closed by a tool transform.

It knows nothing of URDF, which is the point: the rationalisation, the emitter, the implicitization and the singular locus are written against this structure, so a URDF front end arrives later as a translation into it rather than as a dependency of the pipeline, and hand-written chains and DH tables enter by the same door. The package depends on `varietas_core` alone; the exact field appears only in its tests, where every chain is exercised over $\mathbb{Q}$ and over `double`.

Exactness is enforced where geometry enters rather than assumed. A rotation assembled from roll-pitch-yaw angles has transcendental entries, and rounding them to the nearest rational perturbs the ideal, so that the basis computed downstream is an exact statement about a robot that is not the one on the bench.

The constructors therefore build only rotations that are rational by construction. `rotation_from_quaternion` divides the Euler–Rodrigues matrix by the squared norm, which is exactly orthogonal of determinant one for any nonzero rational quaternion and takes no square root, and `rotation_about_axis` is Rodrigues' formula in a cosine-sine pair rather than an angle. `chain::validate` then checks orthogonality, properness, unit axes and limits, reporting which joint failed and how instead of a bare verdict.

Over the exact field the only admissible orthogonality defect is zero, and the tolerance argument is not a way round it: a rotation built from the floating point cosine and sine of thirty degrees is accepted over `double` and rejected over $\mathbb{Q}$ on a defect of order $10^{-17}$, the same asymmetry `test_exact_groebner` draws for ideal membership, one layer earlier. The right angles and half turns a URDF is overwhelmingly made of pass exactly, so the strictness costs nothing on real models.

#### The URDF front end

`varietas_urdf` turns a robot description into a chain over $\mathbb{Q}$, or refuses it and names the joint responsible. The difficulty is that a URDF contains no exact geometry: the KUKA iiwa writes $\pi/2$ as `1.57079632679`, and reading that literal as a rational produces an exact answer about a robot whose axes are misaligned by $10^{-12}$ radians, a robot nobody built.

The recovery is a fact about quaternions rather than about angles. A quarter turn has quaternion $(\cos 45^\circ, \sin 45^\circ, 0, 0)$, whose entries are irrational; but a quaternion is homogeneous, and dividing through by any nonzero entry leaves $(1,1,0,0)$, which is integral, and which `rotation_from_quaternion` turns into an exactly orthogonal rational matrix with no normalisation and no square root.

The search is therefore projective: divide by the largest entry, then approximate each of the four by a rational of bounded denominator, by continued fractions. Every multiple of a right angle is recovered exactly this way, and every joint of the iiwa is such a multiple; a genuinely oblique placement is not, and is reported with the deviation it would introduce rather than silently rounded. Lengths are recovered the same way: `0.1575` comes back as $63/400$, the decimal the author wrote rather than the binary approximation the file stores.

<p align="center">
  <img src="docs/figures/iiwa_sweep.gif" alt="A KUKA LBR iiwa driven from the chain varietas recovered from its URDF" width="720">
</p>

<p align="center">
  <em><strong>Figure 3.</strong> The iiwa posed by <code>robot_state_publisher</code> from the decimals in the URDF, its
  seven links in alternating tones with a housing at every joint, and the closed loop its tool traces
  over one full period of the sweep, held whole rather than trailing behind the tool, so that the arm
  is seen moving through a fixed object: the base turns it through about sixty degrees either way
  while the shoulder, elbow and wrist reach out and fold back. The blue marker is the tool pose
  computed by varietas from the exactly recovered chain, and what the recording shows is that it stays
  on the arm the file poses and on the curve it drew, at every configuration of the sweep. How closely
  the two agree it does not show, and no image could: the figure is drawn at under three millimetres
  to the pixel and the disagreement is $10^{-12}$ metres. That number is measured rather than seen, below.</em>
</p>

That the two coincide is measured rather than seen. The demonstration looks up the transform `robot_state_publisher` derives from the file and compares it against the pose computed from the exact chain at the same instant, and the agreement is $10^{-12}$ metres, which is the file's truncated $\pi$ propagated through seven joints and a metre of reach. The unit suite makes the same comparison against KDL over two hundred random configurations, off-line and with no timing to confound it.

The lesson of the exercise is one about measurement. The obvious way to report how far a snapped rotation has moved is $\arccos\big((\mathrm{tr}\,R - 1)/2\big)$, and it is useless precisely where it matters: near the identity the trace differs from three by the *square* of the angle, so a deviation of $10^{-12}$ moves the trace by $10^{-24}$, vanishes into rounding, and the recovery is reported as exact when it is not. The chordal form $\|A - B\|_F = 2\sqrt{2}\,\sin(\theta/2)$ has no such cancellation and is accurate all the way down. The same care is needed converting a rational back to a double: GMP's `get_d` truncates towards zero rather than rounding to nearest, which is a whole unit in the last place and always in the same direction.

`urdf_report` prints the audit for any model: which placements were recovered without moving, which were moved onto the exact geometry the decimals approximated, and by how far. For the iiwa:

| | |
|---|---|
| Joints exactly representable | all |
| Worst rotation moved | $4.9\times10^{-12}$ rad |
| Lengths moved | none |
| Recovered origins exactly orthogonal | all, which the file's own were not |

---

## IV. The kinematic constructions

#### Saturation

$I:h^\infty$, computed by Rabinowitsch's trick: adjoin a variable $y$ and the generator $1-yh$, so that in the enlarged ring the variety is the part of $V(I)$ where $h\neq 0$ with $y$ recording $1/h$, then eliminate $y$ and appeal to the Closure Theorem.

The construction is therefore an elimination and uses the block order machinery exactly as it stood, in its first real application. Two details earn their keep: the adjoined variable goes first so the block order eliminates it, and the trailing block is ordered by the caller's own order, so what comes back is already a Gröbner basis of the saturation under that order rather than something needing a second Buchberger run. `embed.hpp` supplies the variable shifting, re-sorting terms under the target order rather than copying a term list that was sorted under a different one.

This is what removes the components the half-angle substitution invents. Clearing the denominators $1+t_i^2$ attaches to the variety the loci where they vanish, namely $t_i=\pm i$, the images of the configurations $q_i=\pi$ that the substitution sent to infinity. Over the reals they are invisible, since $1+t^2$ never vanishes there, and that is precisely why they must be removed symbolically: they are counted regardless, and the count is the completeness certificate.

The tests exhibit both ways it goes wrong. In the mild case the spurious locus is a few extra points and $\dim_k A$ reads 3 where the arm has one configuration. In the severe case, the one that actually arises, where the denominator divides more than one generator, the spurious locus is a whole line, the ideal is not zero-dimensional at all, and the Finiteness Theorem returns no verdict; saturating is what makes the system solvable in the first place, not merely what makes the count right.

#### Rationalisation

`rational_transform` carries a rigid transform whose entries are rational functions of the joint variables. Under the substitution, Rodrigues' formula for a revolute joint about a unit axis reads

$$R=\frac{1}{1+t^{2}}\Big[(1+t^{2})I+2t\,[u]_\times+2t^{2}[u]_\times^{2}\Big],$$

a matrix of quadratics over a single denominator.

The property the representation rests on is that this shape is closed under composition: writing $T=(1/D)[R\mid p]$, the product of two such has rotation $R_aR_b$ and translation $R_ap_b+p_aD_b$ over $D_aD_b$, so the numerators multiply and the denominator exponents add. Nothing else can arise. A transform is therefore a numerator together with the exponent vector $e$ of $\prod_i(1+t_i^2)^{e_i}$, and no common denominator ever has to be computed, no gcd taken.

What it deliberately is not is `matrix3<Coeff>`: that type asks `coefficient_traits` for inverses, and polynomials are not invertible, so the substitution needs its own type. That is the type system saying something true rather than an inconvenience.

Clearing the denominators against a target gives the residuals, and `position_ideal_generators` and `pose_ideal_generators` hand them to saturation. Asking only where the tool is, rather than how it is turned, is the classical problem for an arm with fewer joints than SE(3) has dimensions.

<p align="center">
  <img src="docs/figures/ik_branches.svg" alt="The two configurations of the inverse kinematics at one pose" width="470">
</p>

<p align="center">
  <em><strong>Figure 4.</strong> The two elbow configurations at a single prescribed tool position, both returned by the
  spectral solver. The pose is built by evaluating the rational map at a rational point, so the problem
  never leaves the rationals; the quotient has dimension two over the field, and that number, not
  the count of what was found, is the certificate that no branch is missing.</em>
</p>

On the planar two-link arm the pipeline now runs end to end, over $\mathbb{Q}$ throughout. A target built by evaluating the rational map at $t=(1/2,1/3)$ is rational, so nothing leaves the exact field; the saturated ideal is zero-dimensional with $\dim_k A=2$; the configuration the target was built from satisfies every generator exactly, which over the rationals is a structural test and not a residual below a threshold; and the spectral solver returns both elbow branches, each of which puts the tool back on the target. The rational map itself is checked against KDL on the iiwa: seven joints, axes turned by a right angle at every link, which is the composition the closure property has to survive.

Two boundary cases are worth separating, because conflating them is how a solver comes to lie. A point off the plane of the arm is unreachable in the strong sense: the tool has $z=0$ identically, a residual reads $0=1$, the variety is empty over $\bar k$ and the ideal is the whole ring, which is what the weak Nullstellensatz detects. A point in the plane but beyond reach is not that at all: the ideal is not the unit ideal, and $\dim_k A$ still reads 2, because over $\bar k$ the equations solve perfectly well with $\cos q_2=23/2$ and an angle that is not real. Unreachability is a statement about the *real* points of the variety, not about the ideal, and it appears where the solver separates the real solutions from the complex ones and nowhere earlier.

#### Workspace implicitization

Putting the pose coordinates into the ring instead of substituting them turns the residuals into a description of the graph of the forward kinematics map; eliminating the joint variables projects that graph onto the pose coordinates, and by the Closure Theorem the result is the ideal of the Zariski closure of the reachable set. The Rabinowitsch variable and the joint variables are eliminated in a single pass, since computing the saturation in full only to project it afterwards produces an object nobody wants.

The word *closure* carries weight the library should not paper over. The reachable set of an arm is semialgebraic, an annulus, a shell, something with a boundary, and boundaries are cut out by inequalities that no ideal expresses. Where the workspace is full dimensional the closure is everything, and the elimination ideal returns only what held identically.

<p align="center">
  <img src="docs/figures/torus_workspace.svg" alt="The Zariski closure of the workspace of a two-joint arm with perpendicular axes" width="620">
</p>

<p align="center">
  <em><strong>Figure 5.</strong> The workspace closure of the arm with perpendicular axes: the zero set of the single
  quartic <code>(x²+y²+z²+3)² = 16(x²+y²)</code> that elimination returned. No torus is parameterised
  in drawing this; the surface is traced from the polynomial itself.</em>
</p>

The three cases tested make the distinction concrete: a one-joint arm traces the circle $z=0,\ x^2+y^2=1$ and elimination returns it exactly; a planar two-joint arm reaches an annulus and elimination returns $z=0$ and nothing else, so that a point a hundred units away satisfies every equation the closure has; a two-joint arm with perpendicular axes traces a torus, the map is not dominant, and elimination returns the quartic that cuts it out. `workspace_is_dense` reports the middle case rather than leaving an empty result to be misread as a failure.

The exercise also measured something about the formulation. Eliminating for the torus takes seventy seconds. Presenting the *same* arm with two variables per joint and the relation $c^2+s^2=1$, which has no denominators and therefore needs no saturation at all, eliminates in sixty milliseconds and returns the identical quartic, a factor of a thousand. The half-angle substitution buys one variable per joint rather than two, which is what matters for the zero-dimensional inverse kinematics the library is built around, and pays for it with a denominator, which is what matters here. The two formulations are not competitors so much as tools for different questions, and implicitization has been moved onto the second.

#### The trigonometric formulation

`varietas_kinematics/trigonometric.hpp` is the second rationalisation, carried alongside the first rather than in place of it. Writing $c_i=\cos q_i$ and $s_i=\sin q_i$ as independent variables makes Rodrigues' formula polynomial as it stands,

$$R=I+s\,[u]_\times+(1-c)\,[u]_\times^{2},$$

so a chain composes as an ordinary product of polynomial matrices and `trigonometric_transform` has no denominator field to carry.

The trigonometric identity enters as a generator $c_i^2+s_i^2-1$ on the same footing as the pose residuals: a genuine equation of the problem rather than damage repair. Nothing is cleared, so nothing spurious is attached, so there is nothing to saturate away: the loci $t_i=\pm i$ have no counterpart here, and $\mathbf{V}(c^2+s^2-1)$ is exactly the parameter space of a revolute joint, including the configuration $q=\pi$ that the half-angle map sends to infinity.

| | Half-angle | Trigonometric |
|---|---|---|
| Variables per joint | 1 | 2 |
| Denominators | yes, saturation required | none |
| $q=\pi$ | sent to infinity | ordinary point |
| Used for | inverse kinematics | implicitization, singularities |

Which formulation is better is a question about the shape of the computation rather than about the arm. Inverse kinematics is zero-dimensional and the variable count dominates: $n$ variables against $2n$, with the saturation a single extra elimination paid once, so the half-angle form wins and the solver and the emitter are built on it. Implicitization eliminates the joint variables entirely and the denominators dominate: the Rabinowitsch variable joins the block being eliminated, and the cleared residuals carry the denominator's degree into every S-polynomial. `workspace_relations` therefore runs on the trigonometric ring, and `workspace_relations_half_angle` is kept so that the two can be compared rather than trusted.

That comparison is a test rather than a remark. Both paths are run on the torus arm and their reduced bases are required to be equal, which is what licenses the migration: the elimination ideal does not depend on the parameterisation it was computed through, only the cost does. The same test file checks the two forward kinematics maps against each other exactly, since the correspondence $c=(1-t^2)/(1+t^2),\ s=2t/(1+t^2)$ carries a rational $t$ to a rational point of the circle, so a configuration is expressible in both formulations without leaving $\mathbb{Q}$ and the maps must agree identically rather than nearly, and checks that on the circle the composed rotation is exactly orthogonal, the admissible defect over $\mathbb{Q}$ again being zero and not a threshold.

#### The singular locus

A configuration is singular when the differential of the forward kinematics drops rank there, and the arm loses, instantaneously, the ability to move its tool in some direction. The standard treatment evaluates the Jacobian at a configuration and reports its smallest singular value; that is a measurement at a point, and no number of such measurements says what the singular set *is*, how many pieces it has, or where they go in the workspace, because those are questions about a variety.

Algebraically the question is elementary. Rank is not a polynomial condition, and not even a continuous function of the entries, but rank *deficiency* is: a matrix has rank below $k$ exactly when all its $k\times k$ minors vanish. `minors.hpp` computes those minors over the polynomial ring by Laplace expansion memoised on the set of remaining columns, which is $2^k k$ multiplications rather than $k!$ and, more to the point, is the arrangement that never divides: Gaussian elimination needs to invert a pivot and Bareiss needs exact division, and polynomials offer neither. Adjoined to the circle relations, the maximal minors generate the ideal of the singular locus.

Why the differential is available at all is the trigonometric formulation earning its keep a second time. The differential of a map restricted to a variety is not the Jacobian of the polynomials that cut the variety out; over the half-angle ring one would differentiate the cleared numerators and then correct for the denominators multiplied through, a quotient rule in every entry. Here the correction is unnecessary and the reason is exact: along $c^2+s^2=1$ the tangent at $(c,s)$ is $(-s,c)$, which is precisely $(\mathrm{d}c/\mathrm{d}q,\ \mathrm{d}s/\mathrm{d}q)$, so differentiating the polynomial map along the constraint reproduces $\partial/\partial q$, and the geometric Jacobian, columns $[\,a_i\times(p-p_i);\,a_i\,]$ straight out of the textbook, is already polynomial in $c$ and $s$. It is checked against central differences of the numerical forward kinematics, which share no code with it.

Which rows of that Jacobian the minors are taken from is the caller's choice, because an arm is singular *for a task* and asking for the wrong one is how a singularity analysis comes to disagree with the robot. A planar three-link arm is singular *everywhere* for the three-dimensional position task, correctly: it can never move its tool out of its plane, so the rank is at most two at every configuration. For the planar pose task it can span, the same arm is singular on the surface $\sin q_2=0$, the elbow alone, the wrist adding no rank. Both are in the tests, adjacent, because the pair is the point.

<p align="center">
  <img src="docs/figures/singular_image.svg" alt="The image of the singular locus of the planar two-link arm" width="470">
</p>

<p align="center">
  <em><strong>Figure 6.</strong> The singular image of the planar two-link arm. Elimination returns <code>z</code> together
  with <code>x(x²+y²−4)</code> and <code>y(x²+y²−4)</code>: the circle of radius l₁+l₂ and the point at
  |l₁−l₂|, which is to say the outer boundary of the reachable disc and the hole at its centre. The
  tint is the reachable set, which is semialgebraic and which no ideal cuts out.</em>
</p>

The two-link arm shows what the construction is for. Its singular ideal is $\langle c_i^2+s_i^2-1,\ s_2\rangle$, and the minor itself is $(c_1^2+s_1^2)s_2$, the textbook $l_1l_2\sin q_2$ multiplied by something the determinant has no way of knowing is one, which reduces to $s_2$ modulo the circle relations and not before. The locus is one dimensional, a circle's worth of configurations with the shoulder free and the elbow pinned, and splitting along $c_2-1$ separates the straight elbow from the folded one exactly. Eliminating the joint variables carries it into the workspace as the boundary above: the singular image is the workspace boundary, computed rather than reasoned about.

Two negative results are worth as much as the positive one.

**No real singularity, but not the unit ideal.** The torus arm has no real singularity, since its tool is at distance $2+\cos q_2$ from the first axis and that never vanishes, yet its singular ideal is not the unit ideal, because over $\bar k$ the equations solve at $\cos q_2=-2$, $\sin^2q_2=-3$. Eliminated into the workspace this reads $x^2+y^2=0$, $z^2=-3$, which has no real point, and the arm is therefore nowhere singular; but the ideal could not say so, exactly as it could not decide unreachability, and for the same reason: reality is a property of points, not of ideals.

<p align="center">
  <img src="docs/figures/pinched_torus.svg" alt="The workspace closure of the arm whose offset equals its tool length" width="600">
</p>

<p align="center">
  <em><strong>Figure 7.</strong> The same construction on the arm whose offset equals its tool length: the inner circle
  of the torus has closed to a point, and every singular configuration maps to that pinch. The
  elimination returns <code>x</code>, <code>y</code> and <code>z²</code>, not <code>z</code>.</em>
</p>

**A non-radical image.** The pinched torus, where the offset equals the tool length, is singular on the circle $c_2=-1$, all of which maps to the origin, and the elimination returns $x$, $y$ and $z^2$, not $z$. The variety is the single point the Closure Theorem promises, but the ideal is not radical, and the square is not noise: the arm reaches the pinch tangentially in $z$, and the elimination ideal has kept the order of contact that the set alone forgot. Taking a radical would discard it, and varietas cannot take one anyway.

`decompose` finds the branches itself. It factors the basis elements of the ideal over $\mathbb{Q}$, splits along the factors, and repeats on every piece until nothing factors, keeping each branch off the ones before it so that the pieces do not repeat one another; their union is the variety exactly. On the anthropomorphic arm it returns the straight elbow, the folded elbow and the tool on the base axis, each of dimension two, and it sees that the folded elbow is a shoulder singularity as well and reports it once. What is deliberately not claimed is a prime decomposition. A piece is a variety none of whose basis elements factors over $\mathbb{Q}$, which a component that only splits over an extension, or only in combination, can still hide inside.

---

## V. Status

| Construction | State |
|---|---|
| Monomials, polynomials, orders | complete |
| Division, Buchberger, reduced bases, membership | complete |
| F4 over $\mathbb{F}_p$ | complete, agrees with Buchberger |
| Bases over $\mathbb{Q}$ lifted from $\mathbb{F}_p$ | complete, checked to contain the true ideal |
| Dimension, saturation, elimination | complete |
| Quotient algebra, action matrices, spectral solving | complete |
| Exact rationals over GMP | complete |
| Chains, validation, exact geometry | complete |
| URDF front end with audit | complete |
| Half-angle and trigonometric rationalisation | complete |
| Workspace implicitization | complete |
| Singular locus, dimension, workspace image | complete |
| Code emission | complete |
| URDF → header pipeline | complete |
| First-joint decoupling | complete |
| Six joints with a spherical wrist, full pose | complete |
| Joint ranges in generated and runtime solvers | complete |
| A spherical wrist after two parallel axes or a shoulder pair, full pose | complete, closed form, about 3 µs a pose, level with IKFast |
| A spherical wrist after any other three turns, full pose | complete, closed form by Pieper's quartic, 5 to 9 µs a pose |
| Three parallel axes, the last two meeting, full pose | complete, closed form, about 8 µs a pose |
| Six joints of any shape by elimination, full pose | complete, every configuration, a tenth of a millisecond a pose |
| Prismatic joints in the elimination | complete, anywhere but the joint a cut removes |
| More than six joints, some held (free joints) | complete, in process, as a header and in MoveIt |
| IKFast's sixteen kinds of target | complete, in process, as a header and in MoveIt |
| MoveIt kinematics plugin | complete, every kind of target, free joints |
| Pose inverse kinematics at a given target | complete, to six joints |
| Modular gcd over $\mathbb{Q}(\boldsymbol{p})$ | complete, by Brown's dense algorithm certified by exact division |
| Parametric solve reconstructed from fixed poses | complete, checked exactly at rational poses |
| Newton refinement in the generated solver | complete |
| Factorisation over $\mathbb{Q}$ | complete, in any number of variables, by Zassenhaus's algorithm and Hensel lifting |
| Decomposition along the factors | complete: an exact union of pieces none of whose basis elements factors over $\mathbb{Q}$ |
| Irreducible components | complete over $\mathbb{Q}$, by projection; not yet over its extensions |

`emit` takes a system solved over $\mathbb{Q}(\boldsymbol{p})$, with the pose adjoined to the coefficient field rather than to the polynomial ring so that one basis answers every pose instead of one basis per pose, and writes a header. It holds the action matrices as expressions in the pose, the coordinates of each variable's normal form (a variable is usually not a standard monomial, having been reduced away), the `order_id` the basis was computed under, and a guard on every denominator, so a pose on the locus the parametric basis fails to describe is refused rather than answered with infinities.

Two runtimes are offered. `matrices_only` includes `<cstddef>` and `<cstdint>`, names nothing from this library, and leaves the eigenproblem to the caller. `eigen` adds `solve`, which builds a separating combination of the matrices, decomposes its transpose (left eigenvectors of a multiplication operator are the evaluation functionals at the points of the variety), and returns the real solutions. Generated code is checked by being compiled: a program links the emitter during the build, writes a header, and the test suite `#include`s it, so emitted text that does not parse is a build failure. The solutions it returns are required to satisfy the original equations and to agree with `solve_zero_dimensional` run on the same system with the pose substituted beforehand, which are two genuinely different computations.

`varietas_ik` is the connection between the two halves. `parametric_position_ik` poses the inverse kinematics of a chain with the target adjoined to the coefficient field rather than substituted into the ring, saturates away the half-angle loci, and returns exactly the `parametric_solution` that `emit` consumes, so the path from a URDF to a header is one command, `ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp>`. On the planar 2R arm it writes a header that a program including nothing but that header and Eigen compiles and runs, returning both elbow configurations for any point the basis describes.

It refuses more than it accepts, which is the point, and the counts settle most of it before any Gröbner basis is attempted. Fewer pose coordinates than unknowns cannot give a finite solution set: $P$ polynomials in $N$ variables cut out components of dimension at least $N-P$, and saturation only removes components. More coordinates than unknowns cannot give a nonempty one: the positions an $N$-joint arm reaches form a variety of dimension at most $N$, the parameters are transcendentals rather than a point of that variety, and a general pose is simply out of reach, and the ideal is the unit ideal. So $P=N$ is the only arrangement that can produce a solver at all, and both other cases are rejected by counting. A coordinate left out of the parameter list is separately checked to be identically zero before its equation is dropped, since dropping an equation that constrains the joints would silently answer about a larger variety. What counting cannot catch, two joints turning about one axis for instance, the quotient dimension does.

The basis is the same object either way, and it can be checked as one: a pose substituted into the basis computed over $\mathbb{Q}(\boldsymbol{p})$ has to give the basis computed over $\mathbb{Q}$ with that pose substituted first, and those are two genuinely different Buchberger runs. That agreement, the standard monomials included, is a test rather than an assumption.

Two things that were once wrong here are worth recording, because the tests that pin them down read oddly without the history. The emitted guard used to compare denominators against zero exactly, which is the wrong question in floating point: a denominator that vanishes mathematically almost never evaluates to `0.0`, it evaluates to whatever the cancellation between its terms leaves behind. On the planar 2R arm the pole is the circle $x^2+y^2+2x=0$, an artefact of the elimination rather than anything the arm cannot reach, and at $(-1.6, 0.8)$, which is on it exactly over $\mathbb{Q}$, the same expression in doubles comes to about $4\times10^{-16}$. The guard did not fire, the matrices were formed by dividing by that, and one of the two returned branches did not reach the target, with neither the count nor the status saying so. The guard now compares each denominator against the sum of the magnitudes of the terms that produced it, so total cancellation is recognised whether or not it landed on zero, and a pose merely near the pole is still answered. Monomial exponents were held in a `uint8_t`, and parameter polynomials over a function field reach that ceiling (degree 254 in one variable was observed in an underdetermined system), after which a product wrapped to a different monomial and a polynomial that divided another silently stopped dividing it. Exponents are sixteen bits now, and the product asserts rather than wraps, which is the half that matters.

The third is scale, and it is the one that decided what this pipeline is for. The cost is not in the arm but in the number of parameters adjoined. The planar 2R arm solves over $\mathbb{Q}(x,y)$ in about ten milliseconds. The anthropomorphic 3R arm, base yaw about $z$ with shoulder and elbow pitching about $y$, solves over $\mathbb{Q}$ at a fixed pose in four milliseconds, returning a basis of six elements and $\dim_k A = 4$, which is exactly the four branches such an arm is known to have; over $\mathbb{Q}(x,y,z)$ the same system once produced no answer after fifteen minutes. The arm was not the difficulty.

The difficulty was cancellation. `rational_function` normalises after every coefficient operation, and the polynomial gcd that cancellation needs was what the run was made of. Sampled over three minutes, about eighty-six per cent of the time was spent inside the subresultant `polynomial_gcd`. `paper/parametric_cost/parametric_cost.pdf` reports the experiment that said what to do about it. Repeating the three-parameter solve over $\mathbb{F}_p(x,y,z)$, where coefficient arithmetic is a machine multiplication, did not complete either, and an isolated measurement put the subresultant gcd at about the fourth power of the number of terms in its operands, with the choice of field worth a bounded factor of thirteen. Computing the same remainder sequence over several primes could therefore not have been enough.

So the remainder sequence is gone. `modular_gcd` is Brown's dense algorithm, in which the operands are reduced modulo word-sized primes, specialised one variable at a time down to a Euclidean algorithm on machine words, and rebuilt by Newton interpolation, and the images modulo several primes are joined by the Chinese remainder theorem and read back by rational reconstruction. None of that is correct on its own. An image gcd can be too large but never too small, and too large shows in its leading monomial, which is how unlucky primes and points are recognised and thrown away; and the answer is certified at the end by exact division of both operands over $\mathbb{Z}$, whose quotients are the cofactors normalisation wants, so they are returned rather than computed again. On the same dense operands the fitted exponent falls from 3.81 to 1.47, and at 455 terms one gcd goes from ninety-one seconds to under five milliseconds. The anthropomorphic arm over $\mathbb{Q}(x,y,z)$ finishes in about twenty seconds, with the gcd now half of it rather than nearly all.

That is not the end of it, and the rest of the story is where the cost went next. On arms with offsets the symbolic solve still does not finish. With the elbow displaced a quarter of a link sideways, the parameter polynomials Buchberger carries on the way reach sixteen thousand terms, the gcd is a quarter of the time, and the rest is arithmetic on those polynomials; the demonstration's own arm ran for twenty-seven minutes and two gigabytes before it was stopped. Yet the action matrices those runs would have produced have entries of fourteen terms at most on that arm. The swell is in intermediate expressions the answer never needed.

`reconstructed_position_ik` therefore never forms them. It solves the arm at many poses, each an ordinary Gröbner basis over a prime field with no parameters at all, and recovers every entry of every action matrix as a rational function of the pose from its values. The degrees come from a random line by univariate rational reconstruction, the coefficients from one linear system per entry, and several primes are joined as the gcd joins them. It has no final exact test, since the entries exist only as values, so its result is checked exactly instead, against the fixed-pose basis over $\mathbb{Q}$ at rational poses, and a disagreement is a refusal. Each of those Gröbner bases is computed by F4, which reduces every pending pair of the lowest degree at once as the rows of one sparse matrix over $\mathbb{Z}/p$, and returns the same reduced basis Buchberger does at about a sixteenth of the cost. The anthropomorphic arm reconstructs in under a tenth of a second and agrees with the symbolic solve entry for entry; the arm with its elbow displaced takes a fifth of a second, the demonstration's arm with its shoulder displaced under one, and an arm whose three axes are pairwise skew about eighteen, two thirds of which is now the exact check over $\mathbb{Q}$ rather than the sampling. Three of those arms, the displaced elbow, a base displaced off its own axis, and the general one, cannot be decoupled at all. `urdf_codegen --reconstruct` is that path as a command, and it writes the demonstration arm's full solver from its URDF in under a second.

Where it applies, the cheapest route of all is not to adjoin the joint that costs the most. `decoupled_position_ik` sweeps the first joint out instead of solving for it. If the base turns about a fixed axis and the rest of the arm holds the tool in a plane containing that axis, then turning the base sweeps that plane around it, and the tool's position is a radius and a height in the plane together with the angle the plane has been turned through, and that angle is an arctangent of the target rather than an eigenvalue. What is left is a two-joint problem in two parameters. The anthropomorphic arm, base yawing about $z$ with shoulder and elbow pitching about $y$, reduces this way in about twenty milliseconds, and `ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp> --decouple` goes from the URDF to the reduced header in about a second. Before the gcd was replaced this was the only way to solve a three-joint arm at all; now it is the better way where it applies, being exact, faster to produce, and faster to call, and the full solve is the way for the arms it does not apply to, such as one whose base is displaced off its own axis. Each solution of the reduced problem is a configuration of the arm twice over, facing the target and reversed half a turn away, which recovers the four postures such an arm is known to have, the same count that solving the whole system over $\mathbb{Q}$ at a fixed pose reports.

The same reduction carries six joints, which is most of what an industrial arm is. Most such arms are built so that their last three axes meet in a point, the wrist centre, which the wrist's joints turn the tool about without moving. Where the centre sits then depends on the first three joints alone, so a target pose fixes it, placing it is the three-joint position problem above, and the rotation the wrist must still supply is split into its three angles in closed form by the subproblems of Paden and Kahan. That is Pieper's decomposition, and `ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp> --wrist` writes it out as a header for the full pose, position and orientation. Whether the wrist axes meet is decided exactly over $\mathbb{Q}$, the arm is decoupled where its base sweeps a plane and reconstructed where it does not, and the header returns up to eight configurations, the most such an arm has. On the industrial arm in `varietas_urdf/test/data` the header takes under two seconds to write, and over twenty thousand random poses the configuration each came from is always among those it returns. The headers carry the joint ranges of the description too, and `solve_within_limits` keeps the configurations every joint can reach, each angle moved by whole turns into its range. In process and in MoveIt there is a faster route still for the commonest of these arms: where the joints before the wrist have two parallel axes, as on the arms of KUKA, ABB and FANUC, or a pair of axes that meet, the whole arm has a closed form, solved in about 3 microseconds a pose, which is what IKFast takes on the same arms; and any other three joints before the wrist are placed by Pieper's quartic, in 5 to 9 microseconds.

Many arms have no wrist centre. An arm of the Universal Robots shape, with three parallel axes and a wrist whose axes are offset, has a closed form of its own; a general arm of six revolute joints has up to sixteen configurations and no structure to split along. For these varietas does once, for the arm, the elimination of Raghavan and Roth that a fixed-pose basis does at every pose. The loop of the arm is cut at one joint, fourteen quantities of a point and a direction on that joint's axis are equated across the cut, and what remains is a 12 × 12 matrix quadratic in one joint's half-angle tangent, singular exactly at that joint's value in each configuration. Nothing in it needs Denavit–Hartenberg frames, which are not rational in general: each quantity is of degree one in each joint's cosine and sine in any frame, and is interpolated exactly over $\mathbb{Q}$ from three angles. Of the 36 places to cut, many leave the matrix singular for every value on the arms people build, the textbook one among them, so they are judged for the arm, modulo a prime, against the number of configurations read off the arm's own basis. A query is then an eigenproblem in doubles and a few Newton steps, with backup cuts where the first degenerates and nudged poses where roots coincide or the pose is singular. On twenty thousand random poses each of a general arm, an arm of the Universal Robots shape and the industrial arm, it returns the configuration that made the pose every time, in a median of 90 to 140 microseconds, and `ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp> --elimination` writes it out as a header that needs only Eigen.

From Python, `varietas_python` builds the same solver from a URDF string and returns every configuration as a NumPy array: `varietas.Solver.from_urdf(xml, "base_link", "tool0").solve(position, rotation)`, in about 5 microseconds a call ([guide](docs/guide/python.rst)).

The same solvers are a MoveIt kinematics plugin, with nothing generated for the robot. Naming `varietas_moveit/VarietasKinematicsPlugin` as a group's `kinematics_solver` in `kinematics.yaml` makes MoveIt solve the arm when it loads, from the URDF it already holds, by a closed form where the arm admits one and by elimination where it does not, and answer every query with all the configurations that reach the pose, inside the ranges MoveIt knows and nearest the seed first. On the industrial arm, over two thousand reachable poses from random seeds, it solves every one in a median of 7.6 microseconds with a worst position error of $1.5\times10^{-14}$ m, where MoveIt's default KDL solver solves 97.8% in a median of 1.6 milliseconds, and up to its 50 millisecond timeout, with errors up to $10^{-5}$ m. On the arm of the Universal Robots shape, which has a closed form of its own for its three parallel axes, it solves every one in a median of 17 microseconds, against KDL's 99.6% in 0.97 milliseconds. An arm of seven joints or more is solved with the joints beyond six held, as IKFast's free joints are, and MoveIt sweeps them as redundant joints: on the KUKA iiwa it solves every one of two thousand reachable poses from random seeds, in a median of 10 microseconds, against KDL's 99.8% in 0.35 milliseconds.

<p align="center">
  <img src="docs/figures/every_configuration.gif" alt="Every configuration of a PUMA 560, as OpenRAVE models it, reaching a moving target: eight arms on one base, each in its own colour" width="820">
</p>

The PUMA 560, as OpenRAVE models it, solved in process as the MoveIt plugin solves it: all eight configurations at every pose of a moving target, in about 5 microseconds a pose (`ros2 launch varietas_demo every_configuration.launch.py`; recorded by `tools/figures/record_every_configuration.sh`).

<p align="center">
  <img src="docs/figures/every_configuration_body.gif" alt="The PUMA 560 with a body following a moving target in one configuration, the other seven drawn as faint ghosts reaching the same pose" width="820">
</p>

The same arm with a body, following one configuration as a controller would drive it, the other seven drawn as ghosts at the same pose (`ros2 launch varietas_demo every_configuration_body.launch.py`).

On the arms of real robots OpenRAVE ships, against MoveIt's KDL plugin and TRAC-IK (in its Speed mode) with a 50 ms timeout, the plugin solves every pose of the PUMA 560, the PA10, the WAM, the LWA3, the PR2 arm and the HIRO-NX arm in 8 to 149 microseconds at the median, where TRAC-IK takes 0.25 to 0.35 ms and KDL 0.7 to 2.2 ms (solving 98.4% to 100%), both with errors near $10^{-5}$ m; on the PR2's arm on its torso, with two joints held, all three solve every pose, varietas in 0.32 ms at the median, TRAC-IK in 0.50 and KDL in 0.53 ([the comparison](docs/guide/moveit.rst)).

Against IKFast's own generated solvers, compiled beside it for the KUKA KR6 R900, the ABB IRB 4600, the Kawasaki RS010N, the Franka Panda with its last joint held, and ETH's robotic fabrication arm on a gantry with one or all three of its slides held, varietas returns the same configurations at every one of two thousand random poses, in 3.2 to 3.9 microseconds a pose to IKFast's 2.4 to 3.4 (`tools/vs_ikfast/run.sh`; [the comparison](docs/guide/ik_types.rst)). Those are full poses on arms IKFast has closed forms for. For its other fifteen kinds of target and for an arm of no special shape, IKFast's solvers were generated by OpenRAVE in Docker for the arms varietas's own tests use (`tools/vs_ikfast/generate_typed.sh`): with either of the sympy versions OpenRAVE's images use, IKFast made a working solver for seven of the sixteen, the planar arms, the three SCARAs and two two-joint arms, where it takes 0.3 to 0.7 microseconds to varietas's 0.2 to 0.3, 2.6 to varietas's 0.3 on the planar arm of three, where it misses configurations, and 266 to 100 on Lookat3D; for six it made none, the general six-joint arm, the general five, three kinds on the general four and Rotation3D on the general three, and for three it made solvers that return nothing even at targets of their own forward kinematics. varietas returns the configuration that made each of the 2000 targets on all sixteen, in 0.3 microseconds on the planar arms and SCARAs, 5 to 9 for a position on three joints by Pieper's quartic, and about a tenth of a millisecond for the arms of no special shape.

<p align="center">
  <img src="docs/figures/branches.gif" alt="Every configuration of an anthropomorphic arm that reaches a moving target, drawn together, beside the KUKA iiwa that varietas refuses" width="720">
</p>

<p align="center">
  <em><strong>Figure 8.</strong> Every configuration at once. A target is moved along a closed path and the
  generated solver &mdash; emitted from the URDF during the build, by the path <code>urdf_codegen --decouple</code>
  takes &mdash; is asked for all the configurations that reach it, and all of them are drawn. This is the thing
  an iterative solver cannot produce: an iteration started somewhere returns whichever branch it fell into,
  whereas $\dim_k A$ says how many there are and the eigenvalue method returns them, so the picture can be
  complete rather than representative. The path is coloured by the count, which steps four, two, zero on the
  way out rather than four straight to zero. The two is not an artefact of sampling: the four postures are two
  solutions of the reduced problem taken twice over, once with the base facing the target and once turned half
  a revolution away, and because the shoulder is displaced from the base axis the two families differ in reach
  by twice that offset. Between the two radii only the family facing the target arrives, so the arms go in
  pairs. Beside it stands the KUKA LBR iiwa, posed but not solved. Its refusal is not written into the figure:
  the demonstration imports it with the same front end and asks <code>parametric_position_ik</code> for a
  position solver over its seven joints, and the sentence drawn beside the arm is the one that call returns.
  Seven joints against three coordinates is settled by counting, before any Gr&ouml;bner basis is attempted.</em>
</p>

Whether an arm admits the decomposition is a question about the arm, so it is asked of the arm: the axis must be a coordinate direction, the base placement must commute with its own rotation, and the tool's coordinate along the swept direction must be identically zero with the base held still. A planar arm fails the last of these, since its base turns in the plane the arm already works in and there is nothing to sweep, so it is refused rather than reduced. What is generated is a solver for the whole arm: the reduced problem, and after it a wrapper carrying the arctangent, the pairing of each reduced solution with the two turns of the plane, and the inversion of the half-angle substitution. The wrapper returns joint angles rather than the ring's variables, deliberately, because the reversed family puts the base angle near $\pi$ routinely, and $\tan(q/2)$ is unbounded there.

Run against a real robot, the pipeline mostly declines, and the way it declines is the useful part. The KUKA iiwa in `varietas_urdf/test/data` recovers exactly, with the audit moving no joint by more than $5\times10^{-12}$ radians, and then has seven joints, which is four more than a tool position can constrain, so the parametric path says so and stops; for the full pose, `urdf_codegen --elimination --free lbr_iiwa_joint_3` holds the third joint, as IKFast holds a free joint, and the six left take the closed form for a shoulder pair and a wrist. Truncating the chain does not rescue it either. Taking the tip to be `lbr_iiwa_link_3` gives three joints, but that link's frame is the third joint's own frame, so the tool sits on the axis that joint turns about and cannot be moved by it. The position problem is a two-joint problem wearing three joints, the reduced system comes out positive-dimensional, and the dimension check catches it in about half a second. There is no link boundary on this arm where a well-posed three-joint positioning problem appears. That is a fair summary of the present reach of the parametric path, which is a tool for positioning subsystems of up to three joints, not for a seven-axis manipulator, and the thing it does well is refuse promptly and say which of the three reasons applies.

What none of these timings say is what a *caller* pays, and that is the number the whole arrangement exists to make small. `paper/parametric_cost/experiments/solver_cost.cpp` measures it on the three-joint arm, where one call to the emitted `branch_ik::solve` takes about 1.5 microseconds at the median and 1.9 at the 99th centile, about four evaluations of the same arm's forward kinematics, or some six hundred thousand solves a second on one core. Generating the header cost under a tenth of a second, once, offline, and it is paid by the build rather than by the caller.

The comparison worth making is against the thing a codebase reaches for when it has no closed form. A damped least squares iteration on the same arm takes about thirteen times as long as one generated solve, converges from about ninety-one per cent of random seeds, and when it converges returns one configuration, whichever the seed fell into, with no way to say how many others exist. Recovering the whole set numerically means restarting it, and over three hundred targets that took about ten seeds each, missed a branch outright on one of them within a budget of sixty, and cost some 420 microseconds per target against 1.5 for the single generated call. Nearly three hundred times the cost, for an answer that is still a hope rather than a count.

Nor is accuracy the trade. The eigenvalue method recovers each point from an eigenvector, which is computed only to backward stability, and near a pose where two solutions give the separating form nearly the same value the points lose digits the matrices never lost. Before anything was done about it, one configuration in five thousand came back above $10^{-12}$ m and the worst at $6.5\times10^{-8}$. The generated solver now carries the equations as posed, with their Jacobian differentiated exactly, and takes up to two Newton steps from each point, keeping a step only when it lowers the residual. Over 71,658 configurations the worst residual is $1.6\times10^{-15}$ m and none is above $10^{-12}$. The full three-joint solver for the same arm, a four by four eigenproblem where the decoupled one has two by two, costs about six microseconds a call and returns the same configurations on 19,999 targets of 20,000; the one exception lies within $2\times10^{-4}$ of the base axis, where a whole circle of configurations is about to appear and the Jacobian cannot be trusted. It also refuses the plane $y=0$, for a reason that belongs to the half-angle substitution rather than to the solve. A target there is reached with the base at $0$ or $\pi$, $\tan(q_1/2)$ sends the second to infinity, and the quotient at such a pose has dimension two rather than four. Where an arm decouples, the decoupled solver is the one to use.

#### One pose at a time

Orientation cannot be adjoined. A general pose is six parameters, since twelve matrix entries are not independent and a general point of $\mathbb{A}^{12}$ is not a rigid motion at all, and a position, three parameters, is what the parametric path reaches. So there is no parametric solver for a full pose, and none is claimed. Giving up the parameters is what buys orientation back, because with the target a constant of $\mathbb{Q}$ rather than a parameter of $\mathbb{Q}(\boldsymbol{p})$, the twelve equations of a pose are no harder for Buchberger than the three of a position, and `varietas_kinematics` has posed them since the beginning. `urdf_solve` is that path as a command.

It is worth stating what it cost, because the growth was steep: by Buchberger over $\mathbb{Q}$, a chain of unit links took about ten milliseconds at three joints, a sixth of a second at four, nine seconds at five, and had produced nothing after eight minutes at six. Two changes reach six. The pose equations are split at the middle of the chain, the inverse of the second half being again a chain, which gives the same saturated ideal from equations far cheaper to complete. And the basis over $\mathbb{Q}$ is lifted from its F4 images modulo primes, joined by the Chinese remainder theorem, read back by rational reconstruction, and checked over $\mathbb{Q}$ to be a Gröbner basis of an ideal containing the true one; that it is no larger holds with high probability, and `--buchberger` computes it exactly instead. On the industrial arm of the tests a full pose takes 29 ms at five joints against 68 s, and about 8 s at six, with its eight solutions; an arm of the Universal Robots shape, with no spherical wrist, about four. Most of that is the images after the first few, which replay one recorded F4 run rather than compute their own, doing only the reductions that produced an element.

The pose has to be exact, and that is not a formality either. A target assembled by rounding sines and cosines into rationals carries denominators near $2^{52}$, and a run over coefficients that size does not finish. The first attempt at a six-joint pose here failed that way before it failed for any interesting reason. So the target is snapped onto a nearby exact pose by the same quaternion argument the URDF front end uses, and the deviation is reported rather than hidden. Right angles survive that snapping exactly, which is what makes it usable rather than merely defensible.

The last thing worth knowing is that asking for a full pose from an arm with too few joints is not a harmless over-specification. The poses a three-joint arm can strike form a three-dimensional subvariety of a six-dimensional space, so a target moved even slightly off it is unreachable in the strict sense: the ideal becomes the unit ideal and the answer is no configuration at all, rather than a configuration that nearly works. `urdf_solve` says so in those words. Asking such an arm for a position instead returns the four postures it genuinely has: the same four the decoupled generated solver returns, by an entirely different computation, which is the cross-check the two paths give each other.

Factorisation over $\mathbb{Q}$ is done, the decomposition along its factors is done, and so are the irreducible components over $\mathbb{Q}$: each piece is projected to a hypersurface in one more coordinate than its dimension, whose factors are the images of its components, and three skew lines on one cubic surface come back as three though no basis element factors. Components defined only over an extension of $\mathbb{Q}$, as $y^2 = 2x^2$ is two planes over $\mathbb{Q}(\sqrt 2)$, are what is left.

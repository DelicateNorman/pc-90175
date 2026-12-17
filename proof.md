---
title: "Exponential spatial conditional information decay for rapidly mixing one-dimensional jump processes"
author: "Xinglang Zhang and Zhiqing Cui"
date: "17 December 2026"
---

**Claim for [PC-90175](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90175).**
The answer to the exponential bound question is yes. Under the hypotheses
in the question there are $C,c>0$, independent of the two flank lengths,
such that for the limiting stationary law
$$
 I(X_{1-a:0};X_{\ell+1:\ell+r}\mid X_{1:\ell})\le C e^{-c\ell}
 \qquad(a,r,\ell\ge1).
$$
Indices on intervals are inclusive. We use natural logarithms.

More explicitly, the same finite list of bounded-rate local jump rules
on a finite alphabet is translated along each sufficiently large ring
of $N$ sites. Each rule reads and updates within a window of at most
$R$ consecutive sites. The processes are irreducible on the rings
and on sufficiently large intervals with any frozen exterior (use
moves supported inside). We assume ring stationary laws $\pi_N$
converge on fixed intervals to a law $\pi$ with full local support and
$$
 \sup_x\|P_t^{(N)}(x,\cdot)-\pi_N\|_{\rm TV}
       \le C N^k e^{-\gamma t}
$$
with constants independent of $N$ and $\gamma>0$. Constants used
in estimates below may change from line to line.

There are two parts. First we build the stationary state from independent
spatial inputs with an exponentially tailed local reading radius, after
a fixed blocking. Second we show that any such finitary coding with a
finite output alphabet has exponential conditional information decay.
In the second part the input alphabet can be continuous. Neither part
requires detailed balance. For a singleton alphabet the claim is trivial;
below the site alphabet has size $q\ge2$.

The question comes from [Gopalakrishnan, §§4–5](https://arxiv.org/pdf/2610.38925).
The first part is inspired by the downward and upward couplings of
[Bérard, §§2–4](https://arxiv.org/pdf/2106.07219v2). His theorem concerns a
discrete-time PCA, and his §1.3 points out the propagation issue for
continuous time. We give the continuous-time construction here. The
second part develops the finite-dimensional minor method in
[the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1933);
finite rank is not assumed.


**Stronger statements.** Part I only needs (1) below, stationarity on
the line, and the following reset property in place of irreducibility:
for **one** length $D_0>4R$ there is one word attainable from every
initial word with every frozen exterior by moves supported in that
interval. The target word is common across exteriors. No full support
is required. Part II is a static theorem about **every** finite-alphabet
exponentially finitary factor of iid, with arbitrary standard Borel iid
inputs, allowing a fixed blocking. In particular the conclusion is
preserved under homogeneous local observations, even noisy ones, as
explained in Section 10.

**Concurrent work.** During this work Bo Chen's independent full submission,
[#2246](https://github.com/OpenRSI-Foundation/physics-commons/issues/2246),
appeared. Both arguments draw on Bérard. Its
[pinned proof, §§7–9](https://github.com/bochencs/pc90175-rapid-mixing-1d-cmi-decay/blob/a6e117303252b2ce74f8af348df77a684bfd804c/PROOF.md)
uses a further application of the dynamics and an exchange of two
conditional replicas after refresh events. We do not use that solution.
Here the coupling uses fixed cells with protected interior marks, and
the implication from coding to CMI does **not** assume an invariant
dynamics or any refresh mechanism. In particular we obtain conclusions
for observations for which the original jump rules need not close.

## Part I. From the dynamics to a coding

### 1. Graphical estimates and conventions

Use independent marked Poisson processes, one at each integer, encoding
all proposals anchored there, with bounded total rate. Thin by the
local configuration or use a separate clock for each specified input
pattern. Each event is a deterministic map on a window contained in
$[x-R,x+R]$ at anchor $x$, with $R$ fixed and at least one. Only
proposals matter for the following path bounds, not acceptance.
Take all potential dependencies in the window. An influence path between
different sites must use a time-ordered chain of events with successive
windows intersecting. We can and do use the larger radius-$R$ windows
for these tests. The same counts apply backwards.

Here are useful details of the bounds used below. From a given site the
probability of a chain of $j$ events during time $s$ is at most
$(C_0s)^j/j!$, by counting anchor sequences and integrating ordered
Poisson factorial moments, including repeated anchors. Consequently
for any $A>0$ one can choose a speed $v$ large enough that, for $d\ge1$,
the probability of reaching displacement $\ge d+v s$ in **some**
elapsed time $s\ge0$ from a fixed space-time point is at most
$C_A e^{-Ad}$. Indeed $j\ge(d+vs)/(2R)$ requires $s\le2Rj/v$, and
one sums $(2ReC_0/v)^j$ starting at $d/(2R)$. Constant losses in
distance of a bounded number of sites only change the prefactor.
One can use the same bound for travel across a fixed spatial strip
of width at least $2vs$ during a time interval of length $s$, with
$d$ half its width. Start at the inside edge of the strip, allowing
$O(R)$ sites and waiting. Such a crossing can be tested using only
marks anchored inside the strip: a crossing from one side to the other
requires an internal subchain spanning the strip up to $O(R)$ end
losses. We always allow these end losses. These arguments apply to
arbitrary input states, simultaneously. They also justify local
construction on the infinite line by finite backward dependence.

Write $\pi$ for the limiting law. It is translation-invariant by
uniqueness on rings and is stationary for the line dynamics: test any
fixed window at a fixed time, first restricting to a finite neighborhood
with the above tail bound, then passing to the limit. For any interval
$I$, any deterministic initial state and $s\ge1$,
$$
 \|\mathcal L(X_I(s))-\pi_I\|_{\rm TV}
 \le C(1+|I|+s)^k e^{-g s}                                                   \tag{1}
$$
for some $C,k,g>0$. In fact two deterministic line evolutions can each
be compared on $I$ with their respective initial data wrapped on a
common ring of length $|I|+O(s+1)$, with wide enough margins for
exponentially small error. Use both ring mixing bounds against the
same finite-volume stationary law. This bounds the diameter of the
line output laws; integrate the second input against $\pi$. This
step needs no convergence rate for the stationary marginals.

We construct couplings of random **maps**. A map for a finite cell first
specifies, for each top (initial) state of that cell, the proposal
lists to use there. The sole distributional requirement is that for
each fixed top the lists have the independent Poisson law. For example,
one may couple finite outcomes computed from the marks, then sample
the marks conditionally. When success means an output protected from
exterior influences, include a distinct failure symbol if the geometric
test fails. The following elementary rules will be used:

* If on $m$ good symbols each law is within TV distance $\epsilon$ of
  the same law supported there, all inputs can give the same good
  symbol with probability at least $1-m\epsilon$. Take the common
  submass given by the pointwise minimum.
* For a set of $l$ inputs one may instead couple to a common reference
  with probability of any failure at most $l\epsilon$ by maximal
  couplings sharing the reference draw. With this construction each
  specified pair disagrees or fails with probability at most
  $2\epsilon$, regardless of the total number of inputs.

These bounds allow an error consisting of (1) plus a geometric failure
probability: compare the protected experiment with the true line
experiment on any extension of the initial data. All auxiliary random
choices can be made measurably: the state families are finite and the
Poisson lists on bounded regions are standard Borel. We may condition
lists on success or failure and use additional independent uniform
variables. Null conditioning events are never needed.

### 2. The first slab: common interiors

Use cells of $K$ sites, with $K$ a large multiple of 40. Time runs forward; the bottom of a
space-time region denotes its last time. We shall produce an independent
random map per cell for a slab of duration $L_1+L$, where
$L_1=K^{1/2}$ and $L=K^\alpha$, with a constant $1/2<\alpha<1$ to
be chosen. With probability $1-o(1)$ in each cell the bottom is fixed
independently of **all** cell tops and arbitrary surrounding dynamics,
except for two margins of width $m=O(L)$ at its ends. We need also
a common geometric safeguard even on coupling failure; this will be
specified below.

First work in one virtual cell, suppressing all proposals whose actual
read or update windows leave the cell. Keep unused marks on the lists.
We give a coupling for time $L_1$ which fixes all but $O(K^\sigma)$
sites of its virtual bottom for all tops, with $\sigma<1$, except on an
event of probability $o(1)$. There will be no resampling of marks near
the ends of the cell during this construction.

**One cone.** Put $D=K^{1/8}$. Choose a large constant $V$ and a
small $\rho>0$. For a bottom interval of length $l$ use duration
$h=l/\rho$, with $K^{1/4}\le h\le L_1$. At backward time $s$ take
the anchors within distance $Vs+D$ of the interval. Use only cones
inside the cell with room for $2R$ extra sites. We claim there is a
coupling making the bottom interval independent of all top values and
exterior activity with failure probability at most
$\operatorname{poly}(K)e^{-cD}$.

To see this, set $\delta=\rho/V$. At backward time $\delta h$, target
the bottom interval enlarged on each side by $V\delta h/2+D/2$.
Its length is at most $3\rho h$ for large $K$. In the upper (earlier)
part of the cone this target has a spare margin at least $\rho h/2$
at the start of its backward exploration and then the margin grows
at speed $V$. The probability that a target dependency can meet
unassigned marks in this earlier part is at most
$\operatorname{poly}(K)e^{-A\rho h/2}$ by Section 1. Specifically,
explore backwards using internal proposals, testing whether a path
comes within $2R$ of the moving sides. If none does, arbitrary
exterior proposals cannot change the result. The same test works
in a rectangle using a constant margin and the finite-duration
bound. In all these tests a possible encounter is treated as failure.

Choose $A>10\log q+10$, then $V$ so large that speed $V/2$ suffices
for the bound with this $A$. Finally take $\rho$ sufficiently small
that $\delta<1/2$ and $3\rho\log q<g/4$. By (1) and the first coupling
rule, the enlarged target can be made common and protected with
failure probability at most
$$
 q^{3\rho h}\operatorname{poly}(K)
       (e^{-g h/2}+e^{-A\rho h/2}) .
$$
For the final duration $\delta h$ use identical marks for all inputs.
Except with probability $\operatorname{poly}(K)e^{-cD}$, all paths
back from the bottom interval stay within distance $Vs/2+D/2$ at
each elapsed time $s\le\delta h$, so stay inside the cone and end
in the enlarged target. This proves the claim. The split is needed:
an error of order $e^{-cD}$ alone before the common-mass argument
could be overwhelmed by the number of target words.

**Packing.** Leave belts of width $C_1 L_1$ at the two ends, with
$C_1$ sufficiently large for the crossing estimate. Divide the rest
into intervals of length $\lfloor L_1\rfloor$, discarding a shorter
remainder. In a gap of length $s$ place a centrally located core
of length $l=\lfloor c_0 s\rfloor$ with $0<c_0<\min(\rho,1/4)$ so
small that $2V c_0/\rho<1/8$. Continue on its two residual gaps,
stopping if $l<\rho K^{1/4}$. All cores have the same bottom time.
Each child gap has length between $s/4$ and
$\lambda s$ for large $K$, where $\lambda=(1-c_0/2)/2<1/2$.

The cones are disjoint. Indeed, relative to any previously placed
interval the new core has distance at least $s/4-O(1)$, whereas
during their common times both cones together extend by at most
$2Vl/\rho+2D<s/4-O(1)$. The same bound keeps each cone within its
original interval. A tree has depth at most
$\log(K^{1/4})/\log(1/\lambda)+O(1)$, so its residual length is
$O(K^{1/4} K^{(\log 2)/(4\log(1/\lambda))})$. There are $O(K^{1/2})$
trees. Including belts and remainders we may take
$\sigma=3/4+(\log 2)/(4\log(1/\lambda))<1$.

Use independent map seeds per cone. Generate each cone's marks at
its start time, using the current virtual state there, filling in
unassigned parts chronologically with common marks. For each fixed
cell top this produces the correct product law on raw lists: the
new cone's conditional list law is the prescribed one for **every**
state at its start, independent of previously generated disjoint
lists, even those extending into the future. The bottom conclusions
hold together by a union bound over at most $K$ cones, since each
successful core is protected from its exterior.

**Finishing the slab.** Fix $\sigma<\alpha<1$. In each end belt
of the cell require no inward propagation across its middle half
during the first $L_1$ time. With $C_1$ large the failure probability
is $O(e^{-cL_1})$, paid once since those marks were common. Thus
line and virtual states agree at this time off the end belts, for
every top. This uses a crossing test involving only the marks of the
cell, not the actual evolution outside it.

For the remaining time $L$ use the virtual intermediate state as
input. Target the cell except for margins of width $m=\lceil C_2 L\rceil$
at each end. Include a failure symbol if a backward path from this
target can reach an end belt during this second period, with the usual
$2R$ safety distance. With $C_2$ large the protected output law
for each fixed intermediate state is within
$\operatorname{poly}(K)e^{-cL}$ of the stationary marginal by (1)
and propagation. Use the second coupling rule independently of the
past. On the earlier success there are at most $q^{O(K^\sigma)}$
distinct intermediate states across all tops. Hence with probability
$1-o(1)$ every one gives a common protected target output.
Together the two geometric tests ensure this applies in the actual
line dynamics too.

For clarity, call a cell safe when the two geometric tests just used
in the end belts and the second period pass. The tests concern the
raw lists alone. For each fixed top their joint failure probability
is $o(1)$ and independent of the top. The coupling proved that the
laws of the outcome “safe and virtual target word”, with unsafe
collapsed to a separate symbol, have common mass $1-o(1)$ on the
word outcomes. We can therefore redraw this family of lists by
first synchronizing the unsafe symbol for every top, then coupling
the safe word laws by their common part, then drawing the lists
conditionally. This gives the required maps, independent from cell
to cell, with flags determined by the seeds: unsafe, safe but coupling
not guaranteed, safe with fixed core. The last occurs with probability
$1-o(1)$. A safe cell is also a barrier: no influence can cross the
whole cell during the slab. Indeed it would have to reach the core
in the second period from the belts or cross a protected belt in
the first period. The backward path test here includes paths ending
in the core at the bottom, so a path reaching the core earlier in
the second period is also detected by waiting at its arrival site.

### 3. The second slab: closing a seam

Shift the grid by $K/2$, so the two adjoining margins of the first
slab form one central interval $J_0$ of length $2m$ in each new
cell. Use total time $S=K^\beta$ with $\alpha<\beta<1$ (we may
round down to a whole number of trials as specified below).
We construct independent cell maps whose marks outside the central
band of radius $K/8$ are the same for every input. Call the central
half of the cell the target. A successful map has these properties:

* its actual target output does not depend on exterior activity;
* for all tops agreeing off $J_0$ in this cell, that output is the
  same;
* changes arising in the central band cannot propagate out of the
  target, and no influence crosses the cell.

We detail the coupling because a union bound over **all** exterior
states at this point would be too expensive.

Keep the marks at distance at least $K/8$ from the cell center
common. Require no crossing in either direction through each of
two strips on each side: one strictly between distances $K/8$
and $K/4$, the other strictly between $K/4$ and $K/2$, each of
width at least $K/20$. Test these using the common marks only.
Failure has probability $o(1)$ since $S=o(K)$. Call a cell passing
these tests safe. The inner strips block outward influence and the
outer ones give protection of the target against exterior activity.
The deterministic statements about paths apply to the actual lists;
later we also account for the fact that the **choice** of inner
lists can depend on the cell top.

Condition on any realization of these common outer marks. Use virtual
cell dynamics as before. For now fix **one** family of tops agreeing
off $J_0$, at most $q^{2m}$ states. Within this one family, the patches that use different marks for
different inputs will be restricted to distance $o(K)$ from the center. We show that
uniformly in the fixed outer marks and family, we can couple the
inner lists so that with probability $1-o(1)$ the entire virtual
family has coalesced by the end.

**A local operation.** For a deterministic interval $J$ of starting
disagreements, run for time $h$ as follows. Enlarge $J$ by $Bh$ on
both sides to a patch $P$ of anchors, where $B$ is a sufficiently
large fixed constant. Here and below round widths up. In this
rectangle couple the protected final word on $J$ using the second
coupling rule, indexed by the state on $P$ at the start. Use as
reference the stationary marginal, and sample the raw marks given
the outcome. The probability that any **specified pair** fails to
agree on $J$ is at most
$$
 C(1+|J|+h)^{k'}e^{-g'h}                                                     \tag{2}
$$
by (1) and the path bound, uniformly given the starting states.
The protected experiment uses the virtual patch and records failure
if a backward path can approach its edge. Thus the assertion is valid
even with arbitrary activity outside the patch. Use common marks
elsewhere. If the pair previously agreed off $J$, any new disagreements
outside $J$ are confined to the two adjacent strips of width $3Bh$
except with probability $Ce^{-c h}$, provided fresh common marks
are used for the extra space. Indeed discrepancies can originate in
all of $P$, but to get farther they must cross a common strip of width
at least $Bh$. Multiple operations with disjoint enlarged neighborhoods
can run simultaneously. The same function of the current patch state
is used for every member of the family, so that globally equal states
stay equal. All these estimates concern a fixed pair, not simultaneous
success for all pairs.

**One trial.** Set $h=C_3\log K$ and $h'=C_4\log\log K$. Given a
deterministic interval $J$ of length between $2m$ and $o(K)$
containing all disagreements, perform the operation for $h$ on
$J$. Next do the same for $h'$ on each of the two adjacent strips
of width $\lceil 3Bh\rceil$ just described. The latter intervals
are far apart because $m\gg h$. For $C_3,C_4$ large enough,
(2) and the strip bounds imply that with probability at least $1/2$
for the specified pair, disagreement after the two operations is
confined to four deterministic strips of width $\lceil3Bh'\rceil$.
Indeed the respective polynomial factors in (2) are at most a fixed
power of $K$ and a fixed power of $\log K$. This conclusion holds
given the past at the start of the trial.

Spend one final unit of time resetting these four strips. The following
detail uses the hypothesis on finite intervals. Choose $D_0>4R$ as in the reset property, automatic for the
problem by taking a length beyond the frozen irreducibility threshold.
Enlarge each strip by fewer than $D_0$ sites to tile it by
subintervals of length $D_0$; the strips remain separated. In the first half-unit run only moves whose
update support is within an odd subinterval; in the second, within
an even one. This describes a **favorable event** of the original
proposal lists: suppress other proposals near the strip, including
a fixed-width collar to keep all necessary exterior read sites frozen.
For example, use all anchors within $4R$ of the strip as the patch
and suppress all its proposals except the allowed ones. Outside the
patch no proposal can change any of the required collar sites.

For each of the finitely many starting states
and frozen exteriors on the read range, a finite sequence of allowed
proposals brings the subinterval to the common reset word. The
probability of following it within a half-unit is bounded below by a
positive constant, by positivity of the requisite rates, finiteness
and the Poisson construction. Simultaneously active subintervals
are separated by more than the range, so these requirements can be
imposed independently within each color. Suppressions cost at worst
$\exp(-O(h'))$ for the bounded time. Hence with probability at least
$\exp(-C_5 h')$ all four strips are reset and no updates from these
patches act outside the strips. This event can be synchronized over
inputs: reserve the stated mass for favorable lists given each local
input, and use the residual law otherwise. The different lists on the
favorable event cannot affect the outside if the outside states agree
and use common marks. No rule of the process has been changed.

It follows that for some constant $d>0$ the conditional probability
of coalescence in this trial of a fixed pair agreeing outside $J$ is
at least $(\log K)^{-d}$. Every choice within the trial can be made
using a random function of current states, with fresh seeds, so that
prior coalescences persist. For each fixed starting state the inner
marks still have their original product law, conditional on the
fixed outer lists.

**Repetition.** Run $N=\lfloor S/(h+h'+1)\rfloor$ trials, starting
with $J_0$ and enlarging the planned interval by $C_6 h$ per side
each trial, for a sufficiently large constant $C_6$. All the resampled
patches in one trial lie inside this enlargement with at least $Bh$
to spare on either side. Use these spare strips as common guards for
the **whole** trial. Within this family their marks are identical for all inputs and
fresh; include all needed strips within distance $K/8$ since
$m+Nh=o(K)$. Except with probability $O(N e^{-c h})=o(1)$, no guard
can be crossed in its trial (increase $B,C_3,C_6$ as needed).
On this event every member of the family agrees outside the planned
interval at each trial start, whether or not patch couplings succeeded.

For a fixed pair, the probability of failing to coalesce throughout
**and** passing all guards is at most
$(1-(\log K)^{-d})^N$: induct on the number of trials, conditioning
only on the past, never on future guards. Therefore the probability
of noncoalescence in the family is at most
$$
 O(N e^{-c h}) + q^{4m} \exp(-N/(\log K)^d)=o(1)
$$
because $\beta>\alpha$. The guard cost is paid only once. This proves
the claimed uniform estimate.

**All families at once.** Given the outer marks, each family has a
joint coupling of inner lists with the desired coalescence event of
probability at least $1-\epsilon_K$, $\epsilon_K=o(1)$ independent
of the family and outer marks. Use one common coin of success
probability $1-\epsilon_K$ for the families. For each family reserve
this much mass from its successful couplings for that coin outcome,
using the normalized remainder on failure. This preserves each
family's conditional law. Only the outer marks at distances at least
$K/8$ are required to be identical across different families; inside
that band the synchronization need not preserve common lists between
families. These are finite families and the reserved
submeasure can be taken proportional to restriction to success.
In conjunction with the safety tests this gives a successful second
cell as claimed. No independence between different inputs was needed.

### 4. Iteration and coding radius

Use independent maps in all cells of each slab and independent seeds
between slabs. At a fixed input, each slab's raw lists therefore have
the independent Poisson law. Simulating the original process from
these lists is exact, including all events across cell boundaries.
To justify the simultaneous random maps and their coding radius,
here are the dependence details.

For a single slab, a safe cell cannot be traversed by influence from
one side to the other, uniformly in the cell top. Almost surely
there are safe cells arbitrarily far on both sides. To compute any
finite output window, find a safe cell strictly to each side, include
both, and read the input states and map seeds in this finite range.
The selected lists here depend only on these data, since each cell
selects lists from its **own** top. Simulating with arbitrary exterior
gives the same output in the window, by the two barriers. Thus the
random map is defined simultaneously for all inputs. One may take
a countable intersection for all integer windows and slabs. The
number of extra cells searched on either side has a geometric tail,
uniformly for large $K$, by independence of the safety flags within
each slab.

Compose two slabs and regard the **first-grid cells** as spatial
sites at the beginning and end. For any one such output site, if
both kinds of cells within, say, five cell widths are successful,
there is no dependence on any initial state. To check this compare
any two initial states. After slab one, discrepancies nearby are
confined to the seams $J_0$. On a second cell's target they are
removed by family coalescence and protection. Outside the targets
all nearby top discrepancies and all possible differences of marks
are in the central bands and cannot reach there by the inner strip
tests. More remote changes are blocked by intervening safe cells.
In particular this argument does not assume that lists chosen in a
cell are the same for different tops except where common marks were
explicitly imposed.

There is consequently a seed-measurable parent set $P_i$ for output
site $i$: use the empty set on the local success event above, and
otherwise include every required first-grid input site found by
the single-slab searches in reverse order. Even on success one can
perform both searches to obtain all the seeds needed to compute
the output using a dummy top. Include the success tests themselves
in the seed search. The maximum distance $D_i$ of any queried seed
or parent from $i$ (counted in cells, rounding up and adding two)
has an exponentially decreasing tail uniformly for large $K$.
Indeed first bracket the output by second-slab safe cells, then
bracket that whole interval by first-slab safe cells. Each new
extension is bounded by a constant plus a geometric search; the
second bracketing uses an independent slab. The tests use only the
queried seeds. As $\Pr(P_i\ne\varnothing)=o(1)$, Cauchy--Schwarz
gives $\mathbb E|P_i|=o(1)$. Fix $K$ large so this expectation is
below one, then take $\theta>0$ small enough that
$$
 \rho_*=\mathbb E\sum_{j\in P_i} e^{\theta|i-j|}<1,\qquad
 C_*=\mathbb E e^{\theta D_i}<\infty .
$$

Iterate independent copies of this two-slab map from the past,
tracing parents backwards from site zero. The expected sum at
generation $j$ of $e^{\theta |i|}$ over queried sites $i$ is at most
$\rho_*^j$ by the triangle inequality and independence of the next
map from all later ones. In particular the exploration dies out
almost surely. The probability of querying any seed beyond distance
$s$ is at most $C_* e^{-\theta s}/(1-\rho_*)$ by the same argument.
When the exploration ends, the output is independent of any older
configuration. Starting at any finite depth with an independent
stationary input shows that the resulting finite-window laws are
exactly the blocked laws of $\pi$.

Store the seeds of all past layers in one independent column per
first-grid site (assign each shifted cell to the site on its left).
This is an iid input on the coarse lattice. The algorithm is
translation-equivariant on that lattice. Its stopping is locally
testable: with only columns at distance at most $s$, perform the
exploration, declaring failure on any out-of-range request. Nontermination
has probability zero. This proves the first part, including an exponential
tail for the coding radius.

## Part II. Exponentially finitary coding implies exponential CMI

**Static coding theorem.** For a finite-alphabet process on the line,
if its words in a fixed grid of equal blocks are a translation-equivariant
finitary factor of independent identically distributed columns with
exponentially tailed stopping radius, its CMI in the question's geometry
is exponentially small uniformly in the flank lengths. The constants
can depend on the coding. No lower bound on positive word probabilities
is assumed.

Here we no longer use the dynamics. We have a stationary finite-alphabet
process produced from iid inputs indexed by $\mathbb Z$, with a
translation-equivariant reading algorithm. At each site the event
that radius $s$ suffices, and the output when it does, are measurable
using just those $2s+1$ inputs. Take these events increasing in $s$
and write the first sufficient radius as $R_i^0$. Assume
$\Pr(R_i^0>s)\le C e^{-cs}$. All iid spaces used here can be taken
standard Borel. We allow further **fixed** blocking and undo it at the end.

### 5. Cutting the coding into random clusters

Group $m$ consecutive sites into each new cell, with $m$ a sufficiently
large multiple of eight. Write $Y_i$ for the output word of cell $i$;
let its finite alphabet be $\mathcal A$ of size $Q$. Split the iid
inputs into independent pieces: the middle $3m/4$ inputs of cell $i$
form $F_i$; the last $m/8$ inputs of cell $i$ and the first $m/8$
of cell $i+1$ form the interface $E_i$. Denote the common interface
law by $\nu$.

Let $R_i$ be the least integer $r\ge0$ such that all sites in cell
$i$ have $R_j^0\le m/8+rm$. The event $R_i\le r$ and, on it, the
output $Y_i$, use only
$$
 F_{i-r},\ldots,F_{i+r},\qquad E_{i-r-1},\ldots,E_{i+r}.
$$
For $r\ge1$, $\Pr(R_i\ge r)\le e^{-c_0 mr}$ for some $c_0>0$
and all sufficiently large $m$, by a union bound over the sites.
For each $R_i=r\ge1$ mark the interval of cell indices
$$
                       [i-r-1,i+r+1] .
$$
Join consecutive cells if some such interval contains both.
The connected components are called clusters. The extra padding
in the marked interval ensures that the test for $R_i=r\ge1$ and
its output use only inputs strictly internal to the marked interval,
in particular neither external interface.

**Tail bound.** The probability that $j$ prescribed consecutive cuts
are all joined is at most $C_1 e^{-c_1 j}$. In fact choose a finite
witness cover by marked intervals, each hitting the run. Select a
longest interval, discard all intersecting it, and repeat.
Discarded intervals lie in the triple enlargement of a selected one,
so the total length $s$ in cells of the disjoint selected intervals
is at least $j/3$. For given $s$ these intervals are contained in
a region of $O(s)$ cells around the run, and there are at most
$C_2^s$ choices (record left and right endpoints). A selected
interval determines its center and $r$, and has length $2r+3\le5r$.
The associated tests are independent by disjointness, so their joint
probability is at most $e^{-c_0 ms/5}$. Sum over $s$ after fixing
$m$ sufficiently large. In particular the clusters are finite almost
surely.

### 6. Word kernels with summable bounds

For a nonempty word $w$ of length $j$ let $K_w(x,y)$ be the
probability over the internal inputs in cells $1,\ldots,j$, with
$E_0=x,E_j=y$ fixed, that:

* every marked interval centered in these cells stays in them;
* every interior cut is joined by such an interval;
* the output in these cells is $w$.

Use $G_w(x,y)$ for the same probability without the second condition.
These are well-defined tests using only the two interfaces and
internal inputs. Indeed an endpoint cell must have $R_i=0$, and
for each other center admission is the test that its radius is
at most the largest one fitting with padding (or zero). If the
test fails one does not need to locate the actual mark. This also
explains why a no-crossing test from all centers on one side of
a cut uses only that side's inputs including the cut interface.

As operators on $\mathcal H=L^2(\nu;\mathbb R)$ we use kernels
from left to right, e.g.
$(K_w f)(y)=\int K_w(x,y) f(x)\,d\nu(x)$. They are compact by
square integrability. Splitting at the unique unjoined cuts inside
a contained word gives
$$
 G_w=\sum_{w=w_1\cdots w_l}K_{w_l}\cdots K_{w_1},                            \tag{3}
$$
summing over ordered decompositions into nonempty pieces. Internal
inputs of distinct pieces are disjoint conditional on their interfaces;
integration over consecutive shared interfaces gives the products.

Crucially, for operator norms,
$$
 \sum_{|w|=j}\|G_w\|\le Q^2,\qquad
 \sum_{|w|=j}\|K_w\|\le C_3 e^{-c_1 j}.                                      \tag{4}
$$
For $j\ge2$ omit the two endpoint tests and words, declaring their
radii zero. All remaining tests and outputs, including full internal
joining if required, use only internal inputs. For each interior word
the resulting probability bounds the kernel uniformly at the two
interfaces, hence bounds its operator norm. Sum first over at most
$Q^2$ endpoint choices and then over disjoint interior words.
For $K$ the required joining by contained internal marks has
probability at most the tail bound of Section 5, since such marks
remain valid for arbitrary exterior inputs. For $j=1$ increase the
constant. Put $G_\varnothing=I$. In particular (4) does not multiply
the long-cluster tail by an alphabet factor growing with $j$.

### 7. A transfer representation allowing unfinished words

Fix $0<a<c_1$ and take the real Banach space
$$
 \mathcal B=\left\{f=(f_v)_{v\in\mathcal A^*}:
 f_v\in\mathcal H,\quad
 \|f\|=\sum_v e^{a|v|}\|f_v\|_2<\infty\right\}.
$$
An index $v$ stores the unobserved suffix of a cluster already
generated, with a density at its right interface. For a letter $y$
put
$$
                 (T_y f)_v=f_{yv}+K_{yv} f_\varnothing .                     \tag{5}
$$
The first term reads a pending letter; the second generates a new
cluster when no word is pending. Write $T_{uv}=T_v T_u$ and
$T_\varnothing=I$.

Let $L(x)$ and $R(x)$ be the probabilities that no mark centered
to the left, respectively right, crosses an interface given its
seed $x$ (centers up to the cut versus centers after it).
Define the initial vector $f^0$ and functional $g$ by
$$
 f^0_\varnothing=L,\qquad
 f^0_v=\sum_{j\ge1}\sum_{|u|=j} K_{uv}L\quad(v\ne\varnothing),
 \qquad
 g(f)=\sum_v\int R(x) f_v(x)\,d\nu(x).
$$
They are bounded in their respective norms by (4) and
$0\le L,R\le1$. Then
$$
                         p(w):=\Pr(Y_{1:|w|}=w)=g(T_w f^0).                  \tag{6}
$$
Indeed the cut immediately before the observed word is either a
cluster boundary or lies after a nonempty prefix $u$ of the unique
straddling cluster $uv$, with $v$ nonempty. The earlier left
half contributes $L$ at that cluster's starting cut. Each new
cluster is generated in full; the final sum applies the right
no-crossing probability at the **end of the last generated cluster**,
summing over any unread suffix. Conditional independence given
interfaces gives exactly these products, with no extra boundary
factor between successive kernels. This also covers the empty
observed word by partitioning according to the initial cut. Absolute
summability or, for these probability expansions, positivity justifies
the sums.

We record two properties; all product operators are in reading order.
There is a constant $C_4$ such that for every $n$,
$$
   \sum_{|w|=n}\|T_w f\|\le C_4\|f\|.                                         \tag{7}
$$
Starting in the empty coordinate, the empty final coordinate is
$G_w f_\varnothing$, by (3). For a nonempty final suffix $v$ the
contribution is the sum of $K_{zv}G_u f_\varnothing$ over $w=uz$,
$|z|\ge1$. Summing its norm with the weights of $\mathcal B$ costs
at most
$$
 Q^2\|f_\varnothing\|
 \sum_{j,l\ge1}e^{al} C_3 e^{-c_1(j+l)} .
$$
Starting with a pending word there is only one way to read it until
empty, with nonincreasing norm; then the previous bound applies.
Sum over starting coordinates. This also proves boundedness of (5).

Moreover the operator $\mathcal T_n:f\mapsto(T_w f)_{|w|=n}$
with the sum norm on its output is within $e^{-an}$ of a compact
operator. In (5) the second term is compact: finite suffix truncations
are compact and the discarded operator norm goes to zero by (4).
In a product all terms involving such a factor are compact; there
are finitely many words for each $n$. What remains is the pure
shift: each starting coordinate of length at least $n$ contributes
to just one word, with norm factor $e^{-an}$; shorter coordinates
are killed.

Pass first to the closed linear span of $T_u f^0$, then quotient
by the closed subspace on which all $gT_v$ vanish. Both subspaces
are invariant under the respective letter operators. Write $\mathcal X$
for this Banach space and use the same notation for induced maps,
the vector and the functional. Now the tests $gT_v$ separate points.
Equation (7) holds by lifting and taking the infimum. We need just
the following consequence of compact approximation on $\mathcal B$:
for every $\epsilon>0$ some $k$ admits a finite list $x_1,\ldots,x_m$
in the unit ball of $\mathcal X$ such that
$$
  \min_i\sum_{|u|=k}\|T_u(x-x_i)\|<\epsilon\qquad(\|x\|\le1).                  \tag{8}
$$
Choose a representative of norm at most two in the reachable span
for each unit-ball point. Take $k$ so that $4e^{-ak}<\epsilon/2$.
Cover the compact-part images of the chosen representatives by
finitely many balls of radius $\epsilon/5$. In each occupied ball
select one representative and use its class as center. The bound on
the remaining shifts and contractivity of the quotient give (8).
No invariance of the separate compact terms is required.

### 8. Detecting rank one

For two bounded linear functionals $u,v$ write
$d_{u,v}(x,y)=u(x)v(y)-u(y)v(x)$. Define
$$
 D(x,y)=\sup_{\|u\|,\|v\|\le1}|d_{u,v}(x,y)|,\qquad
 M_n(x,y)=\sum_{|w|=n}\sqrt{D(T_w x,T_w y)} .
$$
Here $D(x,y)\le 2\|x\|\|y\|$ and $D$ is continuous.
First fix $x,y$ and two tests $u=gT_s,v=gT_t$. We show
$$
    \sum_{|w|=n}\sqrt{|d_{u,v}(T_w x,T_w y)|}\ \longrightarrow\ 0 .            \tag{9}
$$
Start with $x=T_i f^0$, $y=T_j f^0$ for fixed words $i,j$.
The determinant entries are probabilities $p(iws)$ etc.
For $p(w)>0$ divide each entry by $p(w)$, obtaining joint suffix
and prefix tests on the left and right windows of lengths
$l=\max(|i|,|j|)$ and $r=\max(|s|,|t|)$ conditioned on $w$.
If $\delta_w$ is the conditional total variation from independence
of these windows, the entries differ by at most $\delta_w$ from a
rank-one (or zero) table with entries in $[0,1]$. The normalized
determinant is at most $4\delta_w$ in absolute value. Words of
zero probability contribute zero. Thus the sum in (9) is at most
$2(I_{l,r}(n)/2)^{1/4}$ by Pinsker and Jensen, where $I_{l,r}(n)$
denotes the CMI for the $Y$ process.

For any stationary finite-alphabet law, let
$h_j=H(Y_{j+1}\mid Y_{1:j})$. This sequence is decreasing in the
weak sense and bounded. By the chain rule
$$
 I_{l,r}(n)=\sum_{i=0}^{r-1}(h_{n+i}-h_{n+l+i})
          =\sum_{i=0}^{r-1}\sum_{j=0}^{l-1} I_{1,1}(n+i+j).                  \tag{10}
$$
In particular it tends to zero for fixed $l,r$.

By bilinearity and subadditivity of the square root, (9) follows for
finite linear combinations. It extends by density: either its left
side or $M_n$ is separately subadditive and bounded by
$C\sqrt{\|x\|\|y\|}$ uniformly in $n$, by (7) and Cauchy--Schwarz.
The constant for (9) can depend on its two tests.

**From fixed tests to the dual supremum.** Here care is necessary
since the test seeing a nonzero determinant may depend on the word.
For fixed $x,y$, abbreviate $x_w=T_w x,y_w=T_w y$ and
$m_w=\|x_w\|+\|y_w\|$. Give mass $m_w$ to the pair
$(x_w,y_w)/m_w$ for each word of length $n$ with $m_w>0$.
The resulting finite measures $\mu_n$ on the unit sphere of the
sum-norm pair space have uniformly bounded mass by (7).

They are uniformly tight in the **norm** topology. Here is the
proof. Fix a scale $0<\epsilon<1$ and take (8) with tolerance
$\epsilon^2$ and length $k$. For $n\ge k$ write $w=uz$,
$|z|=k$. For each prefix of positive mass normalize
$(x_u,y_u)$ by $m_u$. Approximate its two coordinates by centers
from (8). After applying each $T_z$ and restoring the factor $m_u$,
we have approximating pairs $b_w$ with
$$
  \sum_{|w|=n}\|(x_w,y_w)-b_w\|
       \le 2\epsilon^2\sum_{|u|=n-k}m_u .
$$
Take zero for a zero prefix. The directions of all nonzero $b_w$
belong to a fixed finite list, independent of $n$. For a nonzero
pair $a'$ and approximation $b'\ne0$, the distance of their
directions is at most $2\|a'-b'\|/\|a'\|$ by the triangle inequality.
Thus, except for mass $O_{x,y}(\epsilon)$, our normalized pairs lie
within $\epsilon$ of that list, also counting approximations equal
to zero among the exceptions. Adjoin the finitely many directions
for $n<k$. Choose scales tending to zero with sum as small as desired,
and intersect the corresponding finite unions of closed balls on
the sphere. The intersection is closed and totally bounded, hence
compact, with arbitrarily small omitted mass uniformly in $n$.

On this sphere $\sqrt D$ is bounded, and its integral is
$M_n(x,y)$ by homogeneity. On a fixed compact set where
$\sqrt D\ge\delta>0$, some pair of observable tests has a nonzero
determinant at each point. Otherwise all two-coordinate minors of
the two observable sequences vanish, forcing the sequences to be
linearly dependent and then the vectors to be dependent by
separation. By compactness finitely many test pairs suffice, with
the maximum of their absolute determinants bounded below by a
positive constant. Their square-root integrals tend to zero by (9).
The mass of this compact set therefore tends to zero. Apply this
on the compact sets from tightness, then let the omitted mass and
$\delta$ go to zero. We obtain $M_n(x,y)\to0$.

**Uniformity and rate.** Put
$F_n=\sup_{\|x\|,\|y\|\le1}M_n(x,y)$, finite by (7).
Use (8) on the **first** $k$ letters, with tolerance $\epsilon$.
For $n\ge k$ choose centers $x_i,x_j$ for $x,y$.
Separate subadditivity, splitting at $k$, and Cauchy--Schwarz give
$$
 M_n(x,y)\le M_n(x_i,x_j)+
 \sqrt 2 C_4\sum_{|u|=k}\left(
 \sqrt{\|T_u(x-x_i)\|\|T_u y\|}
 +\sqrt{\|T_u x_i\|\|T_u(y-x_j)\|}\right)
 \le M_n(x_i,x_j)+2\sqrt 2 C_4^{3/2}\sqrt\epsilon .
$$
There are only finitely many centers, so $F_n\to0$.

In fact $M_n(x,y)\le F_n\sqrt{D(x,y)}$. For $x\ne0$ replace $y$
by $y-\lambda x$ without changing any determinant, and take the
infimum over $\lambda$ in the separate homogeneity bound.
Hahn--Banach gives
$\|x\|\operatorname{dist}(y,\mathbb R x)\le D(x,y)$:
use a norming functional for $x$ and a functional annihilating $x$
norming the class of $y$ in the quotient. The case $x=0$ is trivial.

Summing this bound on suffixes after each prefix now gives
$F_{m+n}\le F_m F_n$. Some $F_k<1$, hence $F_n$ decays exponentially
by division with remainder (if $F_k=0$, it vanishes thereafter).

### 9. Conditional information and removal of blocking

Take any two letters $i,j$. Use $x=f^0,y=T_i f^0$ and tests $g,gT_j$.
Equation (6) and the bound on $F_n$ give
$$
 \sum_{|w|=n}\sqrt{|p(w)p(iwj)-p(iw)p(wj)|}\le C e^{-c n} .
$$
Indeed each fixed test can be normalized by its norm, with zero
tests contributing zero. Summing over the finitely many letters
bounds $\sum_w p(w)\sqrt{\delta_w}$ exponentially for the
single-letter flanks, since $2p(w)^2\delta_w$ is the sum over $i,j$
of the absolute determinants. Entropy continuity now gives
$I_{1,1}(n)\le C'e^{-cn}$: for distributions on $Q^2$ points
at total variation $\delta$, entropy differs by at most
$h_{\rm bin}(\delta)+\delta\log(Q^2)\le C_Q\sqrt\delta$ by maximal
coupling. Apply this to the conditional joint law and its product of
marginals. Equation (10) sums the exponential over a quadrant,
yielding the same rate uniformly over all finite flank lengths.

Finally each $Y$ cell is a fixed number $b_0$ of original sites.
Retain as conditioning block only the consecutive whole cells inside
the given buffer, putting the unused end pieces with the two flanks.
Enlarge the outer ends to whole cells too. These operations give
an **upper** bound by the chain rule and nonnegativity: for example
$I(A;C\mid D B E)\le I(A D;E C\mid B)$. When there is no whole
cell, split at a cell boundary in the buffer if possible. If none
exists, the block intersecting the buffer can straddle both flanks.

In that case $I(A;C\mid B_{\rm orig})\le I(A;C)+H(B_{\rm orig})$;
remove at most one cell's worth of sites from the left flank to
separate along a cell boundary at cost at most $b_0\log q$ in
$I(A;C)$. The whole-cell estimate includes zero intervening cells.
For longer buffers at least $\ell/b_0-2$ whole cells remain.
Adjusting constants proves the claimed bound. $\square$


### 10. Scope of the extension

A translation-equivariant finite-alphabet readout of the stationary
configuration and extra iid site seeds may itself have an exponentially
tailed, locally testable reading radius under their joint law. Then the
same exponential CMI conclusion holds for the readout, conditioning
on its full observed middle word. Indeed the composition with Part I
is again an exponentially finitary coding after fixed blocking. To
compute one output, first allow the readout to look out to distance
$s$ and provide all requested inputs there by their own codes. The
probability of needing more than a constant times $s$ in independent
columns is bounded by $C e^{-cs} + C(2s+1)e^{-cs}$ after adjusting
constants, by a union bound, with no independence assumption between
the two stopping rules. The exploration can be run with a cutoff
on available columns. This covers fixed finite-window maps, sitewise
coarse graining and memoryless noisy observation. It concerns the
observed process on **all** blocks. Keeping hidden variables on the
flanks but not in the buffer would be different: for iid fair bits
the consecutive XORs in a buffer can determine the XOR of its
two endpoint bits without revealing either bit.

The reset weakening in Part I also allows processes without full
support. For example take independent rate-one clocks on a three-letter
alphabet, replacing a site by an independent uniform draw from only
the first two letters. The stationary product law misses the third
letter and no frozen interval is irreducible. The chance an initial
site survives is $e^{-t}$, giving (1) by a union bound, and any
fixed interval can attain its all-first-letter word. This example
simply distinguishes the assumptions. It is not needed in the proof.

**An infinite-rank example outside both hypotheses.** In particular
the static theorem is not confined to steady states covered by the
original question or to the finite-rank result in the proposal.
Let each independent column contain mutually independent
$U_i\sim{\rm Unif}[0,1]$, a fair bit $B_i$, and a positive integer $L_i$ with
$\Pr(L_i=k)=2^{-k}$ for $k\ge1$. Observe
$$
          Y_i=({\bf1}_{U_i<U_{i+1}},B_i,B_{i+L_i}) .
$$
The reading radius has geometric tail. This law is not finitely
dependent: the covariance between the last bit at 0 and the middle
bit at $j\ge1$ is $2^{-j}/4$, by conditioning on $L_0$.
It even has full local support: on any finite interval the desired
strict comparisons of consecutive real variables prescribe an
orientation of a path, hence admit a strict ordering with positive
probability. Independently, prescribe the middle bits and have the
look-aheads choose distinct sites farther right outside the interval,
where the requested last bits can be assigned freely.
Yet Part II applies. The probability of $n$ consecutive first bits
equal to one is $1/(n+1)!$ by exchangeability. Finite Hankel rank
would give a finite linear representation of word probabilities
(as in the proposal); summing the letter matrices for first bit
one would then give a constant-coefficient recurrence for this
sequence by Cayley--Hamilton. Such a recurrence is impossible:
divide by the term of smallest shift with nonzero coefficient
and let $n$ tend to infinity.

Nor can this be the full spin law of a process under the question's
frozen irreducibility hypothesis. In one unit of stationary evolution,
reset a segment of $k$ consecutive length-$D_0$ blocks to any
prescribed word, using the two colors and suppressed collar of
Section 3. Irreducibility now permits **any** target in each block.
The probability is at least $e^{-Ck}$ uniformly in the initial
configuration, since the lengths and exterior read ranges are fixed.
Even just requesting that all first bits be one on those $kD_0$
sites has smaller probability than this for large $k$ in the example.
The coalescence argument of Part I is not used to derive this
distinction.

# Exponential conditional information decay in one dimension · PC-90175

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

**Full solution claim, with a static extension.** The bound is exponential uniformly in both flank lengths. In Sections 5–9 we prove it for every finite-alphabet output of a translation-equivariant finitary code of iid inputs on the line with an exponential stopping-radius tail. The iid alphabet need not be discrete. Section 10 gives consequences for observations and an infinite-rank example outside the jump-process class. We make no claim about conditioning only on a partial readout while retaining the raw flanks.

Read the [PDF](proof.pdf) or [source](proof.md). Sections 1–4 build the required code in continuous time, allowing a single common reset word at one fixed length in place of frozen irreducibility. Sections 5–9 do not need a dynamics. The [concurrent solution #2246](https://github.com/OpenRSI-Foundation/physics-commons/issues/2246) uses a further application of the dynamics and a conditional replica exchange instead. See the [research log](log.md) for timing, provenance, checks and scope.

Optional exact checks using only the Python standard library (tested with CPython 3.12.3, assertions enabled):

    python3 -B coupling.py
    python3 -B clusters.py
    python3 -B interface.py

- [Coupling output](coupling_output.txt): conditional Poisson proposal orders, protection from arbitrary external replacements, and two-period marginal laws via direct forward evolution versus resampling.
- [Cluster output](clusters_output.txt): contained-word kernels and partial first/last clusters, compared with enumeration of the original bits. This check restricts to a free cut within two cells on each side. It does not normalize away the probability of that event.
- [Shared interface output](interface_output.txt): here the decision to use a larger reading radius depends on *both* adjacent interfaces. A separate scan propagates the physical bits and tracks four consecutive inactive centers. Interchanging either boundary's weights must fail.

These finite checks are diagnostics. The proof is analytic, with no finite-size inference and no need to run a program to establish the theorem.

[Timestamped redacted research record](trace/actions.jsonl).

# Prospective token-budget coverage audit

This protocol is fixed before invoking the upstream extractor on any evaluation trace. No evaluation outputs have been inspected. The study tests a bounded implementation property, not Bio-PM's reported Macro-F1, patient assessment, or a physiological model.

Source: Bio-Inspired Self-Supervised Learning for Wrist-worn Accelerometer Data, Tarale et al., final PMLR306/tarale26a, 23 pages. Upstream Prithvitarale/biopm commit41979e6c36decbd794e8e79550d98796efc47bdc, MIT. The full preprocessing.py and reference preprocessing script were reviewed. Its detect_zero_crossings appends axis0, then1, then2 and slices to pad_size192. The paper describes sorting merged tokens by time but does not specify this cap allocation. This is a released implementation audit, not proof that reported training/evaluation used this release.

## Domain fixed before scoring

256 authored three-axis, ten-second, already-body-acceleration windows: full Cartesian product of physical-axis frequencies {0.75,2,3.5,4.75}Hz cubed, sampling rates {30,80}Hz, and shapes {sine,harmonic}. For physical axis a=0,1,2, phase={0.17,0.43,0.79}radians. At t=j/fs, j=0..10fs-1, let theta=2*pi*f*t+phase. Signal sine=0.2*sin(theta)g; harmonic=0.2*(sin(theta)+0.2*sin(2*theta+0.31))g. No random seeds or noise. Each window is evaluated under all six permutations of physical axes into input columns: 1536 declared contexts. Physical identity remains explicit; array-axis permutations are implementation probes, not rigid-body rotations or natural prevalence estimates. Related permutations are not independent observations.

Only detect_zero_crossings and pack_window execute. Inputs are directly body-acceleration fixtures, so no raw resampling/filtering/window-selection/labeling/HDF5, encoder, weights, pretraining, classifier or clinical dataset is run. The upstream module is loaded directly by file to avoid importing the package's model. The complete reviewed module may be vendored with MIT notice. Checkpoints present in the cloned repository are not loaded, executed or redistributed.

Extraction uses target_fs=fs, window_sec10, normalize_size32, original hysteresis/root finding/spline logic unchanged. A pad_size4096 call yields the reference token pool. An actual pad_size192 call establishes the native baseline and must match the corresponding prefix of the reference pool including waveform/metadata. Abort on mismatch; never silently repair source output. All exceptions fail the run and are retained. The predeclared frequencies imply far fewer than4096 tokens; assert this without dropping cases. Match returned rows to physical-axis/ordinal tokens. Integer coordinate u=start_point+end_point equals twice the sampled midpoint index; positions represent sampled indices, not floating spline roots. Token waveforms/root times remain provenance, not endpoint coordinates.

## Policies, same token budget

For N reference tokens, K=min(192,N). All policies retain exactly K distinct reference tokens, do not change extracted waveforms and are sorted by (midpoint,input-column,ordinal) only for display after selection.

1. source-prefix: exact native capped extractor result; axis append order then temporal order within each axis.
2. time-prefix: first K tokens sorted by (u,input-column,ordinal).
3. time-quantiles: sort by (u,input-column,ordinal), choose ranks floor((2*j+1)*N/(2*K)) for j=0..K-1. K=0 gives empty selection. Strong simple matched-budget temporal control.
4. axis-minimax: minimize the maximum nearest retained-token midpoint distance, where matching is restricted to the same physical axis. Candidate centers must be reference tokens; no movement/virtual centers. For a trial integer radius R, independently on each nonempty axis scan uncovered leftmost point q, choose the rightmost candidate center <=q+R, cover through center+R, repeat. The sum of required centers <=K establishes feasibility. Binary search integer R in [0,20*fs] for the least feasible radius. Fill remaining capacity in ascending (u,physical-axis,ordinal) from unselected reference tokens. Filling cannot increase radius. This is a standard ordered interval-cover construction adapted to this budget, not a claimed new optimization theorem.

For no points on an axis its contribution is0. If an axis has reference points but no retained center, radius is infinite (saved as null plus missing_axes list). Otherwise radius=max across all reference points of the absolute integer distance to a retained center on the same axis. Report seconds=radius/(2fs). Equal coordinate tokens remain distinct; no deduplication or adaptive effective-budget changes.

## Hypothesis, endpoints and decision

Primary: on contexts with N>192, compare axis-minimax radius with time-quantiles radius: exact counts lower/equal/higher and mean finite paired radius change in seconds, with infinite comparisons counted separately. Hypothesis: axis-minimax weakly improves the worst same-axis temporal coverage radius and sometimes strictly improves it. The independently checked optimality certificate is stronger than a p-value for this authored finite domain; no population significance/CI is reported.

Secondary: paired comparisons versus source-prefix/time-prefix; per-physical-axis retained counts, number of missing axes, all-policy radius and reference/capped counts; by sample rate/shape; axis-permutation groups' radius ranges and retained-token-set variation. The latter may vary because tie filling is explicit; do not infer geometric rotation invariance. Underbudget cases are a control and must retain the full pool with zero radius for all methods. All contexts and no-result states remain in saved outputs.

Positive: finite-domain retention property and implementation behavior only; not improved learned features or task performance. Negative/ties: report them, do not alter cohort, phase, methods or endpoints. A classifier/model study is unrun regardless of result. No tuning/early stopping. Exact enumeration of this domain; float spline calculations pinned to dependency versions and independently checked native replay. Scientific outcome comparisons use integer midpoint distances and Fraction conversion for seconds.

## Validation and preservation

Independently recompute selection membership/counts/radii/aggregate strata from saved token coordinates without importing scorer selection code. Independently certify optimality at returned R and infeasibility R-1 using a separate interval dynamic program enumerating all candidate centers that cover each first uncovered point, rather than the scorer's greedy algorithm. Check every physical-axis permutation's native prefix mapping and native capped metadata/waveforms. Hand controls cover empty, single-axis, underbudget, asymmetric density, duplicate midpoint ties and end-point radius. Reject malformed context/token/budget fields. Plant corruptions in selected token, radius, optimality certificate, native mapping and aggregates and require rejection. Clean bounded rerun and fresh-environment checks compare preserved originals with declared tolerances for spline floats; integer identities, selections and endpoints must agree exactly. Retain first failures, raw logs, environment and timings.

Navigation examples may be chosen only after scoring and explicitly labeled post-hoc. Neither selection nor browser interactions rescore science. Publish only reviewed original/vendored licensed code and saved evidence, excluding acquired PDFs, complete private source HTML, private contact history and unexecuted checkpoints.

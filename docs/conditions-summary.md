# Summary of the pre-computation conditions documents

This file is an English guide to the conditions documents that the authors committed before each computation in these experiments. The Japanese originals are authoritative; this summary is only a reader's aid and adds nothing to them. Numbers and thresholds are copied from the originals; where a term is unclear, the original term is kept in parentheses. Commit times (UTC) are taken from `gse-commits.tsv`, a table built from the authors' private commit history (column `first_commit_utc`). Sections follow the order of the directory names (upstream experiments included): first the three experiments on public keystroke data that precede the per-writer learning experiments, then the per-writer learning experiments on CoAuthor and CS1, then the synthetic-data sensitivity experiments and the checks that reuse stored results. Several documents have dated addenda; the addenda that were written after earlier results had been seen say so themselves, and this summary notes them.

Common vocabulary. "Stall" (停滞) is a long net-output stop for the writer, not a judgement that the writer is stuck. `theta` is a writer's own 0.99-quantile of inter-key intervals, undefined below 100 intervals. An "onset" is a stall start produced by the replay tool (`gse-replay --features`). `p_stuck` and `ewma_x` are the two output signals of the keystroke estimator; `d_p_stuck` and `d_ewma_x` are their 30 s changes. AUC is the probability that a target-side value exceeds a control-side value (ties 0.5). From the 2026-11-03 experiments on, the estimator's output is quantized into a 26-symbol series (a 5 x 5 grid of bands of `ewma_x` and `ewma_y`, plus one symbol for backspace bursts) and a sequence model predicts the next symbol. "Own fit" (本人) is a model fitted on one writer's training units; "pooled fit" (共通) is fitted on the other writers' units; "r1" is the writer's own first-order Markov chain over symbols. `tau` (τ) is the strength of a prior that pulls the own fit toward the pooled fit (τ = ∞ is the pooled fit itself); the "mode" (最頻値) is the normalized expected counts of the pooled fit, the limit as τ grows. Results are per-writer differences in log-likelihood per symbol (nats/symbol), summarised by median, quartiles and the share of writers on the good side. "Panel" names such as P15, P30, C5 are sets of writers with enough sessions or tasks; `k` is the number of training units. "Selection by others" (他人で選ぶ) means a setting is chosen by the other writers' medians, never the target writer's own values. Raw data and per-writer values stay outside the repository; only aggregates are committed. "Gates" are checks that stop the run: some check the real-data pipeline or reproduce stored values, others are positive controls on synthetic data; "mutations" are deliberately broken code variants that must turn a named control red before the real run.

---

## experiments/20261031-coauthor-pre-request-signal/conditions.md

First commit: 2026-10-31T13:41:17Z.

Purpose. Whether the estimator's output sits closer to the "stuck" side just before a writer asks for a machine-generated suggestion (`suggestion-get`) than at times when no request was made, on CoAuthor (English co-writing, crowd workers). A preliminary basis for a later threshold; it sets no value.

Input. CoAuthor v1.0 (1,447 jsonl files; writer map from two sheets of 829 and 614 rows). Text is discarded in conversion; only single-character inserts, deletes and cursor moves become keystrokes; suggestion-origin insertions are removed. Key releases are synthesized as min(press + 100 ms, next press - 1 ms), with 60 ms and 140 ms as sensitivities.

Rules fixed beforehand.
- Signals: `p_stuck` and `ewma_x` (co-primary, value at the last snapshot at or before T); secondary: a stall onset in (T - 30 s, T], correction rate, count of pauses of 2 s or more.
- Requests count only if at least 60 s after session start, with no suggestion-related event in the previous 60 s and at least one user key in the previous 30 s. P is the pause before the request.
- Controls: matched (primary) = times inside key intervals of length at least P, up to 5 per request; unmatched (reference) = 5 times the number of requests, uniform.
- Decision unit: writers with at least 5 requests; per-writer AUC; bootstrap of the median over writers (2,000 resamples) with 95% and 97.5% intervals. For the matched control and the two primary signals, a 97.5% lower bound above 0.5 = "a signal appears"; interval containing 0.5 = "not visible"; upper bound below 0.5 = "reverse". A median above 0.6 is reported alongside.

Output. Counts first, then AUCs and intervals, then the release-time sensitivity.

Status. Preliminary description. Stated limits: the instructions tie the suggestion key to "being stuck", so requests are close to a self-report; releases are synthetic; no calibration per person; nothing is claimed for Japanese, IME input or the project's own participants.

---

## experiments/20261031-coauthor-pre-request-signal/conditions_round2.md

First commit: 2026-10-31T15:42:50Z.

Purpose. A second analysis of the same data; the first document is not rewritten. Three changes: a within-writer signal, a stall onset based on the writer's own distribution, and a stratum of requests after long pauses with a control matched on the delimiter type.

Rules fixed beforehand.
- Signals: `d_p_stuck(T)` and `d_ewma_x(T)` (co-primary). Secondary: onset within (T - 30 s, T], computed after chaining each writer's sessions in time order with 2,500 ms between them (longer than the 2,000 ms observation gap, shorter than the writer's `theta`); 16 overlapping session pairs are chained anyway, which differs from reality. If both requests and controls have zero onsets the secondary is "undecidable".
- Strata: L (primary) = requests with P of at least 2,000 ms; A = all requests. Delimiter type: the preceding key is a space, enter or sentence punctuation ("delimiter") or not ("mid-word").
- Controls: key intervals longer than P whose start key has the same delimiter type, up to 5 per request, same random seed as before; no unmatched control.
- Decision: per-writer AUC (higher = rising); a writer needs at least 3 requests with controls in stratum L (5 in A); bootstrap of 2,000 with 95% and 97.5% intervals; reading rules as in the first document; under 10 writers in L means "too few writers to judge".

Output. Counts before AUCs; then a check of the instrument (distribution of `p_stuck`, onsets per writer, `theta`).

Status. Second preliminary description. Stratum L is chosen by the length of the pause before the request; whether the writer was stuck is not recorded.

---

## experiments/20261101-klicke-early-stall-trigger/conditions.md

First commit: 2026-11-01T08:10:19Z.

Purpose. An exploration on KLiCKe (argumentative writing, 30 min, one session per writer, no suggestion feature). (1) Primary: if a prompt were fired early in a pause (when it reaches 0.5 or 0.75 times the writer's `theta`), how often per hour would it fire, and what share of firings lead to a stall onset; compared with the current trigger (`p_stuck` >= 0.60 for 30 s). (2) Secondary: replicate the pre-stall test (rise of the estimator's output before a stall vs before a short pause that did not become one).

Input. `WritingTask.zip`, stopped unless its SHA-256 matches; only the keystroke CSVs are read one by one (no text, scores, task prompts or demographics). Mouse-click rows are not keys. Sessions with fewer than 200 presses are dropped. Key mapping is fixed before counting values (alphabetic, numeric, space, enter, tab, punctuation classes, backspace/delete, modifiers, navigation, escape, function, other).

Rules fixed beforehand.
- Clock A (from the last character) fires at u + k * theta(u) for k = 0.5, 0.75; clock B (stall clock) fires at s + k * theta(s) if the net-output condition lasts that long. The current trigger is reproduced without its later caps; it is not fired after 180 s without a key.
- Python re-computations of `theta` and of confirmed onsets must match replay for every case or the run stops. Writers with under 10 min of eligible time are excluded from the primary tally.
- Reported: firings per hour (median, quartiles, 95% interval from 2,000 writer resamples); share of firings leading to a stall; share of stalls preceded by a firing; time from firing to onset; descriptive curves for k from 0.25 to 3.0 in steps of 0.25 and for fixed 2, 5, 10, 15, 20 s.
- Secondary: pooled-pairs AUC replaces the median of per-writer AUCs if fewer than 30 writers qualify; thresholds at the 80th, 90th and 95th control percentiles are shown with measured exceedance rates.

Status. Exploration, no thresholds, not a gate. Stated limits: a stall onset is a long net-output stop, not a judgement of being stuck; English, US adults, crowd workers, browser writing; one session per writer, so `theta` grows within the session.

---

## experiments/20261102-public-data-landscape/conditions.md

First commit: 2026-11-01T15:19:20Z.

Purpose. A descriptive overview (no tests, no thresholds) of KLiCKe and CoAuthor with six items: L1 basic pause and stall rates, L2 level of the estimator's output, L3 events other than characters around stalls, L4 receipt events and resumption, L5 within-writer variation (CoAuthor only), L6 phase within a session.

Input and holdout. KLiCKe (zip hash-checked, plus its stored intermediate; mouse clicks and pastes are read from the CSVs by time only) and CoAuthor (zip hash-checked, writer link by `worker_id` and `session_id` only). 30% of writers per dataset are set aside before any tally (random seed 20261102, and +1 for CoAuthor); only the count and a hash of the list are published, and the run stops if a held-out writer appears in the input. CoAuthor intermediates are built per session, so `theta` is per session.

Rules fixed beforehand.
- Definitions follow the previous experiment; writers with under 10 min of observation are excluded. "Near a machine suggestion" in CoAuthor = within 60 s of a suggestion event or an inserted machine-text event; the main figures use the ordinary stretches, except L4-L6, which use all time. A correction made before any value was seen: key-interval counts include intervals across observation gaps.
- L1: shares of key intervals of 2, 5, 10, 30, 60 and 180 s or more; last `theta`; stall onsets per hour; stall length; stalls with no resumption.
- L3: events in the window before [s - 30 s, t0] and after (t0, resumption).
- L4: receipt events (pastes in KLiCKe; accepted suggestions and multi-character inserts in CoAuthor), share of stalls with one before resumption or within 5 min, and breaks of 180 s or more.
- L5: writers with at least 5 sessions of 5 min or more; between- and within-writer spread and an intraclass share. L6: thirds of each session.

Status. Description. Stated limits: English crowd-worker data; KLiCKe pastes include cut-and-paste inside a document; the estimator is not calibrated on these groups, so level comparisons do not show how many "states" there are.

---

## experiments/20261103-coauthor-per-person/conditions.md

First commit: 2026-11-03T12:56:05Z.

Purpose. A learning curve for per-writer learning on CoAuthor: how a writer's own fitted sequence model compares with a pooled one as the number of training sessions k grows, and how a per-writer logistic model for a proxy label compares with baselines.

Not to be read as. The proxy label (a suggestion request in the next 60 s) is an event of working with a tool, not a cognitive state; learned states are not named; no thresholds, no tests; sessions of about 11 min are not days. An own fit beating the frozen estimator is nearly trivial, so the information is in the comparison with the pooled fit and with the symbol Markov chain.

Rules fixed beforehand.
- Units and panels: writer = person, session = unit (sessions with one observation interval, in time order); the last 5 sessions are the evaluation, training is the k sessions before them. P15 = writers with at least 20 sessions, k in {1, 2, 3, 5, 8, 12, 15}; P30 = at least 35 sessions, k up to 30; a secondary all-writer panel; a grid for the number of labelled sessions m. Seed 20261103.
- Model: 3-state HMM over 26 symbols, MAP-EM (pseudo-counts: emission 0.5, transition 1, initial 1), 5 starting points (the frozen one and 4 random), convergence at 1e-7 per symbol or 500 iterations.
- Opponents: pooled EM, two frozen-engine baselines (F-a, F-b), symbol frequencies (r0) and symbol Markov chain (r1), all +0.5.
- Proxy-label model: L2 logistic (lambda = 1) on three inputs (5 table features, the EM filter, recalibrated `p_stuck`); base-rate baselines; Brier, log loss, AUC, calibration intercept and slope; 2,000 writer resamples.
- Gates and mutations: configuration gates, a check that the display layer reproduces the stored `p_*` columns, synthetic recovery of an HMM, no-leakage checks, a split check. A second version, written after the synthetic control results had been seen but before any real values, reports coverage as a result with only a coarse gate (0.80) and replaces the single-draw negative control with the mean over 20 synthetic draws. The pooled calibration intervals may be narrower than the nominal 95% at this number of writers.

Status. Descriptive; no claim that a state was learned.

---

## experiments/20261104-coauthor-ml-improve/conditions.md

First commit: 2026-11-04T04:25:07Z.

Purpose. Continue the previous experiment on CoAuthor and CS1 2021 by improving the per-writer learning: richer structures, a prior that shrinks toward the pooled fit, and a logistic model shrunk toward pooled coefficients.

Not to be read as. Proxy labels (next-60-s suggestion request; next-60-s accepted lookup in CS1) are tool-use events, not states. Catching up with r1 means predicting a quantized series, not a cognitive structure. Nothing is carried to Japanese, IME or the project's participants.

Rules fixed beforehand.
- Units: CoAuthor sessions (evaluation = last 5) and CS1 2021 tasks (evaluation = last 1; panel C5 = writers with at least 6 tasks, k in {1, 2, 3, 5}). For the EM fits, τ chosen by others is primary and τ chosen on the writer's own time-ordered folds is secondary; for the logistic model it is the reverse: λ is chosen on the writer's own folds (falling back to the λ chosen by others when no fold applies), and the λ chosen by others is secondary.
- EM structures: plain HMM with K in {3, 6, 10} and AR(1)-HMM with K in {1, 2, 3}; MAP-EM whose pseudo-counts are a base plus tau times the pooled expected counts, tau in {0, 100, 1,000, 10,000}; fitting in chunks of 900 symbols; 10 starting points for the pooled fit.
- Logistic: five features; the writer's coefficients are pulled toward pooled coefficients with strength lambda in {0.1, 1, 10, 100, ∞}; baselines are the writer's and the pool's base rates.
- Main metric: within-writer concordance C over (positive, negative) pairs. Cells with fewer than 6 writers hide quartiles and shares (a 5-writer median hits the minimum with probability about 5.8%, 6 writers about 0.9%).
- Compute plan: about 9 hours; the order of cuts was fixed but not used.
- Gates: pipeline checks against earlier intermediates; eighteen synthetic controls (prior limit, leakage, AR vs r1, Simpson-type data); ten mutations that must turn named controls red. Three control definitions (P-AR, P-LAM, P-LINF) were changed after the synthetic controls had been run once, before any real data were seen.

Status. Descriptive. Values are compared with the earlier experiment only roughly, because the pooled set, standardisation and the head of r1 are defined differently.

---

## experiments/20261104-cs1-landscape/conditions.md

First commit: 2026-11-03T23:46:28Z.

Purpose. A descriptive overview (no tests, no decision thresholds) applying the earlier overview's items L1-L6 to the CS1 keystroke dataset (introductory programming course, English, Python). Not data from the authors' own participants.

Input. CS1 2019 (Dataverse v5.2) and 2021 (v7.0) `keystrokes.csv`, each stopped unless its SHA-256 matches (2019: `b54d8cf5...7955`; 2021: `950a587b...22b6`). Inserted text is used by length only; deleted text, run output, source locations and clipboard contents are not read. Single-character keys are read in memory only to assign a category.

Rules fixed before per-writer and per-task counts, time intervals and lengths were seen. The column names, the counts per event type and the format of the key-name values had already been seen, as the document records.
- Unit: writer = `SubjectID`; task = (subject, assignment). A task is cut into work blocks wherever adjacent events are 1,800,000 ms (30 min) or more apart. Blocks are replayed separately and merged per task, so `theta` grows within a task. Blocks with fewer than 2 presses are dropped.
- Conversion tables for 2019 (browser IDE, no completion, no navigation keys) and 2021 (PyCharm, completion, auto-closing brackets) were fixed before counts; multi-character insertions and edits without a key name go to an event table (`multi-insert`, `auto-edit`); pastes, runs and switches are events. In 2021 `X-Attention` lock-out and ON/OFF rows are read as a prompt and an answer (an inference).
- Holdout: 30% of writers per version (random seed 20261104, +1 for 2021); count and hash only; the run stops if any held-out writer appears.
- Definitions: the 2021 "near a prompt" split is used for headline numbers; writers under 10 min are excluded; per-writer values by median and quartiles.
- Items: L1 and L2 as before; L3 events near stalls; L4 receipt events (`paste`, and `multi-insert` in 2021); L5 task-level variation (at least 5 tasks with defined `theta` and 5 min); L6 task thirds; descriptive unit counts.

Output. Aggregates only.

Status. Description. Stated limits: one US university, English coursework; blocks are an estimate; the estimator is not calibrated on this group; 2021 `paste` cannot separate outside pastes from cut-and-paste in the same file.

---

## experiments/20261104-timeseries-tau-extend/conditions.md

First commit: 2026-11-04T13:57:04Z.

Purpose. Extend the grid of the prior strength `tau` and test a two-step form. (a) Does adding τ up to 10^6 and τ = ∞ resolve the sticking of selected τ at the top of the old grid? (b) Is the own fit's failure to reach the pooled fit due to the grid end or to a small writer-specific structure? (c) Choosing the pooled structure by others and then adding a small own step: how does the own gain change with k, for a weak (hmm3) and strong (ar1-ar3) structure? No labels are used; only one-step-ahead log-likelihood.

Changes from the previous experiment (everything else is as there).
- Structures: hmm3 and AR(1)-HMM K in {1, 2, 3}.
- tau grid: {0, 100, 1,000, 10,000, 30,000, 100,000, 300,000, 1,000,000, ∞}; τ = ∞ means no fitting, the pooled parameters excluding the writer.
- Two-step rows: (structure, tau) pairs (4 x 9 = 36) chosen jointly by the other writers' median of own minus r1; a variant picks the structure by others and tau by the writer's own folds (k of 3 or more).
- Extra opponent: pooled minus r1 per structure; training and evaluation symbol counts are reported.
- No logistic part. Random streams are kept so that overlapping cells must reproduce the earlier values.

Gates. A reproduction gate requires overlapping cells to equal the previous summary to relative 1e-9 (an off-cell means the code changed wrongly). New controls: τ = ∞ equals the pooled evaluation exactly; parameter distance shrinks with τ; the joint choice ignores the target writer; subset reproduction. Mutations m11-m15. An amendment before real data changed the limit test of the τ control (the pooled fit includes the base pseudo-counts, so the mode differs from it by a floor).

Compute. About 1 h 40 min estimated; the grid is not changed mid-run.

Status. The result is descriptive and is not used to decide whether a time-series model is adopted.

---

## experiments/20261106-tau-mode-candidate/conditions.md

First commit: 2026-11-06T09:01:38Z.

Purpose. Split the small own-minus-pooled differences at large tau into a part due to the writer's own records (a = own(τ) minus mode) and a part due to the difference between the mode and the pooled parameters (b = mode minus pooled), per writer, so a + b = own minus pooled. In particular: does the CoAuthor AR result (10^6 slightly above ∞) and the negative CS1 differences fall under form 1, 2 or 3 below?

Rules fixed beforehand.
- Mode = normalize(expected counts of the pooled fit excluding the writer); rows with sum 0 get a uniform 1/26; nothing is fitted. It is added only to fixed-τ rows and as a new opponent (`mode_same`); the choice rows are unchanged.
- If the mode gives a zero probability to an observed symbol, the writer's value is -∞ (and +∞ for own minus mode), kept in medians and quartiles; interval method is flagged when infinities appear; NaN stops the run.
- Reading forms (no thresholds): form 1 (mode side): |a| < |b| at 10^6 and b has the sign of own minus pooled; form 2 (own side): |a| > |b|, a > 0 and good-side share above 0.5; form 3: mixed; form 4: whether a falls toward 0 from 10^5 to 10^6; form 5: cells with ±∞ medians are not read by forms 1-2. Medians of a and b are never added.
- An amendment before real data adds a secondary tally over writers whose mode is finite, after a synthetic positive control went red (the mode was -∞ for most synthetic writers).

Gates. Reproduction of the earlier summary (every leaf, relative 1e-9); controls for mode construction, limits, a + b = c, ±∞ handling, interval with infinities, mode not entering selection, identical earlier fits, exact saving; mutations m16-m27.

Status. A descriptive decomposition; it is not used to decide whether a time-series model is adopted.

---

## experiments/20261107-structure-deficit-test/conditions.md

First commit: 2026-11-06T15:50:07Z.

Purpose. Test a hypothesis from the earlier experiment: that an own fit beat the pooled fit because a 3-state HMM cannot carry strong dependence on the previous symbol, and the own fit partly compensated. Part 1 (deficit is the cause): remove the dependence by shuffling symbol order within each series; does the own gain disappear, given that the number of parameters does not change? Part 2 (not person-specific): does another writer's own fit also beat the pooled fit on this writer?

Rules fixed beforehand.
- Quantization q in {3, 5, 7} (symbols q^2 + 1 = 10, 26, 50), same formula as the engine; 6 conditions (q x original or shuffled). Shuffling is uniform within each series, with a separate random stream, applied to training, evaluation, pooled and r1 alike.
- Structures: hmm3, hmm6, hmm10, ar1-ar3; tau grid as before; panels P15 (k in {1, 5, 15}), P30 (k = 30), C5 (k in {1, 5}); main cells are three CoAuthor cells, CS1 read separately.
- Quantities per writer: G = own (τ chosen by others) minus pooled; G0 = own at τ = 0 minus pooled; D = r1 minus pooled (the deficit); S0 = median over other writers of their τ = 0 own fit evaluated on this writer minus pooled (using τ = 0 only, so this writer's records cannot leak through the pooled fit). A later amendment uses the random-start solution for S0 and G0.
- Reading forms (cut points 1/2 and 1/10 only choose wording): part 1 "disappears" if for all three q the deficit D drops, G_o > 0 and G_p < G_o/2; "does not follow" if any q has D drop but G_p >= G_o; part 2 "wins for others too" if S0 > 0 and S0 > G0/10 for all three q. Forms A, A', B, C combine them; they are named only if all three main cells agree. Rank correlation across structures is descriptive only.

Gates. Reproduce earlier summaries for the unshuffled 26-symbol condition; a quantization gate; shuffle, width, D, other-writer and leakage controls; two synthetic form controls (strong dependence, strong person differences); mutations m31-m39.

Compute. About 10.7 hours (upper about 16 hours).

Status. Hypothesis test of a reading, stated to hold only for these two datasets, three quantizations and six structures.

---

## experiments/20261107-unsmoothed-residual-check/conditions.md

First commit: 2026-11-06T17:31:05Z.

Purpose. (a) Do the direction and size of two earlier results (the weak structure's own fit beats the pooled fit; the weak structure's own fit loses to r1 while the two-step choice beats r1) survive when the exponential smoothing of the symbolizer and the overlap of 30 s windows are removed? (b) How much dependence do the fitted models (pooled, own, two-step, r1) leave in one-step-ahead pseudo-residuals?

Series. o = the current symbols; u = symbols from the pre-smoothing values (same 5 x 5 grid formula; backspace burst symbol kept); n = u thinned to rows exactly 30 s x j after the series start (non-overlapping windows). n is not "all dependence removed"; its size is not compared with o or u.

Rules fixed beforehand.
- Panels: CoAuthor P15 with k in {1, 5, 15}, CS1 C5 with k in {1, 5}; main cells P15 k = 5 and 15, C5 k = 5. Structures, tau grid and random streams as in the earlier experiment.
- Pseudo-residuals: the predictive distribution is folded onto the x band and y band margins, randomized (shared uniform draws across models), mapped to normal scores (zx, zy); symbol-25 steps are missing; autocorrelation at lags 1-10 per writer (lag 1 is the one read); a secondary lag-1 value over pressed-window steps.
- Reading words (cut at 1/2 only fixes wording): for u, "remains" if same direction and |u| >= |o|/2, "shrinks" if smaller, "reversed" if opposite; for n only "same direction" or "reversed". A word is used only if the three main cells agree. For residuals: "AR carries it" if |r1(AR pooled)| < |r1(hmm3 pooled)| for both zx and zy; "AR still leaves it" if also |r1(AR pooled)| >= |r1(r1)|. A zero residual is not "the model is right".
- Amendments before real data fix tie wording and missing-cell wording.

Gates. Reproduce the earlier summary for o; a bit-exact check that the symbolizer reproduces the stored rows; controls for raw-value recovery, thinning, residual calibration and misspecification, shared draws, saved-parameter round trip; mutations m41-m51; pinned code hashes.

Status. Descriptive robustness check. The series are run in the order n, o, u; if the reproduction check on o fails, u is not run.

---

## experiments/20261110-per-person-sensitivity/conditions.md

First commit: 2026-11-10T01:46:00Z (addenda dated 2026-11-10 and 2026-11-11; the last was written after the first 27 replicates had been seen, as the document states).

Purpose. On synthetic data only, how sensitive is the selection procedure (structure and τ chosen by others, τ = ∞ allowed)? (a) Dose: does a planted per-writer difference of known size produce a positive own-minus-pooled result, and what is the smallest size picked up? (b) Null: how large is the positive remainder when nothing is planted? (c) Structure: a true structure outside the candidates (K = 5). (d) Distribution: only a quarter of writers differ.

Not to be read as an estimate of real writers' differences; one data-generating design (AR(1)-HMM with the transition rows mixed with a per-writer draw), not claimed to represent real data.

Rules fixed beforehand.
- Generation: shared parameters m0 per true K (diagonal 0.97; C rows mixed toward a sticky unit row); per-writer C = (1 - λ) C0 + λ D_w with D_w ~ Dirichlet(2 C0). The planted size is the gain g* in nats/symbol, g* in {0, 1e-3, 3e-3, 1e-2, 3e-2}; λ is calibrated by bisection on 40 writers x 20,000 symbols to within +-10%.
- Shapes: CoAuthor-like (17 writers x 20 sessions of 600-700 symbols, 26 shared-only writers, evaluation last 5) and CS1-like (23 writers x 6 tasks, 8 shared-only, evaluation last 1).
- Replicates: 20 CoAuthor and 7 CS1; later 6 more CS1 replicates (seed 1 at the four nonzero levels, seeds 3 and 4 at the null), giving 2 seeds per level and 5 null seeds (addendum of 2026-11-11, with the reading fixed before the new results).
- Reading: U = largest median among null seeds; a level is "picked up" if every seed has median above U and good-side share at least 0.8; the sensitivity floor is the smallest picked-up level above which all levels are picked up; "rises" if the seed-mean median does not decrease with the level. Cases for carrying the result into the write-up are prewritten.
- Time rule: cut order fixed if the estimate exceeds 24 hours.

Gates. Hash checks of the code, zero-plant equality, mean of D_w, calibration, group labels, split, small recovery, shared random draws; mutations v1-v6.

Status. Sensitivity description; limits as above.

---

## experiments/20261111-mode-in-selection/conditions.md

First commit: 2026-11-11T01:40:10Z.

Purpose. The own-minus-pooled remainder contains the difference between the mode and the pooled parameters. Put the mode itself (a smoothed pooled fit using none of the writer's data) both as a comparison column and among the candidates chosen by others, and see how the main table changes. No fitting is rerun: the per-writer values stored by the mode experiment are read after being checked to reproduce that experiment's summary.

Rules fixed beforehand.
- Candidate order: ∞, mode, 10^6, 3 x 10^5, ... , 0, with ties going to the earlier one. Two-step rows add the mode as a τ value (value = mode minus r1); τ-by-others rows use mode minus pooled. Selection uses the other writers' medians, never the writer's own. Rows that use the writer's own folds (τ by own folds, the two-step row with structure by others and τ by own folds, and K by own folds) are unchanged.
- Opponent columns: r1, pooled, mode. A writer who chose the mode has own minus mode exactly 0; one who chose ∞ has own minus pooled exactly 0. Rows without the mode are shown alongside as "before".
- Per cell: counts of chosen (structure, τ) regions (∞, mode, top finite end 10^6, inside the grid, bottom end 0).
- Reading forms (no thresholds), main cell CoAuthor P15, k = 1 to 15: form M (the mode is chosen for more than half the writers in more than half the k), form S (finite τ chosen for most writers and own-minus-mode median positive with good-side share above 0.5 in more than half the k), form N (finite τ but own does not beat the mode), otherwise values are listed. ∞ chosen by most writers is counted as exactly 0 and left out of the forms.

Gates. Reproduction of the earlier summary; old-order equality; candidate and order controls; zero-column exactness; ±∞ handling; mutations n1-n4.

Status. Descriptive. The mode-based reading is limited to these data and not carried to design decisions.

---

## experiments/20261111-objective-and-pause/conditions.md

First commit: 2026-11-11T13:28:59Z.

Purpose. (1) The selection objective (median over other writers of own minus chain) does not choose by predictive quality and rarely selects the mode; does the earlier finding (a chosen own fit does not beat the mode on the 15-session panel) depend on this objective? (2) What share of the evaluated symbols are seconds with no key press in the preceding 30 s window (pauses)?

Rules fixed beforehand.
- Replace the median objective by the mean over other writers (equal weights; the order then equals the order of the others' mean per-symbol log-likelihood). A single -∞ among the others makes a candidate -∞, and it is chosen only if all are. The main row uses the candidates of the previous experiment (with the mode); a secondary row removes the mode from the candidates. The median-objective values are shown in a column.
- Same panels, opponents and cells as the previous experiment; additionally mode minus pooled per structure.
- Pause share: per writer, the share of evaluation symbols whose pressed-window flag is 0; per panel, the pooled share and the per-writer median, quartiles, minimum, maximum and count. Reproduction gates check the stored values, the previous summary, the evaluation symbol counts and the code hashes.
- Reading forms (same as the previous experiment): N, M, S, or no form. Mode-minus-pooled and the pause share are values only.

Gates. A synthetic case where mean and median disagree; target-writer independence; -∞ handling; equality with the median selection when switched back; mutations o1-o3. Output files are written with LF line endings.

Status. A sensitivity to the selection objective; the mean objective is not "the correct objective".

---

## experiments/20261111-sensitivity-mode-decomposition/conditions.md

First commit: 2026-11-11T01:40:10Z.

Purpose. Apply the a/b/c decomposition (own minus mode, mode minus pooled, own minus pooled) to the synthetic sensitivity data. With nothing planted, does the decomposition return form 1? With planted differences of known size, does it return form 2 (own side), and from what size? That is, what size of difference is absent when the real-data decomposition gave form 1?

Rules fixed beforehand.
- Targets: the 20 CoAuthor-like replicates of the sensitivity experiment (13 dose, 5 structure, 2 distribution); CS1 replicates are excluded because the real CS1 two-step choice selected τ = ∞ for everyone (a = -b). k in {1, 5, 15}, main cells k = 5 and 15. All-symbol quantity only (pressed flags are all 1 in synthetic data).
- Computation: rebuild the synthetic writers, pooled fits and the mode (no new random draws, no own fits; own values are read from the stored replicates; the rebuilt pooled evaluations and planted gains must equal the stored ones bit for bit, and the rebuilt main median must equal the stored one). Rows: two-step choice (main) and τ = 10^6 of ar1-ar3 (secondary); a, b and c are per-writer differences; finite-mode-only tallies are added.
- Reading forms from the mode experiment, read on medians: form 1 |a| < |b| with b having the sign of c; form 2 |a| > |b|, a > 0, good-side share above 0.5; form 3 otherwise; form 5 for infinite medians (read on the finite subset, which needs at least 4 writers). Cells where more than half chose ∞ are not read. A level is "form 2" if both its seeds are; N1 = all 5 null seeds give form 1; the discrimination floor D is the smallest form-2 level above which all are form 2.
- Prewritten actions: keep, weaken or drop the claim that the real-data remainder is not read as an own gain, depending on N1 and D (k = 15 main, k = 5 added).

Gates. Hash checks, zero-probability evaluation equals the standard evaluation, mode uses the pooled fit excluding the writer, ±∞, a + b = c, selection ignores the target writer; mutations u1-u5.

Status. Synthetic only; stated limits as in the sensitivity experiment.

---

## experiments/20261112-selection-split-and-smoothing/conditions.md

First commit: 2026-11-11T15:20:12Z (last commit 2026-11-20T07:08:33Z). The document has four dated addenda: before the real run (2026-11-12), a symmetric version added after the first results had been seen (2026-11-12), a control and chosen-τ report (2026-11-19) and a swap control with a first-symbol check (2026-11-20); the first is an amendment made before any real data were seen, and each of the other three states that it was decided after earlier results had been seen.

Purpose. No fitting of own models is rerun for A; B refits only the pooled fits. A: the choice is made on other writers' medians, but the writers reported were also used in the choice; splitting writers into a choosing half and a reporting half, how much of the remainder is optimism of selection? B1: does choosing the base pseudo-count of the pooled fit (multiplier α in {0.03, 0.1, 0.3, 1, 3}) by others change the remainder when the resulting pooled fit is used as opponent and as the τ = ∞ candidate? B2: choosing the constant added to the own chain (β in {0.01, 0.03, 0.1, 0.3, 0.5, 1, 2}) by others.

Rules fixed beforehand.
- Rows: the two-step choice and τ by others per structure; panels P15 (17 writers), P30 (9), C5 (23).
- A: 1,000 random splits of each panel (about half and half), both directions (2,000 pairs); honest value h (chosen on S, reported on R), same-half value i, optimism o = i - h; P30 values only listed.
- B1 (CoAuthor): refit the pooled fits per multiplier, α chosen by others per writer and structure; the first reproduction gate is α = 1.
- Reading forms: A and B1 are read by the majority of the seven k of P15 ("remains", "shrinks", "vanishes"; B1 also "1x"); B2 "chain finding remains" requires every k in both P15 and C5, and a single failing cell means "changes". Writing actions are prewritten.
- Addenda: a symmetric version refits the own fits with the same multiplier (ar3 only; the multiplier chosen for all 17 writers was the grid's lower end 0.03); a control compares the remainder with a mode-based control (mode at multiplier 0.03 minus pooled) and reports the chosen τ and weight N/(N + τ); a swap control replaces the writer's k units with another writer's k units under the same prior and the same τ; a second check removes the first symbol of each evaluation series. Reading words "exceeds / ties / falls short" and "carries / partly / does not carry" and "remains / shrinks / vanishes" are fixed in advance.

Gates. Split, selection independence, hand-computed h/i/o, floor, scaling of the prior, equality with earlier pooled fits, reproduction gates against stored values; mutations s1-s10, y1-y5, z1-z5, f1-f9.

Status. A series of checks of how much of a small remainder is selection optimism or prior smoothing; limits (grid lower end, ar3 only, no synthetic verification of the symmetric comparison, added after results) are prescribed for the write-up.

---

## experiments/20261112-sensitivity-ten-seeds/conditions.md

First commit: 2026-11-11T15:20:12Z.

Purpose. With only 2 seeds per level, the sensitivity experiment could not state a detection rate or false-alarm rate. Raise the dose-axis (CoAuthor-like, true K = 3) to 10 seeds per level, add 10 more null seeds, and output the detection rate and false-alarm rate of its rule.

Rules fixed beforehand.
- Replicates (55): null levels g* = 0 with seeds 0-4 (threshold) and 5-14 (false alarms); levels 1e-3, 3e-3, 1e-2, 3e-2 with seeds 0-9. Numbers 0-12 are rerun on a second machine so that all 55 use the same machine and versions; their values on the first machine are only compared. λ values are those of the sensitivity experiment's calibration, not recalibrated.
- Rule: U = largest median of null seeds 0-4; a replicate is detected if its median exceeds U and its good-side share is at least 0.8; FA = share of seeds 5-14 detected; DR(g) = share of seeds 0-9 detected at a level; L80 = smallest level with DR of at least 0.8 above which all levels have at least 0.8 (or "none"). Listed only: level medians, recovery ratio, null medians, how many null seeds exceed the real-data range, the old rule on seeds 0-1.
- Write-up actions are prewritten, including for FA above 0.2 ("detection no higher than FA cannot be told from a false alarm") and for no L80.
- Time rule: first-replicate time x 55; above 24 hours, cuts in a fixed order (false-alarm null seeds reduced to 5-9, then planted seeds 8-9 dropped, then 6-7).

Gates. Hash checks, plan equality with the old plan for numbers 0-12 and non-overlap of new numbers 33-74, rule hand-counted, null-detection pairing; mutations e1-e8; a machine-difference record (not a gate).

Status. Detection and false-alarm rates for this generator, this record length and this rule; not a general limit of the procedure; CS1 is not extended.

---

## experiments/20261113-null-from-shared/conditions.md

First commit: 2026-11-13T07:10:46Z.

Purpose. The earlier synthetic null does not reproduce how smoothing acts on real data (the mode beats the pooled fit on real data, but loses on the synthetic one), so a real-data "detection" was not read as detection. Here the true generator is the real pooled fit itself (CoAuthor, ar3, at one prior multiplier chosen so that the mode beats it), and the same rule is applied. The document states that it was added after earlier results (post hoc). Does the real-data remainder then satisfy the rule?

Rules fixed beforehand.
- Data handling: only the pooled fit over all CoAuthor writers (excluding evaluation units) is taken from real data; its parameters (4 multipliers: 1, 0.3, 0.1, 0.03) stay outside the repository and only a hash and aggregates from synthetic data are committed. All synthetic writers share the same m0; heterogeneity enters only through the planted difference.
- Gate: for each multiplier, synthetic zero-difference data (3 gate seeds 100-102, 17 writers) give b = mode minus pooled; the chosen multiplier is the one whose 3-seed median of b is positive for all seeds and closest in log ratio to a real-data b quoted in the earlier experiment; if no multiplier qualifies the run stops and the write-up is unchanged.
- Replicates: the same 55-row plan as the ten-seed experiment, same random streams, λ recalibrated for the chosen m0 (g* in {1e-3, 3e-3, 1e-2, 3e-2}).
- Rule: as in the ten-seed experiment (U', FA', DR', L80'); usable only if FA' is at most 0.2 (2 of 10 seeds); the real-data remainder (median and good-side share, k = 5 and 15) is judged by the same detection formula.
- Readings: G0 gate stop; R1 both k usable and detected; R2 usable and not detected; R3 mixed or unusable; each with a prewritten wording. Recovery ratio is not used to compare planted and returned sizes.

Gates. Code hashes, plan equality, the shape and normalisation of m0 (K = 3, row sums 1 within 1e-9), that the passed m0 is used, sparse-row draws, b hand-checked, selection cases, the real remainder values, reading cases, smoke run; mutations n1-n8. Addendum (before the main run): further hash and write-safety checks.

Status. One synthetic design with no writer heterogeneity in the null; not an estimate of real writers' differences.

---

## experiments/20261122-per-person-weight-eye/conditions.md

First commit: 2026-11-22T13:35:37Z.

Purpose. The manuscript looked for per-writer differences through predictive scores (own table minus shared table). On synthetic data only, this document asks how far a count in the parameter space of one-state 26 x 26 transition tables ("the eye", 目) picks up planted differences: is a writer's training units (A) closer to the same writer's evaluation units (B) than other writers' A, with the manuscript's split and amounts of data? Real data are not read at this stage.

Rules fixed beforehand.
- Tables: adjacent-symbol transitions are counted per sequence. The shared table S is built once per replicate from all writers' units (panel B excluded) with 0.5 added. A writer's table is (N + m S) / (row sum + m), m = 26, not tuned. Gapped cells put g units between A and B (CoAuthor k = 5, g = 5, 10; CS1 k = 1, g = 1, 4).
- Measures: E1 cross-likelihood, E2 weighted correlation of log deviations from S, E3 row-wise Jensen-Shannon divergence. AUC_v is the share of other writers w with s(w to v) < s(v to v) (ties 0.5); the panel quantity T is its mean, compared in integers.
- Null: B labels are permuted 2,000 times; p = (1 + #{W_sigma >= W}) / 2,001; a replicate is "detected" at p <= 0.05. SEED 2026112201 keys the permutations and the strands added here.
- Strands: two nulls (the earlier sensitivity generator, and the one built from shared data in `20261113-null-from-shared`); dose 1e-3 to 3e-2; distribution (3e-2 in 5 of 17 panel writers); structure (true K = 5); and strands added here (wobble, drift with rho = 0, 0.5, 0.9, amount per writer, stacked no difference). No-difference strands have 1,000 replicates, other stages 500, in a selection set and a separate report set of seeds.
- Selection (D5), selection set, CoAuthor k = 5: a measure is admitted only with at most 68 detected of 1,000 in each of 7 no-difference strands; dropped if its power at 3e-2 under the second null is below 0.8; the rest keep only measures within 0.03 of the best, stage by stage (first-null 3e-3, 1e-2, distribution), then E1 > E2 > E3.
- Cell gates (D6), report set: for the chosen measure, and separately for E1, 55 gates, each at most 73 detected of 1,000 under no difference. A red gate for the chosen measure stops the run before real data; a red E1 gate only keeps E1 off real data. A gapped cell detecting above 0.069 under drift (rho = 0.5 or 0.9) is read only as "does not separate stable difference from drift".
- Reporting: power and false positives with Monte Carlo SEs; a writer-level rule on the gain G_v; a table beside the manuscript's rates; for each of 12 stages where the manuscript's rate was below 0.8, one fixed sentence ("picked up" at 0.8 + 2 SE or more, "did not" below 0.8 - 2 SE, else "borderline").
- Not meant: a limit of the eye in general; an estimate of real individual differences. Differences are planted only in transition rows, and the generator is expected to favour a one-state table.

Gates. Checks V1 (P-HASH, P-HAND, P-UNIF, P-NULL, P-STAT, P-XMACH, P-POS) and mutations w1 to w6 that must turn named checks red, before the main computation; then the cell gates. The chance that a correct implementation stops by accident is put at about 13%, revised to about 20% by addendum 1.

Status. Committed before the code and the results. Addendum 1 (before code, 2026-11-23) fills items left open. Addendum 2 (before the main computation, 2026-11-23) adds checks of AUC_v, rank-1 and G_v against an independent naive implementation. Addendum 3 (2026-11-25), written before the synthetic main results existed, fixes that the real-data result enters the manuscript only if all 55 gates pass and at least one of the 12 readings is "picked up"; otherwise only a one-sentence limitation and one supplementary section. It replaces the opening statement that the work is not added to the manuscript. The real-data reading criteria (D7) are left to an addendum written after the synthetic results and before the real data.

---

## experiments/20261126-per-person-weight-eye-v2/conditions.md

First commit: 2026-11-25T16:02:54Z.

Purpose. A second version of the "eye" (目): in a one-state 26 x 26 transition table, are a writer's training units (A) closer to the same writer's evaluation units (B) than other writers' A? The first version (`experiments/20261122-per-person-weight-eye/`) stopped at its gates: two gates of its chosen measure (E3) were red because writers differ in amount of record, which sharpened both A and B tables and broke the label-swap null. This is the first version's "changed-definition version": exploratory, not used for a confirmatory claim, with all first-version failures reported. It was designed after seeing the first version's results and two synthetic-only explorations; neither real dataset (CoAuthor, CS1) had been read in any version.

Rules fixed beforehand (changes only; all else as in the first version and its addenda 1-2).
- Equalising the amount. In each cell, each panel writer's A transition counts (and B counts, separately) are thinned without replacement (multivariate hypergeometric) to the smallest writer total in the panel. S and the row occupancy pi are not thinned. Equalised tables are used for all measures, the swap null and the writer-level gain; unequalised tables are not computed. Thinning has its own random stream.
- Seeds. New ranges (selection set from 10000, report set from 12000; controls and D9 moved too). Strands, stages, counts and cells are unchanged.
- New deterministic control P-EQ (red means an implementation error): after thinning, totals equal the minimum, no count exceeds its original, the smallest writer is unchanged, a larger writer changes, own tables follow the formula (within 1e-12), the same key gives the same thinning, S and pi are unchanged. Mutation w7 (no thinning) must turn P-EQ red.
- Use in the manuscript (replacing the first version's addendum 3). Real-data results enter the supplement, as a pre-committed exploratory analysis, only if all 55 gates of the chosen measure pass and at least one of the 12 synthetic-stage readings is "picked up"; the text must say that the first version stopped at its gates and that this version was made after its results. Otherwise the first version's limitation sentence and supplementary section only add that this version also stopped (or did not pick up).
- Stated limit. Thinning discards data of writers with more records. With amounts spread 0.2-5 times in synthetic CS1, power dropped, so equal-amount CS1 power overestimates real CS1 power.

Gates. As in the first version (55 gates on no-difference runs; run order unchanged). Real-data reading rules are deferred to an addendum written after this version's synthetic results and before real data.

Addendum 1 (2026-11-27). It states that it was written after this version's synthetic report-set results were seen and before real data were read in any version; its freezing commit, shown by hash and the host's push record, is the freeze before reading. The chosen measure is E1 (cross-likelihood), whose 55 gates passed; E2 and E3 are not computed on real data. Contents:
- Data and cells: the 15-session CoAuthor panel (17 writers) and the five-assignment CS1 panel (23 writers); the 30% held-out writers are neither read nor put into S or pi. Nine cells: CoAuthor k = 1, 5, 15 and k = 5 with g = 5, 10; CS1 k = 1, 5 and k = 1 with g = 1, 4.
- Verdict per cell: "picked up" (p <= 0.05 at the first thinning draw), "not picked up", or "could not be computed", each with fixed wording; uncorrected p, no sentence that writers "differ". A frequency-only baseline, 20 further thinning draws and Holm-corrected p are descriptive only. Because all four gapped E1 cells exceeded the drift criterion, no cell separates stable difference from drift.
- A contrast with the manuscript's results on the same records, worded so that neither refutes or supports the other.
- Writer level: the synthetic threshold c (negative in all nine cells) is used unchanged, and the verdict is renamed "G_v exceeded c"; cells whose thinned totals lie outside the synthetic range are flagged.
- For CS1, synthetic detection fractions at amounts matched to the real spread are listed; non-detection does not bound the size of a real difference.

Status. Exploratory. The synthetic values describe this generator only, not real writers' differences.

---

## experiments/20261127-window-overlap-dose/conditions.md

First commit: 2026-11-27T07:54:35Z (the 7th version, the frozen one, is dated 2026-11-28; later changes are listed under Status).

Purpose. The manuscript guesses, unchecked, that overlapping windows make consecutive inputs dependent and that a shared model missing that dependence makes a per-person fit look good. The earlier unsmoothed check saw only the ends (u, 29/30 overlap; n, non-overlapping, about one thirtieth of the symbols), so step and number of symbols could not be told apart. Here the step is 1, 5, 10, 15 or 30 s (CoAuthor only). (a) Main question, decides the type: against the shrinkage of the gain G (per-person HMM minus shared HMM) at non-overlapping windows, how much difference remains when the number of symbols is matched by a contiguous stretch at step 1? (b) At which step does the per-person HMM change from losing to the writer's own first-order chain to beating it (border for recommendation (1); no type)? (c) The same gain with the structure fixed to the three-state AR-HMM (descriptive only).

Columns. A: grid at step s (s = 1 is u; s = 30 is n). C: contiguous step-1 stretch with as many symbols as A, starting at floor((L - n_A)/2), no random draw. C': starting at one or three quarters of L - n_A. B: all s phases (descriptive only). The step's components (window overlap, prediction horizon, time covered) are not separated, and equal numbers of symbols do not carry equal independent information (C30 is about 22 rows, shorter than one 30 s window).

Rules fixed beforehand.
- Otherwise as the earlier unsmoothed experiment (seed 2026110401, structures, tau grid, EM, rows, opponents); its code is loaded unchanged, pinned by SHA-256, with only the column loader replaced.
- Nats per symbol; medians of per-writer paired differences on the m writers with G in every A and C column (m < 12: "fewer than 12 writers with all values"). shrink_G(s) = median of G_A1 - G_As; stay_G(s) = median of G_Cs - G_As; phi(s) = stay_G(s) / shrink_G(s), only if shrink_G(s) > 0, no lower bound on the denominator.
- Construction check first (lag-1 mutual information minus that of shuffled symbols): in A, positive at step 1, at most half of that at step 30, and non-increasing in 3 or more of 4 adjacent pairs; in C, positive and larger than A at 3 or more of 4 steps. Otherwise the type is "off" (外れ).
- G word per cell, first match wins: m < 12; shrink_G(30) <= 0; phi(30) > 1.5; "the gap stayed" if phi(30) >= 1/2 and stay_G(s) > 0 at 3 or more of 4 steps; "shrank about as much" if |phi(30)| < 1/4; "shrank more" if phi(30) <= -1/4; otherwise no pattern. Both cells (k = 5, 15) must agree. Types: 1 = gap stayed; 2 = shrank about as much; 3 = shrank more (2 and 3 read only as "the prediction was not supported"); otherwise no type. The cut points are wording cuts, not tests.
- The English sentences, hedging parentheticals and wording limits (no causal words, no extension to CS1 or other symbolizations, the two cells are not independent replications) are fixed in the document.
- Border s*: the shortest grid step whose column-A median C2a (per-person HMM minus own chain) is positive in both cells, with all longer steps positive in both and no shorter step positive in both.

Gates. Pinned code hashes; input checks; reproduction of the earlier u and n summaries to relative 1e-9; row-count checks; synthetic controls and mutations (m61-m83). If reproduction fails, everything is rerun on the earlier experiment's machine and the first results are not used; if it fails there too, or another gate fails, the computation stops.

Status. The author had seen the known ends (steps 1 and 30, CoAuthor and CS1) before setting the steps, quantities and cut points and before restricting to CoAuthor; this is disclosed. Fixed before code and real data: the 7th version (frozen after internal review rounds 1-6) and two addenda of 2026-11-28 (decisions 10 and 11: readings of ambiguous wording, stronger control conditions, timing; steps, columns, quantities, words, types and sentences unchanged). Added after the real-data input check stopped, before any fit (decision 12, researcher's choice, a deviation): 147 row-time gaps in 139 of 875 units were exactly 2,000 ms (one missing row; about 0.025% of 588,227 rows), so gaps of 1,000 or 2,000 ms are now accepted. Added after the result was read: an 8th version (2026-11-30, a deviation) changing only where the prespecified sentences sit in the manuscript and the sentence order in the border paragraph; wording, rules, types and decision table unchanged.

---

## experiments/20261130-gain-source/conditions.md

First commit: 2026-11-30T08:20:35Z.

Purpose. The manuscript reads most of the per-person gain (CoAuthor 15-session panel, 17 writers: median of the per-person 3-state HMM, τ chosen by others, minus the shared one fitted without that writer, per symbol; 0.18814... at k = 5, 0.16493... at k = 15) as a product of the shared model being weak. This document sets it beside two other sizes. (F) The shared HMM's emissions are tilted, without refitting, so that its symbol frequencies match the writer's training frequencies shrunk toward the shared model's (τ chosen by others); φ is the median tilted gain over the median per-person gain, both against the same shared model. (S) Synthetic writers from one generator (the second null's m0): stored N (no difference) and W (stable per-writer differences); new P (per-session differences carried over about ten sessions) and I (per-session differences not carried over, unusable by a per-person fit; the control). S asks by how many times the planted size the gain for W and P exceeds that for I. Both checks are post hoc. The generator plants at most about 0.057 nats per symbol, so S does not ask whether the real gain is reached.

Rules fixed beforehand.
- Expectations are written first and not used for reading (none for F); departures go in supplement S16.
- Not to be read as real writers' differences, a decomposition of the per-person gain, or evidence for or against the manuscript's claims. No tests.
- Real per-writer values and shared-model parameters stay outside the repository; aggregates over fewer than 6 writers are withheld; m0 is identified by SHA-256 and its values are neither inspected nor committed.
- F: the refitted shared model must match stored per-writer values to relative 1e-9 (P-REPRO); medians recomputed from stored per-writer values must match the stored gain to 1e-12 (P-G3). The tilt is solved by iteration (1e-10 or 10,000 steps); one unsolvable tilt stops F, and the solver is not then changed.
- S: within a seed and planted size, W, P and I share all random streams except the per-unit redraw of the difference; with carry-over probability 1 the new code must reproduce a stored W replicate to 1e-12 (P-REPRO-W). Carry-over probability: P 0.9, I 0. Forty new replicates (P and I, planted sizes 1e-2 and 3e-2, ten seeds); five seeds if the first replicate's time times forty exceeds 24 hours.
- Main quantity (planted size 3e-2, per k): per seed, (median over writers of the gain for W or P minus that for I) / planted size; U is the median over seeds (lower medians).
- Words (first match) for U: at least 3, "at least three times the planted size"; 1 to under 3, "one to three times"; above 0, "less than the planted size"; otherwise "not above the non-persisting differences". For φ: "not comparable" if the median per-person gain is not positive; else bands at 1, 1/2 and 1/10, "a zero median gain" at 0, "a median loss against the shared model" below 0. Differing k give "<word> at k = 5 and <word> at k = 15".
- Flags in S16 (one fixed sentence in the text): "most writers were given the largest shrinkage" (half or more chose τ = 10^6 or ∞); "not stable across seeds" (fewer than 8 of 10 seeds, or 4 of 5, in the median's band).
- The manuscript edits, including gate-stop wording, are fixed in English, with limits of 400 words for the two new paragraphs, 70 for other additions.

Gates. Hashes (P-PIN); stored code and replicates (P-SAME, P-NULL); carry-over and streams on a fake m0 (P-PERSIST, P-STREAM); reproduction (P-REPRO-W, P-REPRO, P-G3); tilt (P-TILT, P-TILTRUN). Mutations n1-n12 must each turn a named gate red. P-PIN stops everything; other failures stop F or S separately, and only environment or code errors may be fixed (an unsolvable real-data tilt is not). F's values stay hidden until S finishes or stops.

Status. Version 6, frozen, dated 2026-11-30; it replaces versions 1-5 after five internal review rounds (major three times, then minor twice). Conditions, reading rules and manuscript sentences were committed before computation. Synthetic results hold only for this generator and procedure.

---

## experiments/20261217-paper3-empirical-bayes-shrinkage/conditions.md

First commit: 2026-12-17T03:36:26Z.

Purpose. A post hoc check, added after an internal review round. In the manuscript the own fit's prior pseudo-counts are "base pseudo-counts + τ · S̄" (S̄: expected counts per symbol of the shared model fitted without writer w), and τ is chosen by the other writers' predictions. This document keeps the same prior family but estimates τ from the marginal likelihood of the writers' training units (empirical Bayes: a multilevel model with Dirichlet random effects on every parameter row, centred on the shared model). It asks, for the CoAuthor 15-session panel (17 writers) at k = 5 and 15: (a) what own fit minus same-structure shared fit, and own fit minus r1, become; (b) where the estimated τ lies, beside the chosen τ; (c) whether three statements of the manuscript still hold (the per-person 3-state HMM beats the same-structure shared HMM; it loses to r1 for every writer; the remainder with the stronger structure is less than one thirtieth of the gain).

Rules fixed beforehand.
- The estimated τ and the remainder are not read as the size of differences between writers (they are pooling strengths within a model family and depend on symbolization and structure). No tests; the 30 in the reading rules only checks the manuscript's number and is not a threshold of a meaningful difference. Rows, grid and reading rules are not changed after results are seen. No expectations are written.
- Inputs are checked against the same manifest as the τ-extension experiment (SHA-256 e0163f1b…); any mismatch stops the run. Per-writer values and fits stay outside the repository; only aggregates are committed.
- Refit of the earlier procedure (`20261104-timeseries-tau-extend`, its five modules loaded by SHA-256) for CoAuthor only; gate P-REPRO: medians, quartiles, counts, shares and chosen-value counts of every k of the 15-session panel must match the stored summary to 1e-7 (chosen counts exactly), or the run stops.
- Model: θ_{w,r} ~ Dirichlet(base_r + 1 + τ · S̄_{−w,r}) for each row r (π, A, B for HMMs; π, A, H, C for AR(1)-HMMs), rows independent, base as in the main analysis (α = 1); structures hmm3, ar1, ar2, ar3.
- Marginal likelihood: the variational lower bound F_v(τ) of each writer's k training units (same chunks as the own fit), by variational Bayes EM (MacKay 1997; Beal 2003, chapter 3), stopping when the gain per symbol is below 1e-7 or after 500 steps, from two starting points (the shared fit without v and v's τ = 0 fit; the larger F is kept). Grid: τ = 0 and 10^(j/4), j = 4 … 28 (26 values, 10 to 10^7); estimates at the ends are counted and the grid is not widened.
- Main estimate: one τ̂ per structure and cell, maximizing Σ F_v(τ) over all 17 writers (target included, training units only); ties go to the larger τ. Secondary: the sum without the target writer. Two-stage: the structure s* maximizing Σ F_v(τ̂_s) (ties to fewer free parameters).
- Predictions: main, the manuscript's MAP-EM estimator with τ̂ (only τ changed); secondary 1, the variational posterior mean at τ̂; secondary 2, MAP-EM at the τ̂ without the target; reference, MAP-EM at τ = 10^7.
- Quantity as in the manuscript: mean log-likelihood per symbol of one-step-ahead prediction on the five evaluation sessions. Rows: EB-hmm3, EB-ar3, EB-ar1 and EB-two-stage, each against the same-structure shared fit and r1, beside the refitted rows of the earlier procedure. Aggregates: medians, quartiles (inverted_cdf), share above zero, counts, 95% percentile intervals of the median from 2,000 writer resamples with values fixed. R_EB = median(EB-hmm3 − shared hmm3) / median(EB-two-stage − shared s*), a ratio of medians of differences against two different shared models, like the manuscript's ratio.
- Reading rules per cell (main rows): L1, the gain is "still above" or "not above" zero; L2, the share of writers with EB-hmm3 − r1 above zero is 0 ("loses for every writer"), at most 0.5 ("loses for most writers") or above 0.5 ("wins for most writers"); L3, the remainder is not positive, or R_EB > 30 ("still less than one thirtieth of the gain"), or R_EB ≤ 30 (stated). The manuscript sentence is fixed in English with blanks for the numbers; secondary rows go to the supplement and do not change the main reading.

Gates (synthetic only, before the real data). V1, for ar1 the bound equals the exact marginal likelihood within 1e-6; V2, for a 2-state HMM on two sequences of length 6 the bound does not exceed the exact value found by enumerating state paths; V3, the bound never decreases by more than 1e-9 per symbol; V4, recovery of a planted τ (17 synthetic writers, ar1 with τ* of 300 and 10^4 within a factor of 3.2; hmm3 with τ* = 3,000 within a factor of 10); V5, the bound and the own fit never use evaluation units. Mutations e1-e4 must each turn a named gate red.

Status. One version, committed before the code and the computation. Place: one Windows computer (Python 3.11.9, numpy 2.4.6, scipy 1.17.1); the earlier procedure ran on another computer with numpy 2.4.4.

---

## experiments/20261217-paper3-ratio-same-smoothing/conditions.md

First commit: 2026-12-17T05:37:58Z.

Purpose. A post hoc check, added after an internal review round; the numbers of the earlier manuscript are not changed and this is a new computation. The manuscript sets the gain (per-person hmm3 minus shared hmm3, at the main fixed base smoothing, multiplier α = 1) beside the symmetric remainder (ar3, refitted with α = 0.03 on both sides), so the ratio of about 56 and 32 at k = 5 and 15 compares differences at two different smoothings and has no interval. This document asks: (a) the hmm3 gain when both the per-person and the shared fits use α = 0.03; (b) its ratio to the symmetric remainder at the same smoothing, with an interval from resampling writers jointly.

Rules fixed beforehand.
- The ratio is not read as the size of differences between writers or as a test of whether per-person models are needed; it remains a ratio of medians of differences against two different shared models. No tests; 30 and 10 only check the manuscript's words ("over thirtyfold", "an order of magnitude") and are not thresholds of a meaningful difference. Rows, grid and reading rules are not changed after results are seen. No expectations are written.
- Inputs are checked against the same manifest as the τ-extension experiment; per-writer values stay outside the repository and only aggregates are committed. Separate seed 2026121702 for the intervals; the fits reuse seed 2026110401.
- Code of the symmetric refit (`20261112-selection-split-and-smoothing`: `sym.py`, `compute.py`, `ab.py`, `pinned4.py`) is loaded, not copied, and checked by SHA-256; `pinned4.py` checks the code and summary of `20261106-tau-mode-candidate`.
- Refits (15-session panel, 17 writers, k = 5 and 15): shared fits for hmm3 at α = 1 (gate only), hmm3 at α = 0.03 and ar3 at α = 0.03, each then refitted without writer w; per-person fits redrawn with the same random-number order as the earlier code, fitting only the structures and k needed. τ over the earlier eight finite values (0 to 10^6) and ∞ (the shared fit without w).
- Quantities (all symbols): gain G_α, with τ chosen by the other writers' median of per-person minus shared; remainder Rs (main, the two-stage symmetric choice of the earlier symmetric refit, ar3 at α = 0.03, the quantity the manuscript calls the remainder); remainder Rt (secondary, τ chosen on others against the shared fit).
- Ratios per k: main ρ = median(G_0.03) / median(Rs); secondary ρ_t = median(G_0.03) / median(Rt); reference ρ_mix = median(G_1) / median(Rs) (the manuscript's present ratio, to give it an interval). Intervals: 2,000 joint resamples of the 17 writers (numerator and denominator from the same indices, choices and values fixed), 2.5% and 97.5% points (inverted_cdf); a resample with a non-positive denominator median counts as +∞ or −∞ and the counts are given.
- Reading rules per k for ρ with lower interval end L: median(G_0.03) ≤ 0, "the same-structure gain is not positive when both sides use α = 0.03" (no ratio words); L ≥ 30, "over thirtyfold even at the same smoothing"; 10 ≤ L < 30, "more than an order of magnitude at the same smoothing (the lower end is below 30)"; L < 10, "the interval of the ratio at the same smoothing goes below 10" (point ratio and interval only). The headline word is the weaker of the two k. ρ_t and ρ_mix are listed and do not change the reading. The manuscript sentence is fixed in English with blanks for the numbers.

Gates. Synthetic (before the real data): P-HASH; P-REPLAY, P-REPLAY-SYM and P-REPLAY03 (the redrawn per-person fits reproduce the earlier code bit for bit, and α = 0.03 differs from α = 1); P-EXCL (the shared fit without w reproduces the earlier symmetric code); P-SELW (changing w's own values does not change w's τ); P-RATIO (hand examples: a constant ratio of 40 gives 40 at both ends; an all-zero denominator gives +∞ throughout; joint differs from separate resampling; the four reading words). Mutations z1-z5 must each turn a named gate red. Real data (in the main run; a failure stops before any aggregate and only the largest difference and the number of failed keys are written): P-REPRO-HMM1 (the α = 1 gain reproduces the stored summary of `20261106-tau-mode-candidate` to 1e-7, chosen τ counts exactly) and P-REPRO-SYM03 (Rs, Rt and own − r1 reproduce the stored symmetric summary to 1e-7, chosen regions exactly); 17 writers, the same panel writers at both k, and the number of input units are checked.

Status. One version, committed before the code. Place: one Windows computer (Python 3.11.9, numpy 2.4.6, scipy 1.17.1); the earlier mode and symmetric runs used another computer with numpy 2.4.4. Planned run time about one hour; stop and report if over three hours.

---

## experiments/20261223-paper3-ub-cross-day/conditions.md

First commit: 2026-12-23T13:31:44Z.

Purpose. A post hoc check that repeats two findings of the manuscript on other records: the UB keystroke dataset (Sun, Çeker and Upadhyaya, 2016), in which each writer gave three sessions about 28 days apart, each with a transcription task (copy, task 0) and a free-typing task (free, task 1); in one group (baseline) the keyboard stays the same, in the other (rotation) it changes each session. Q1 (finding 2): does the per-person hmm3 lose to the writer's own first-order Markov chain (r1) for nearly every writer? Q2 (finding 1): is the same-structure gain (hmm3, τ chosen on other writers, minus the same-structure shared fit) much larger than the remainder after structure and τ are chosen jointly on other writers? Q3: how the gain, the remainder and the difference from r1 appear with 28 days between training and evaluation and, in rotation, a different keyboard; numbers only. The procedure of the manuscript (the D3 rows of `20261104-timeseries-tau-extend` and the symmetric refit of `20261112-selection-split-and-smoothing`) is not changed; only data, units, panels and readings are added.

Not read. As in the manuscript: no thresholds and no tests (the reading rules below assign descriptive words only), no names for EM states. The difference between baseline and rotation is not read as an effect of the keyboard (different writers, about 50 per group, more than one keyboard pair). The free task mixes two survey questions, a scene description and everyday work (e-mail and web) in one file, so its values are not read as composition only. Links to quality scores are not measured.

Data (U1). Input `UB_keystroke_dataset.zip` with a fixed SHA-256 (a one-character copying error in the first version was corrected before the data were symbolized; see the changes below), unpacked outside the repository. Before symbolization, `scripts/holdout.py` sets aside 30% of the writers with the seed (22 of baseline 001–075 and 22 of rotation 076–148); their files are not symbolized or read; only the SHA-256 of the list is recorded. Disclosure: before the draw, on 2026-12-23, all 148 writers' files were read only to check their form (row shape, key names, numbers and time ranges of presses, modifier counts); no symbols or likelihoods were computed. The adapter (`scripts/ub_adapter.py`, in the form of the kit's adapters) maps one file to (t0, presses): only KeyDown rows are presses (KeyUp only tracks held modifiers; auto-repeat KeyDowns count as presses); time is the row time minus the file's first row time (integer ms), t0 the first press. Key names map to the kit's categories (letters, digits with Shift as punctuation, keypad digits, space, enter, tab, backspace, delete, comma and period as sentence punctuation, and so on); a non-modifier key pressed while Ctrl, Alt or Win is held becomes "other". The kit's `symbolizer.py` is used unchanged. Gate P-UB (after symbolization, before computation): no unknown key name, no time reversal, symbols are integers 0 to 25, rows on the one-second grid; the adapter self-test passes.

Units and panels (U2). Person = UB user; unit = one file (session × task), each an independent series. Four main panels: task (copy, free) × group (same = baseline, rot = rotation), each with all writers not set aside (about 53 each). Evaluation: each writer's session-2 unit of the same task. Training: k = 1 (session 1) and k = 2 (sessions 0 and 1). Shared fit without w: the same task's session 0 and 1 units of all other writers not set aside, both groups; session 2 is never in a shared fit. Choices "on other writers" use the writers of w's panel and k. τ and K chosen by the writer's own cross-validation are not computed (too few folds at k ≤ 2).

Models and rows (U3, unchanged from the earlier procedure). Structures hmm3, ar1, ar2, ar3; τ grid {0, 10^2, 10^3, 10^4, 3×10^4, 10^5, 3×10^5, 10^6, ∞}. Rows: nine fixed-τ rows, τ chosen on other writers per structure, two-stage on other writers (36 pairs chosen jointly). Comparisons: r1 (+0.5), the same-structure shared fit without w, the K = 3 shared fit; differences per writer. Secondary: the symmetric refit with base smoothing multiplier α ∈ {0.03, 0.1, 0.3, 1, 3} chosen on other writers; remainder (sym) = own minus shared at the same α. Quantity: mean log-likelihood per symbol of one-step-ahead prediction on the evaluation unit (all symbols main; symbols whose window has a press secondary).

Main quantities and reading rules (U4, fixed before the computation). In each of 8 cells (4 panels × k ∈ {1, 2}): G (gain) = hmm3 with τ on other writers minus the same-structure shared fit; R (remainder) = two-stage on other writers minus the shared fit of the chosen structure; Rs = remainder of the symmetric refit; C (cheap check) = own hmm3 minus r1, and two-stage minus r1. Each with the writers' median, quartiles, share on the good side, n and the interval of the median (as in the τ-extension experiment).
- Q1 "replicated": median of hmm3 − r1 below 0 and share of negative writers at least 0.8; "not replicated": median at least 0 or share below 0.5; otherwise "partial".
- Q2 "replicated": median G above 0, median G at least 10 × max(median R, 0), and the same with Rs; "not replicated": median G at most 0 (no gain, written as "no basis for the comparison"), or median G below 3 × max(median R, 0); otherwise "partial".
- Panel word: the word of both cells if k = 1 and k = 2 agree, otherwise "splits by k". Q3: numbers only.

Release (U5, by the data-use agreement). Only aggregates (medians, quartiles, shares, counts, intervals) are committed; no per-writer values, per-writer figures or writer numbers in the repository, supplement or archive; quartiles but not the smallest or largest value. Per-writer values stay outside the repository and are not opened. Key sequences, text and symbol series are not sent to external language models; free-typing text is not reconstructed or quoted.

Place (U6). One Windows computer (git-bash, Python 3.11.9, numpy 2.4.6, 16 logical cores); random numbers drawn from the seed in the same pattern as the τ-extension experiment. If the run exceeds the estimate, the grid is not changed during the run.

Gates (synthetic only, before the real data). The controls of the τ-extension experiment that apply to the computed rows and the controls of the symmetric refit, plus P-UBMAP (adapter mapping on every branch of the key table; mutations m-ub1, Shift ignored, and m-ub2, KeyUp counted as a press), P-UBSPLIT (evaluation only session 2, k = 1 only session 1, k = 2 sessions 0 and 1, no session 2 and no w in a shared fit; m-ub3) and P-UBHOLD (no file of a set-aside writer reaches symbolization, the list fixed by the seed, 22 per group; m-ub4). Mutation gate as in the τ-extension experiment.

Changes after the conditions, before the real data were symbolized (2026-12-25, appended to the original). (1) The SHA-256 of the archive was corrected (a copying error in one character; size and file date match the earlier record). (2) Readings of points the text left open: the symmetric τ is chosen by the main two-stage symmetric row and Rs = own(τ*) − shared(α*); when α* differs between writers, the panel is refitted at every chosen α and w's τ choice uses the other writers' values at w's α*; α* is chosen by the same quantity as in the symmetric refit; "rows every second" in P-UB means rows on the one-second grid from t0 and strictly increasing (gaps over one second are counted, not gated); F-b is not a comparison; controls that apply only to folds or to the earlier experiment are dropped. (3) The third condition of the inherited control P-TAU became "below the floor (shared minus prior mode) plus 0.02" because with this seed the floor in the synthetic data is 0.0265. (4) After a code review, controls P-MAINQ, P-SELA and P-RUN and mutations y7 and y8 were added; "not replicated" and "not replicated (no basis for the comparison)" count as the same panel word; aggregate counts of presses under held modifiers were added to the build check (not a gate).

Status. Conditions committed before the code and the symbols; the four changes above were appended before the real data were symbolized. [Note of this summary, not in the original: the dataset was chosen after the CoAuthor results were known, so the manuscript counts this check as post hoc.]

## experiments/20261230-paper3-symbol-behavior/conditions.md

First commit: 2026-12-30T13:43:32Z.

Purpose. To check whether words for behavior may be attached to the symbols. A post hoc description, after the main results were known; it adds no claim and changes no main result.

Data. The same CoAuthor sessions as the main analyses (875 sessions with one observed segment; the writers set aside are not in them). The words are judged on the 15-session panel (17 writers with at least 20 sessions); all 43 writers are given for reference. Only aggregates are written.

Measures. For each second, from the raw key presses of the preceding 30 s and without the composite values: the share of deletions (missing if there is no press), the number of pauses of 2 s or more (one more if the last press is 2 s or more before that second), the mean run length (a run continues while successive presses are less than 300 ms apart), and the seconds since the last press.

Groups and expected directions, against the same writer's other seconds (symbol = 5 × x bin + y bin). A (x 0–1, y 3–4): fewer deletions, fewer pauses, longer runs. B (x 2–4, y 3–4): more deletions, longer runs. C (x 0–1, y 0–2): fewer deletions, shorter runs. D (x 2–4, y 0–2): more deletions, more pauses, shorter runs. E (symbol 25): fixed by definition, not judged.

Reading rules, fixed before the computation. Writers with fewer than 60 seconds in a group are not counted; with fewer than 10 counted writers the group is not judged. A direction "agrees" if at least 80% of the counted writers show it. The words of a group are used only if all its directions agree; if only some agree, only those are put into words. The share of seconds whose symbol equals that of the second before is reported only to explain the overlapping windows.

Gates. The self-test on made-up key presses must pass, and the counts must be 17 writers, 43 writers and 875 sessions; otherwise the run stops.

## experiments/20261231-matched-smoothing-null/conditions.md

First commit: 2026-12-30T15:02:01Z.

Purpose. The remainder after matching the smoothing of both sides (3.38e-3 at k = 5, 5.17e-3 at k = 15, seen before this check was designed: post hoc) is compared with what the same procedure leaves in panels of synthetic writers without per-person differences; planted differences of 0.01 and 0.03 test what it can detect. The main results are not changed.

Data. From the real data only the parameters shared by all writers are used (the second null's model, refitted on this computer; if its SHA-256 differed from the earlier file, that would be recorded). The writers set aside are not read.

Design. Two generators (G1, the made-up parameters of the sensitivity check; G2, the shared 3-state AR-HMM of the real data), panels of 17 writers with 20 units and 26 further writers with 5, evaluation on the last 5 units. No difference: seeds 0 to 14; 0.01 and 0.03: seeds 0 to 9 each, with the mixing weights calibrated earlier. Only the 3-state AR-HMM.

Procedure. For each base multiplier α in {0.03, 0.1, 0.3, 1, 3} the shared models are fitted; α*(w) maximizes the median gain of the shared model over α = 1 among the other panel writers; the own model of w uses the base α* and τ*(w), chosen by the median of own minus own chain among the other writers (ties: larger τ). Main quantity: own(α*, τ*) minus shared(α*), median and share over 17 writers.

Rules, as in the ten-seed check. U is the largest median of the first five no-difference seeds; detection means a median above U and a share of at least 0.8; the false-alarm rate comes from seeds 5 to 14 and must be at most 0.2 for the rule to be used.

Readings, fixed before the results. N1: the rule can be used for both generators and both k and the real values exceed U: the remainder exceeds what writers without differences left, but the null has no carry-over or topic differences, so it is not evidence of stable habits. N2: for some generator both real values are at most U: the remainder is not read as evidence about writers. N3: otherwise, values only. In every case the statement that stable differences remain undecided is kept.

Gates. P-PRIOR, P-SELF, P-FULL, P-SELW and P-SIGN; four mutations must each turn the named gate red. Time rule: if the first replicate projects more than 14 hours for the 70 replicates, the 0.01 level is dropped.

## experiments/20261231-null-outside-candidates/conditions.md

First commit: 2026-12-31T03:04:37Z (together with the code, before the computation).

Purpose. Post hoc. The matched-smoothing comparison on synthetic writers whose true model is outside the candidates: `matched.py` unchanged, the generator replaced by a five-state AR-HMM (`make_m0(5, 2026111001)`), the fitted form still three states. No differences; 15 replicates (seeds 0 to 14); k = 5 and 15.

Readings. O1: at both k all 15 replicates are below the real values (3.38e-3 and 5.17e-3): one form outside the candidates does not produce this size without differences. O2: at least one replicate reaches the real value: misfit alone can produce it, and the claims are narrowed. If the k differ, each is written separately. Reported beside it: replicates above the U of generators G1 and G2, and the effect of the shared smoothing. Only this one form outside the candidates is tested.

## experiments/20261231-nonoverlap-tuned-baselines/conditions.md

First commit: 2026-12-31T03:04:37Z (together with the code, before the computation). An addition for the main coding was committed at 2026-12-31T03:20:25Z, after the results for the non-overlapping windows and before its own computation.

Purpose. Post hoc. The pseudo-count 0.5 of the writer's own chain had not been re-chosen for the non-overlapping windows. Data, splits, panels, fits and seed as in the unsmoothed check (column n).

Comparison. Own side: the 3-state HMM with τ chosen on other writers; the two-stage choice beside it. Opponents, each tuned on the other writers: (1) own chain with pseudo-count β in {0.5, 0.01, 0.03, 0.1, 0.3, 1, 2, 5, 10}; (2) own chain pulled toward the writer's own symbol frequencies, c in {1, 0.3, 3, 10, 30, 100, 300}; (3) own chain pulled toward the chain of other writers; (4) own frequencies only. Median over writers, share, bootstrap interval (2,000). CoAuthor, 15-session panel, k = 5 and 15; CS1 at k = 5 beside it.

Readings, over opponents 1 to 3. S (kept): every median above 0 and every share at least 0.8. M (weak): every median above 0, some share below 0.8. R (withdrawn): some median at most 0; the statement that the per-person model passes both comparisons in non-overlapping windows is then withdrawn. The addition applies the same rule to the chosen form in the main coding.

Gates. Aggregates equal the stored ones to a relative 1e-9; β = 0.5 equals the stored chain; w's values do not affect w's choice; rows sum to 1; two mutations. The pseudo-counts of the own side stay fixed, which is unfavorable to the per-person model. No synthetic check.

## experiments/20261231-nonoverlap-both-tuned/conditions.md

First commit: 2026-12-31T04:36:26Z (together with the code, before the computation). An addition was committed at 2026-12-31T04:40:59Z, after the first results (reading M at both k) and before its own computation.

Purpose. Post hoc. The previous check tuned only the chain. Here every pseudo-count of the HMM and of its shared model is multiplied by α in {1, 0.01, 0.03, 0.1, 0.3, 3, 10}, with the shared models refitted at each α; (α, τ) are chosen on the other writers. A joint choice including the form is reported beside it. CoAuthor only, non-overlapping windows, k = 5 and 15.

Opponents. As in the previous check; the chain pulled toward other writers also has its (α, τ) chosen. For the comparison with the shared HMM, the α of the shared model is the one most favorable to it on the other writers.

Readings, by k. S: ahead of all three chains with shares of at least 0.8. M: all medians above 0 but some share below 0.8. R: some median at most 0. "Equivalent" is never written, and the earlier R (one side tuned) is reported whatever the result.

Addition. A chain pulled toward the writer's frequencies whose own pseudo-count is chosen too (unfavorable to the HMM). The readings are applied again with it, this second reading is the main one, and no further tuning is added.

Gates. α = 1 reproduces the stored aggregates to 1e-9; with α = 1 only, the joint choice equals the earlier two-stage values; the multiplier takes effect; w's values do not affect w's choice; two mutations. No synthetic check.

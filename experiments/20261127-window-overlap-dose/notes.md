# 窓の歩みの用量反応 —— 結果の記録（2026-11-30）

> 読みの語・型・本文の英文は、条件 D5（第 7 版・凍結 `298d56e7`）の規則で `scripts/readings.py` が機械で組み立てたもの（`results/readings.json`）を逐語で写した。結果を見た後に選んだ語・文は無い。結果を見た後に変えたことは末尾に書いた。

条件は `conditions.md`（第 7 版・凍結 `298d56e7`・末尾に判断 10〜12 の「条件の後の変更」）。コードは `3bf28a24`（本体と合成の門・判断 10）・`b3d67b9d`（合成の門の直しと時間の見積もり・判断 11）・`41d2acda`（時刻の 1 行の抜けを許す・判断 12）・`f2c57cf2`（HP Z2 で走らせるための来歴の直し・判断 13）。作業記録は `.steering/20261127-gse-paper3-window-overlap/`（判断 1〜13）。値は `results/summary.json`（集計値だけ）。全表は `results/tables.md`（`scripts/analyze.py` が HP Z2 で作った版・手で書き換えない）。書き手ごとの値と母数は repo の外（`$DATA_DIR/landscape/window_overlap_raw/`）にあり、開いていない。前の試験は `experiments/20261107-unsmoothed-residual-check/`（以下 S13）。差はすべて 1 記号あたりの対数尤度（nats）で、正が前に書いた側（本人）の良い側。セルは CoAuthor P15 の k = 5 と k = 15（同じ 17 人・独立の再現ではない）。

## 読まないこと（条件の「言い方の限り」の再掲・要点）

- 記号はすべて平滑を外した u から作る。平滑した主の記号化へは広げない。
- 歩みは窓の重なり・予測の先の長さ・同じ記号の数で覆う時間の長さを同時に変える。この試験は 3 つを分けない。「重なりが効いた」「重なりが従属を生む」と書かない。
- 列 C は記号の数をそろえたが独立な情報はそろわない。列 C30 は中央値 21 行（21 秒）で、1 つの窓（30 秒）より短い。φ ≈ 0 は「列 C の短い区間からは本人の当てはめが学べない」でも出る。
- 列 A と列 C の差は手順の全体の差で、学習と評価のどちらが効いたかは分けない。列 C は使う場面の推定ではない。
- 中間の歩み（5・10・15）の並びに語を付けない（例外は勧め (1) の境の文と型 1 の条件だけ）。型の文に因果の語を使わない。
- R_ar3 は記述だけで型を決めない。仕組みの後半（従属を運べる構造の共有を相手にすると差が消える）はこの試験では判定しない。
- この試験は既知の端（S13）に条件づけた追加の分析で、独立の確かめではない。CS1・ほかの記号化・ほかの分野へ広げない。

## 実行と門

- 機械・版: 職場の HP Z2（Windows・git-bash）・`JOBS = 16`・Python 3.11.9・numpy 2.4.4・BLAS は scipy-openblas（`provenance.json`）。S13 の試験と同じ機械と版。
- 来歴: `run_id` `20261130T133605-938` は summary と provenance で同じ。合成の門の実行 ID は `synth-20261130T125718-60`。`git_head` は `f2c57cf2`。`git_dirty_paths` は `results/` の下だけ（合成の門と本計算が書いた出力）で、コード・条件の変更は無い。`files_sha256` の 21 ファイル（scripts・sh・conditions・SEED・S13 の summary）は今の repo と全部一致した。
- 時間: 列ごとの当てはめ・残差・足す量の合計は約 2.0 時間（A1 が 1,266 秒、B5〜B30 が合わせて 3,464 秒、ほかは 41〜332 秒）。見積もり（Mac の 5.8 時間 ÷ 約 2.04 ≈ 2.8 時間）より短かった。列 B は外していない（判断 11）。
- Mac での 1 回目は端の再現の門で外れた（下の節）。Mac の結果は notes に使っていない（D6）。

| 門・対照 | 結果 |
|---|---|
| P-PIN（S13 の 4 ファイル・tau-extend の 3 ファイル・kit） | `pin_ok` true |
| 入力の manifest の照合 | 2,678 ファイル・食い違いと欠け 0・余り 0 |
| 新しい中間の manifest の照合 | 1 ファイル・食い違いと欠け 0・`u_gate_passed` true |
| P-ROWS（入力の時刻の照合を含む） | 875 単位・21 列とも 875 系列で外れ 0 |
| 引き継ぐ対照（S13 の 10 本・tau-extend の 15 本） | すべて緑 |
| 足す陽性対照（P-STRIDE〜P-READ の 10 本） | すべて緑 |
| 変異 m61〜m83（21 本） | すべてが名指しの対照を赤にした |
| 配管の合成の通し（`e2e_synth.json`） | `passed` true（内部の照合 126 件・不一致 0） |
| 端の再現の門（P-REPRO-N: 列 A30 と S13 の n） | 照らした葉 6,816・外れ 0・最大の相対差 0.0（許容 1e-9） |
| 端の再現の門（P-REPRO-U: 列 A1 と S13 の u） | 照らした葉 6,815・外れ 0・最大の相対差 0.0 |
| npz の読み戻し（実データ・列ごと） | 21 列とも 1,887 件・外れ 0 |
| D_s の読み戻し（実データ・列ごと） | 21 列とも 17 人・外れ 0 |
| 内部の照合（書き手ごとの値と fit の summary の中央値） | 126 件・不一致 0 |
| 切れ端（900 記号を超える系列） | 列 A1 だけ 45 / 875。s ≥ 2 の列は 0（限界の文の見込みどおりで、文は直さない） |

門がすべて通ったので、以下の結果の節を書く。

## 作りの確かめ（型の前）

- (i) 列 A の M − M_shuf の中央値は、歩み 1・5・10・15・30 で 1.1905・0.5249・0.2742・0.1134・0.0410。値(1) > 0、値(1) − 値(30) ≥ 値(1)/2、隣の 4 組のうち 4 組で短い歩みの方が大きい。成り立つ。
- (ii) 列 C の M − M_shuf の中央値は、歩み 5・10・15・30 で 1.1252・0.8837・0.8141・0.5339（すべて正）。同じ書き手の列 C − 列 A の差の中央値は 0.4717・0.6350・0.6089・0.5105（すべて正）。成り立つ。
- D_s と ρ_h（x・y）の列 C − 列 A の差の中央値は、4 つの s のすべてで正（D_s 0.279・0.519・0.530・0.682、ρ_h x 0.078・0.127・0.069・0.479、ρ_h y 0.131・0.341・0.301・0.151）。「見込みどおり」。
- 一定の系列の割合は列 A で 0、列 C で 0・0・0.035・0.165（s = 5・10・15・30）。作りの確かめは型の支えに数えない（条件のとおり）。

## 結果 —— 問い (a): G の語と型

| k | m | shrink_G(5・10・15・30) | stay_G(5・10・15・30) | φ(30) | stay > 0 の数 | 区間（stay_G(30)） | 1 人抜きの一致 | 語 |
|---|---|---|---|---|---|---|---|---|
| 5 | 17 | 0.0936・0.1094・0.1386・0.1731 | −0.0029・−0.0660・−0.0202・−0.0084 | −0.049 | 0 | [−0.052, 0.063] | 17 / 17 | 列 C でも同じ程度に縮む |
| 15 | 17 | 0.0430・0.0351・0.0060・0.1109 | 0.0316・−0.0107・−0.0401・−0.0053 | −0.048 | 1 | [−0.152, 0.189] | 8 / 17 | 列 C でも同じ程度に縮む |

- G の語: 2 セルとも「列 C でも同じ程度に縮む」（the gap shrank about as much at an equal number of symbols）。
- 型: **2**（この比べでは、記号の数をそろえると同じ程度に縮み、差が残るという予測を支えない形）。
- 揺れ: 1 人抜きの一致は k = 15 で 8 / 17 で、区切り 12 を下回った（語が 1 人抜きで揺れる）。区間は 2 セルとも 0 をまたぐ。k = 15 の φ(15) は −6.7 で、分母 shrink_G(15) = 0.006 が小さい（限界に書いたとおり。分母の下限は置いていない）。
- 副の語: 頭を除いた採点・τ = 10,000 とも「列 C でも同じ程度に縮む」。区間の位置を変えた列 C′1（最初の 4 分の 1）・C′3（4 分の 3）はどちらも「割れる」。
- G の中央値（列 A1 / A30 / C30）: k = 5 で 0.140 / 0.043 / 0.015、k = 15 で 0.155 / 0.096 / 0.106。G_C30 > G_A30 の書き手は 2 セルとも 8 / 17。
- stay の R_ar3（s = 30・記述だけ）: −0.0017 / −0.0034。

本文の文（逐語・`readings.json` の `sentences`）:

- 新しい節の最初の 2 文（この試験を述べる段落の頭）:
  > In unsmoothed symbols, we compared the same number of symbols taken either at a coarser step or from a contiguous stretch at the 1-second step, with the step (window overlap, prediction horizon and time covered by the same number of symbols, not separated); this was not checked in the smoothed symbols of the main analysis, and the construction check (lag-1 mutual information minus that of shuffled symbols) only checks that the step changed the dependence of consecutive symbols, not that the independent information was matched. The reading rules were not checked on synthetic data.
- 新しい節の結果の文:
  > In unsmoothed symbols, the median paired difference between the same number of symbols from a contiguous stretch at the 1-second step and the non-overlapping windows was -0.008 / -0.005, small against the median shrinkage of 0.173 / 0.111 (ratio -0.05 / -0.05), with the step's components not separated; the same number of symbols did not carry the same independent information, and a per-person fit may learn little from such a short stretch.
  - 添え: (Same word in 17 of 17 and 8 of 17 leave-one-writer-out medians, k = 5 / k = 15; the scores were not refitted.) (The word is unstable when one writer is left out.) (The interval spans zero in at least one cell.)
  - 続けて: (The contiguous stretch at the 30-second step lasts 21 s in the median.)
  - 続けて: With the structure fixed at the three-state AR-HMM, the per-person data carried a median weight of 1.0e-04 / 0.031 and 3.5e-04 / 0.001 in the 30-second columns with τ chosen on others (0.010 / 0.031 and 0.010 / 0.031 at τ = 10,000), and for the three-state HMM that decides the type 0.512 / 1.000 and 0.095 / 1.000 (k = 5 / k = 15); because a small weight can make the comparison with the fixed AR-HMM uninformative at so few symbols, this study does not judge whether the gap vanishes against a shared structure that can carry the dependence (values in Supplement S<n>).
- Discussion の置き換え（旧 → 新）:
  > 旧: The weak comparison is likely not specific to keystrokes: features computed over overlapping windows make consecutive inputs dependent, and a shared model whose structure misses that dependence makes a per-person fit look good. We have not checked this in other domains.
  >
  > 新: In unsmoothed symbols, at an equal number of symbols, the median paired difference in the same-structure gain between the 1-second step and non-overlapping windows was small against their shrinkage, with the step's components not separated and the same number of symbols not carrying the same independent information. We had guessed that the step, rather than the number of symbols, drives this shrinkage; in this comparison, the prediction that a gap remains at an equal number of symbols was not supported.
- main.tex 223 行: ", which may also reflect the smaller amount of data" を削り、次を足す（添えは結果の文と同じ 3 つ）:
  > In unsmoothed symbols and in this comparison, with the step's components not separated, the median paired difference in the per-person gain over the shared HMM between the same number of symbols from a contiguous stretch at the 1-second step and the non-overlapping windows was small against the shrinkage (ratio -0.05 / -0.05), and the same number of symbols did not carry the same independent information (Section X).
- 貢献に足す句（添えは同じ 3 つ）:
  > In an added comparison in unsmoothed symbols, conditioned on the known ends and with the step's components not separated, the prediction that a difference in the same-structure gain between steps remains at an equal number of symbols was not supported; the same number of symbols did not carry the same independent information (Section X).
- main.tex 136 行への句: ", except the comparison of steps in Section X, which uses unsmoothed symbols"
- main.tex 337 行への句: "; a 10-second step was among those we varied in unsmoothed symbols (Section X), but other parts of their symbolization differ"
- 抄録の置き換え: "the second smoothing variant, these synthetic writers and wider candidate grids were added after seeing results" → "the second smoothing variant, these synthetic writers, wider candidate grids and a comparison of steps in unsmoothed symbols were added after seeing results"
- 補足の注: The word changes with the position of the stretch: the two cells disagreed (first quarter) and the two cells disagreed (third quarter).

## 結果 —— 問い (b): 勧め (1) の境（列 A の C2a）

- 歩みごとの C2a の中央値の符号（2 セル）: 1 秒「両方正でない」・5 秒「両方正でない」・10 秒「混ざる」・15 秒「両方正」・30 秒「両方正」。境の歩み s* = 15。
- 同じ歩みの r1 − 共有 hmm3: 1・5・10 秒「両方正」・15 秒「混ざる」・30 秒「両方正でない」。
- 良い側の割合（s* = 15・C2a > 0 の書き手）: 0.94（k = 5）・0.65（k = 15）。列 C の s* の C2a は「両方正でない」。
- 本文の文（逐語）:
  > In unsmoothed symbols, when symbols were made from the same recording time at a grid step of 15 s or longer (fewer symbols at longer steps), the median difference favoured the per-person HMM over the person's own first-order chain in both cells (share of writers favouring the per-person HMM at 15 s: 0.94 and 0.65, k = 5 / k = 15); at every shorter grid step it did not favour the per-person HMM in both cells at once, and both ends of this grid (1 s and 30 s) were known before the check. (At 10 s it favoured the per-person HMM in one cell only.) At that step the own chain against the shared HMM differed between cells.
  >
  > In unsmoothed symbols, in the comparison at an equal number of symbols from a contiguous stretch at the 1-second step, with the step's components not separated and the same number of symbols not carrying the same independent information, the median difference did not favour the per-person HMM in both cells at once.

## 結果 —— 問い (c) と記述（型を決めない）

- R_ar3（本人 ar3 − 共有 ar3・τ 他人）の中央値は、列 A・C の k = 5・15 で 0.0006〜0.0141（すべて正・`tables.md`）。ar3 のデータの重みは列 A30・C30 で 0.0001〜0.031 と小さく、この記号の数では仕組みの後半を判定しない（条件のとおり・上の英文）。
- ジョイントで選ばれた構造の人数は `tables.md` の最後の表に列ごとに並べた。文の語は付けない（D5「構造の選び」）。A30 では 2 セルとも全員が hmm3、C30 の k = 5 では全員が ar1。
- 列 B（位相をずらして記号の数を A1 にほぼそろえた列・学習の記号の数の中央値は k = 5 で A1 が 3,234、B30 が 3,085）の値は記述だけ（`tables.md`）。

## 計算の前に決めた条件から外れたこと・条件の後の変更

計算の前（実データを見る前）:
- 判断 10: 条件の語の曖昧な所の読み方（置き場の名・作りの確かめの中央値の取り方・データの重み・区間の秒の長さ・英文の数の書式）と、通る条件を強める確かめ（P-MI・P-SWAP・P-STRIDE・P-PHASE）。
- 判断 11: 配管の合成の通しの合成の書き手を 4 人から 6 人に（ml.py の N_MIN = 6 で内部の照合が 0 件になっていた）。時間の見積もり（Mac 約 5.8 時間）で列 B を残した。

計算の途中（実データの結果が出る前）:
- 判断 12（研究者の選択・逸脱）: Mac の 1 回目が V1 の時刻の検査で止まった。875 単位のうち 139 単位に、feat 行の時刻の差がちょうど 2,000 ms（1 行の抜け）の所が計 147 か所（全 588,227 行の約 0.025%）あった。研究者の選択で、差が 1,000 ms か 2,000 ms なら通す形に検査を直した。系列は S13・tau-extend と同じままで、端の再現の門は意味を保つ。列 A の間引きと列 B の位相は時刻で決まるので、歩みは秒で保たれる。行の番号で区間を取る列 C・C′ では、抜けのある区間が 1 秒長く覆いうる（139 単位・147 か所）。
- 判断 13（D6 の規則どおり）: Mac の 2 回目は端の再現の門で外れた（A30 は 6,816 中 116、A1 は 6,815 中 144。外れた節は fit.em と residual）。同じ Mac で S13 のコードを列 n に回すと HP Z2 の S13 と同じ 116 葉で外れ、この試験の列 A30 とは差 0 だったので、外れは機械（BLAS）の違いだった。許容を変えずに HP Z2 で合成の門から全部を回し直し、通った（上の表）。Mac の結果は使っていない。来歴の CPU 名の取り方だけを Windows で走るように直した。

計算の後（値を見た後）:
- 条件・コード・読みの語・英文は変えていない。`tables.md` と `readings.json` は HP Z2 の版のまま。
- /cross-review（Claude と Codex・判断 14）: 数・語・型・英文 27 文の転記は一致と確かめられた。和文 2 か所（列 B の「ほぼ」・shrink_G の量の言い方）を直した。門の側の指摘 2 つ（run.sh の合成の門が selftest_inherited・repro_check_selftest と各出力の run_id を照らさない／P-SWAP の子の失敗を比べの外れと区別しない）は、本計算の後なのでコードを直さず、今回の出力で事後に確かめた: 合成の門の 4 つの出力（selftest・selftest_s13・selftest_inherited と、合成の実行 ID）は同じ `synth-20261130T125718-60` で全部緑、repro_check_selftest も true。変異 21 本はすべて終了コード 3・ログに例外なしで、名指しの対照が比べで外れた（m68 の P-SWAP は 51 セル中 21 が違った）。コードは次の試験で直す。
- 図の元の CSV（`results/figure_medians.csv`）は `.gitignore`（`experiments/**/*.csv`）で HP Z2 から push されていない。summary と readings だけから作れるので、論文の図は Mac で `analyze.write_figure_csv` と同じ規則で作り直す（中央値だけ）。

計算の後（値を見た後・第 8 版・逸脱）:
- 判断 15: 論文 3 の attack-me round 2 を受けて、研究者の選択で条件を第 8 版として凍結し直した。英文の語・読みの規則・型・数は変えず、論文 3 の本文での置き場だけを変えた（留保の括弧は新しい節の 1 か所・データの重みの文は S15・勧め (1) の境の段は新しい節の最後へ・境の段の中で "At that step" を括弧の前へ）。結果（型 2）を見た後の変更である。

## 言えること・言えないこと

言えること（CoAuthor P15・平滑を外した u・この構造の族について）:
- 列 A で歩み 1 から 30 へ、書き手ごとの得（本人 hmm3 − 共有 hmm3）の縮みの中央値は正だった（shrink_G(30) = 0.173 / 0.111。得の中央値どうしの差ではない）。記号の数をそろえた歩み 1 の連続した区間（列 C）との対応のある差の中央値は −0.008 / −0.005 で、縮みに比べて小さかった（比 −0.05 / −0.05）。型 2: この比べでは、記号の数をそろえると同じ程度に縮み、差が残るという予測を支えない形。
- 頭を除いた採点・τ = 10,000 でも同じ語だった。
- 勧め (1) の境: 列 A では、歩み 15 秒以上で 2 セルとも本人 hmm3 が本人の連鎖を中央値で上回り、それより短い歩みでは 2 セル同時には上回らなかった（10 秒は 1 セルだけ）。格子の両端は既知だった。

言えないこと:
- 縮みが「記号の数で決まる」こと。列 C は独立な情報がそろわず、列 C30 は 21 秒の区間で、本人の当てはめが学べないことでも φ ≈ 0 は出る。歩みの 3 つの成分も分けていない。
- 窓の重なりが従属を生む・重なりが効いた、ということ。
- k = 15 の語の安定（1 人抜きの一致 8 / 17）。区間が 0 をまたぐので、stay_G(30) の符号も言えない。
- 区間の位置に依らないこと（列 C′1・C′3 は「割れる」）。
- 従属を運べる構造の共有を相手にすると差が消えるか（R_ar3 は記述だけ・ar3 の重みが小さい）。
- 平滑した主の記号化・CS1・ほかの記号化・ほかの分野へ広げること。Uto2020 の記号化で成り立つこと。
- この結果を独立の確かめとして読むこと（既知の端に条件づけた追加の分析）。

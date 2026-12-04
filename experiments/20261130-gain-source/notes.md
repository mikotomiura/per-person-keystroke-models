# 得の大きさを 2 つの見方で並べる計算 —— 結果の記録（2026-12-03）

> 読みの語と本文の英文は、条件 D4・D5（第 6 版・凍結 `df786b59`）の規則で `scripts/rd.py` が機械で組み立てたもの（`results/readings.json`）を逐語で写した。結果を見た後に選んだ語・文は無い。結果を見た後に気づいたことは「条件で決めていなかった所見」に分け、本文には入れない。

条件は `conditions.md`（第 6 版・凍結 `df786b59`）。コードは `4dc17ff1`（本体・門・変異・判断 7）・`300fe1f1`（/cross-review の直し・判断 8）・`9413d213`（`score.py` の `lam_of` の 1 行・HP Z2・下の「逸脱」）。本計算の出力は `7e9c38f0`。作業記録は `.steering/20261130-gse-paper3-gain-source/`（判断 1〜9）。論文 3 の判断 8 の 2。値は `results/summary.json`（集計値だけ）と `results/tables.md`（`analyze.py` が HP Z2 で作った版・手で書き換えない）。F の書き手ごとの値と共有モデルの母数は repo の外（HP Z2 の `$DATA_DIR/landscape/gain_source_writer_values.json`）にあり、開いていない。S の合成の書き手ごとの値は `results/replicates/400〜439.json`（実データではない）。差はすべて 1 記号あたりの対数尤度（nats）。k = 5 / k = 15 の順で書く（同じ 17 人・独立の再現ではない）。

## 読まないこと（条件の「読まないこと」の再掲・要点）

- この試験は論文 3 の主張の根拠ではない。F・S の結果は、貢献 (1) と考察の文の根拠にも反証にもしない（D5）。どの計算も結果を見た後に足したもの（post hoc）。
- 合成（S）の結果を、実データの書き手やセッションの違いの大きさの推定として読まない。植えた大きさ（1e-2・3e-2）は感度の格子。生成は 1 つ（m0・平滑の効き方が実データの約 2.4 倍・記号を直接生成・話題と端末が無い）で、結果は「この生成とこの手順で」に限る。
- F は本人 hmm3 の得の分解ではない。同じ共有モデルに対する 2 つの得の大きさの比べだけ。頻度の違いは人・端末・課題・話題・時間の近さのどれからも来うる。F の傾けは 1 つの型で、φ は頻度で届く得の上限ではない。
- U は手順全体の応え方で、構造の誤りによる増幅だけを測らない（対照の損・τ の選び・共有モデルの変化を含みうる）。U^{ar3} と対照の損は並べるが、分けて読まない。
- 区間は条件付きの記述で、読みの語に使わない。共有 hmm3 の EM の局所解の影響は分けない。
- 書き手が安定に違うかの答えの根拠にしない。EM の状態に名前を付けない。検定と意味のある差の閾値を置かない。

## 実行と門

- 機械・版（本計算）: 職場の HP Z2（`Windows-10-10.0.26300-SP0`）・`JOBS = 16`・Python 3.11.9・numpy 2.4.4（`provenance.json`）。条件が固定した版（P-REPRO・P-REPRO-W の Python 3.11.9・numpy 2.4.4）と同じ。
- 来歴: `run_id` `20261203T110019-4830` は `summary.json`・`provenance.json`・`readings.json`・`repro_w.json`・`f_status.json` で同じ。`git_head` は `250fa079`（引き継ぎの commit）で、`git_dirty_paths` は `results/` の下と `scripts/score.py`。`score.py` の変更は `lam_of` の 1 行で、本計算の後に `9413d213` としてコミットされた（下の「逸脱」）。`provenance.json` のスクリプト 8 本（`analyze.py`・`base.py`・`drift.py`・`fcore.py`・`pins.json`・`rd.py`・`score.py`・`selftest.py`）・`run.sh`・`conditions.md` の SHA-256 は、今の repo（`7e9c38f0`）とすべて一致した（2026-12-03・Mac で照合）。`code_hash` は `06f29ac5…`。
- 時間: P-REPRO-W 666 秒。新しい複製の最初の 1 本（P・1e-2・種 0）が 630 秒で、× 40 の見積もり 7.0 時間は 24 時間の予算より短く、種は削っていない（10 種・`plan.json` の `cut` false）。残り 39 本は 20,147 秒（約 5.6 時間）。F は 193 秒（共有の当て直し 189 秒）。
- 読みの組み立て: HP Z2 に texcount が無かったので、`readings.json` は Mac で `python3 -I -X utf8 scripts/analyze.py read results --run-id 20261203T110019-4830` で組み立てた（2026-12-03 18:00 JST・Python 3.14.4・texcount 3.1.1、SHA-256 `563049…7fb90` は HP Z2 で門を回した texcount と同じ）。読むのは `summary.json` だけ（判断 7 の 7）。

| 門・照合 | 結果 |
|---|---|
| P-PIN（tau-extend・sens・第 2 の null のファイルと保存済みの複製 35 本） | `pin_ok` true・外れ 0 |
| 入力の manifest の照合 | 2,678 ファイル・食い違いと欠け 0・余り 0 |
| Mac の門（P-PIN〜P-TEXT の 14 本・偽の m0）を `9413d213` のコードで HP Z2 で回し直したもの | すべて通った（126 秒・P-TEXT の最長の場合 394 語） |
| 変異 n1〜n12（HP Z2 で回し直したもの） | 12 本とも名指しの門が赤・ほかに赤になった門は確かめた一覧（判断 7）と一致（`all_hit` true） |
| P-REPRO-W（ρ = 1・3e-2・種 0 と保存済みの W） | 葉 2,006・外れ 0・最大の差 0.0（許容 1e-12） |
| P-NULL（N・W の複製の数え直し） | 通った・最大の差 0.0 |
| S の複製 40 本（400〜439） | 欠け・有限でない値・例外なし（`s_ok` true・`S_load` null） |
| P-REPRO（共有 hmm3 の当て直しと tau-extend の書き手ごとの値） | 17 人・最大の相対差 0.0（許容 1e-9） |
| P-G3（数え直した得の中央値と tau-extend の summary） | k = 5・15 とも差 0.0（許容 1e-12） |
| P-TILTRUN（実データの傾け） | 解けない書き手と τ は 0 |

門はすべて通ったので、D5 の「門で止まったとき」の文は使わない。

## 結果 —— F（傾けた共有 hmm3・実データ 17 人）

| k | GF の中央値 | G3 の中央値 | φ | G3 − GF の中央値 | G3 > GF の人数 | 語 |
|---|---|---|---|---|---|---|
| 5 | 0.0496 | 0.188 | 0.263 | 0.189 | 16 / 17 | a gain between a tenth and half as large as the per-person gain |
| 15 | 0.104 | 0.165 | 0.632 | 0.0967 | 17 / 17 | a gain at least half as large as the per-person gain |

- F の語（2 つの k で割れた）: "a gain between a tenth and half as large as the per-person gain at $k=5$ and a gain at least half as large as the per-person gain at $k=15$"。
- 並べる量（補足だけ・語なし）: GF の四分位 [−0.042, 0.129] / [−0.028, 0.183]。GF > 0 の割合 0.65 / 0.59。GF ≥ G3 / 2 の人数 7 / 9。選ばれた τ は k = 5 で 17 人とも 1,000、k = 15 で 0 が 8 人・100 が 9 人。τ = 0 に固定した GF の中央値 0.0447 / 0.105。解けなかった書き手と τ は 0。条件付きの区間（GF・φ）は [−0.042, 0.129]・[−0.324, 0.593] / [−0.028, 0.183]・[−0.234, 0.805]。傾けの周辺と評価の系列の長さで重み付けした周辺の差（記号ごとの絶対差の最大の書き手の中央値）は 3.0e-4 / 3.6e-4。
- 次数の軸（語なし）: 0 次の本人 − 共有 0 次の中央値 0.217 / 0.223、本人 hmm3 の得 0.188 / 0.165、2 段の残り（ar3）5.5e-4 / 4.1e-4。

## 結果 —— S（合成の書き手・g* = 3e-2 が主）

| k | 作り | U | 語 | 種の安定 | 上の端 |
|---|---|---|---|---|---|
| 5 | W | 2.47 | one to three times the planted size | 7 / 10（印） | なし |
| 5 | P | 1.08 | one to three times the planted size | 6 / 10（印） | なし |
| 15 | W | 4.04 | at least three times the planted size | 8 / 10 | なし |
| 15 | P | 0.729 | less than the planted size | 3 / 10（印） | なし |

- W の語: "one to three times the planted size at $k=5$ and at least three times the planted size at $k=15$"。P の語: "one to three times the planted size at $k=5$ and less than the planted size at $k=15$"。
- 種の安定の印が 3 つのセル（W k = 5・P k = 5・P k = 15）に付いたので、本文の印の文 "Some of these words are not stable across seeds or rest on the largest shrinkage (\Sref{16})." が付いた。S16 の表の句は "not stable across seeds, 7 of 10 in this band"・"6 of 10"・"3 of 10"。上の端の印はどのセルにも付かなかった。
- 補足に必ず並べる量（語なし・`tables.md`）: U^{ar3} は W 0.0092 / 0.011、P 0.0068 / 0.012。対照の損 (M_I − M_N)/g* は 2.1e-4 / 0.0036。書き手ごとの差の中央値の種の中央値 / g* は W 2.46 / 4.18、P 1.18 / 0.748。対の差の平均は W 2.91 / 4.54、P 1.11 / 1.16。(M_c − M_I)/g* は W 2.47 / 4.04、P 1.09 / 0.743。評価の単位の D を共有する訓練の記号の割合（P）は、解析の期待値（平均）0.604 / 0.390、生成から数えた実際の値（書き手の中央値の種の中央値・`tables.md` の「実際」）0.793 / 0.315。2 つは同じ量ではない（下の所見 1）。選ばれた τ（0・中・10^6・∞ の人数）は W 58・112・0・0 / 120・50・0・0、P 17・153・0・0 / 18・152・0・0、I 0・51・102・17 / 0・93・43・34、N 0・42・196・17 / 0・93・128・34。
- 並べる量（補足だけ）: g* = 1e-2 の段の U は W 0.817 / 2.48、P 0.330 / 0.475。N の M は 5.8e-5 / 5.2e-5。実現した違いの大きさ（3e-2 の段）は W 0.036・P 0.036・I 0.037。ν（実データの得との比）は W 0.395 / 0.736、P 0.173 / 0.136。

本文の文（逐語・`readings.json` の `text`）:

- 新しい小節の見出し: "Two post hoc checks: a frequency tilt and synthetic writers"（label `sec:res-source`）。
- 第 1 段落: 節 4.6 の最初の段落の最初の 2 文を移し、最初の文を "An earlier check bears on the same-structure gain." に替える（3 文目は 4.6 に残す）。
- 第 2 段落: 条件 D5 の固定の文（`readings.json` の `p2`・219 語）。
- 第 3 段落（176 語）:
  > The tilted shared model gained 0.050 / 0.104 nats per symbol over the shared \hmmthree{}, 0.26 / 0.63 times the per-person gain of 0.188 / 0.165 (ratio of medians over the same 17 writers; per writer, the per-person gain minus the tilted one had a median of 0.189 / 0.097 and was positive for 16 and 17 of 17 writers): a gain between a tenth and half as large as the per-person gain at $k=5$ and a gain at least half as large as the per-person gain at $k=15$. Against the control, the difference in the per-person \hmmthree{} gain was 2.47 / 4.04 times the planted size with stable differences between writers (one to three times the planted size at $k=5$ and at least three times the planted size at $k=15$) and 1.08 / 0.73 with differences that persist over about ten sessions (one to three times the planted size at $k=5$ and less than the planted size at $k=15$), at a planted size of $3\times10^{-2}$ (medians over ten seeds paired by generator and fitting). Some of these words are not stable across seeds or rest on the largest shrinkage (\Sref{16}).
- 語数: 第 2・第 3 段落の合計 395 語（上限 400 以下）・その他の本文の増分 62 語（上限 70 以下）。S16 へ移した括弧は無い（`moved_to_s16` は空）。
- 結果に依らず変える所（貢献 (1)・考察の第 1 文・節 3.5・補足 S8・限界 2 か所・Code availability・補足の節の一覧と注・要旨の 1 文）は `readings.json` の `other_edits` の 20 項目のとおり。

## 予想と結果（S16 の「予想と逸脱」の元）

条件の予想は g* を限っていない。ここでは主の量（g* = 3e-2・D3）に当てて判定し、向きだけを見た（「共有の割合に合わせて」を比例の意味では判定していない。U は割合で割っていないので、比例を確かめる量が無い）。この当て方は結果を見た後に決めたので、1e-2 の段の結果も同じ形で並べる。

| 予想（計算の前） | 主の量（3e-2）の結果 | 1e-2 の段の結果 |
|---|---|---|
| N の得はほぼ 0 か小さな正 | M_N 5.8e-5 / 5.2e-5（外れていない） | （N は段を持たない） |
| 対照 I からの差で W は植えた大きさの 1 倍を超える | U_W 2.47 / 4.04（外れていない） | U_W 0.817 / 2.48（k = 5 で外れた・1 倍未満の向き） |
| P は W より小さい | U_P 1.08 / 0.729（外れていない） | U_P 0.330 / 0.475 < U_W（外れていない） |
| P は k = 15 で k = 5 より小さい | 0.729 < 1.08（外れていない） | 0.475 > 0.330（外れた・k = 15 の方が大きい向き） |
| F は予想を置かない | — | — |

## 条件で決めていなかった所見（結果を見た後に気づいたこと・本文には入れない）

1. P の共有の割合の「実際の値」（0.793 / 0.315）は、解析の期待値（0.604 / 0.390）から k = 5 で上に、k = 15 で下にずれた。`analyze.py`（131〜135・157 行）は実際の値を「書き手の中央値の種の中央値」で数えており、期待値（平均）と同じ量ではない。合成の複製 10 本 × 17 人の平均を数えると 0.649 / 0.422 で、期待値より 0.045 / 0.032 上（2026-12-03・Mac・`replicates/400〜419.json` から。1e-2 の段も D の流れが同じなので同じ値）。持ち越しの割合の分布が偏っているので中央値が平均から離れ、0.793 / 0.315 のずれの大半はこれで説明される。平均の残りの差（両 k とも上の向き）は、期待値の重み付け（記号の数）や単位 0 の扱いまでは確かめていない。
2. τ の選びは、W・P では 10^6 と ∞ を選んだ書き手が 0 だった。10^6 か ∞ を選んだ書き手は、N で 213 / 255・162 / 255、I の 3e-2 で 119 / 170・77 / 170、I の 1e-2 で 120 / 170・85 / 170（k = 5 / 15）。
3. U_P / U_W は 0.44 / 0.18。U は割合で割っていない（条件のとおり）ので、共有の割合の期待値とは比べない。
4. F の選ばれた τ は k = 5 で全員 1,000、k = 15 で 0 か 100 に分かれた。k = 15 の GF は τ = 0 の GF とほぼ同じ（0.104 と 0.105）。
5. F の区間（ブートストラップ）は GF の四分位と全桁で一致した。中央値が下の中央値（順位統計量）なので、2,000 回の中央値の 2.5〜97.5% 点が 17 人の第 5・第 13 位に落ち、17 人の inverted_cdf の四分位も同じ順位になる（`analyze.py` 213〜224 行）。作りどおりで、誤りではない。
6. 第 2・第 3 段落の語数は、凍結の時に手で組んだ最長の場合が 401 語（条件・第 3 段落 182 語）、門（P-TEXT）の最長の場合が 394 語、本計算の文が 395 語だった。門の作った例は凍結の時の最長の場合と別で、実際の最長を覆っていなかった。上限 400 は本計算の文に当てて満たしたので、読みには効かない。

## 計算の前に決めた条件から外れたこと

計算の途中（S・F の値が出る前）:
- HP Z2 の本計算の 1 回目が P-REPRO-W の中で `lam_of` の `KeyError: '3'` で止まった。第 2 の null の本物の `calibration.json` は `{"cal": {"3": …}}` の形で、`lam_of` が `cal["3"]` を引いていた。Mac の門は本物の `calibration.json` を読まないので通っていた。D7 の表で P-REPRO-W は「環境の版とコードの誤り」を直して回し直してよく、この時点で S と F の値は無い。研究者の許可を得て HP Z2 で 1 行（`cal["cal"]["3"]`）を直し、コードのハッシュが変わったので門 14 本と変異 n1〜n12 を HP Z2 で回し直してから本計算を回した（`9413d213`）。条件・読み・英文は変えていない。
- 判断 8 と `9413d213` のメッセージは Mac の門を「15 本」と書いているが、`selftest.json` の門は 14 本（P-PIN・P-SMOKE・P-SAME・P-NULL・P-PERSIST・P-STREAM・P-TILT・P-TILTRUN・P-G3NULL・P-CLOSED・P-SEL・P-G3・P-READ・P-TEXT）で、`300fe1f1` の Mac の版も 14 本だった。数え方の書き違いで、門の中身は変わっていない。

計算の後（値を見た後）:
- 条件・コード・読みの語・英文は変えていない。`tables.md`・`summary.json` は HP Z2 の版のまま。`readings.json` は Mac で `summary.json` だけから組み立てた（上の「実行と門」）。

## 言えること・言えないこと

言えること（CoAuthor P15 の 17 人・この傾けの型と、この生成とこの手順について）:
- 同じ共有 hmm3 を基準にすると、周辺の頻度だけを本人へ傾けた共有 hmm3 の得の中央値は 0.050 / 0.104 で、中央値どうしの比で本人 hmm3 の得の 0.26 / 0.63 倍だった。書き手ごとには、本人 hmm3 の得が傾けた得を 16 / 17 人と 17 / 17 人で上回った。
- 合成では、持ち越さない違いを対照にすると、書き手の安定な違いは本人 hmm3 の得の差に植えた大きさの 2.47 / 4.04 倍で映り、約 10 セッション持ち越す違いは 1.08 / 0.73 倍で映った（3e-2・10 種の中央値）。

言えないこと:
- 得のうちどれだけが頻度から来るか（F は分解ではない）。頻度の違いが人によるものか、端末・課題・話題・時間によるものか。
- 実データの書き手やセッションの違いの大きさ（合成は感度の格子で、1 つの生成から作った）。
- 書き手が安定に違うか（論文 3 の未決の問い）。貢献 (1) と考察の文の根拠または反証。
- W k = 5・P k = 5・P k = 15 の語の種に対する安定（印が付いた）。

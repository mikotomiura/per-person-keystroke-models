# 得と残りの比を同じ平滑どうしで出し、区間を付ける試験の条件（コードと計算より前にコミットする・2026-12-17）

作業記録は `.steering/20261125-paper3-next-venue/`（判断 19 の (2)）。論文 3 の［公開の写しでは投稿先の名を外した］attack-me round 2（`attack-me/［公開の写しでは投稿先の名を外した］/round-2/verdict.md` の C・F・H・E-R2-10、第 3 節の 2、第 7 節）に答える事後の分析（post hoc）。12-03 の版の数は変えず、新しい計算として足す。SEED は `SEED`（2026121702・この試験の区間の乱数だけ）。当てはめの乱数は mode と対称版の SEED（2026110401）をそのまま使う。

読み込む前の試験（写さずに読み込み、SHA-256 で照らす）:
- mode `experiments/20261106-tau-mode-candidate/`（本文の主の表 Table 2 の値。当てはめのコードは `pinned4.py` が SHA-256 で固定している）。
- 対称版 `experiments/20261112-selection-split-and-smoothing/`（conditions.md の追記「B1 の対称版」・`scripts/sym.py`・`results/sym_summary.json`）。

## 問い

本文は「得（hmm3 の本人 − 共通 hmm3）は残りの 30 倍を超える」と書く。得は基の倍率 α = 1（主の固定の平滑）、残りの 1 つ（対称版）は α = 0.03 で、平滑が違う 2 つの差の比になっている（k = 5・15 で約 56・32。別の選びの目的〔τ 他人〕の対称版では k = 15 で約 23）。区間も無い。

- (a) 本人と共通の両方を α = 0.03 で当て直した hmm3 の得は、k = 5・15 でいくつか。
- (b) それを対称版の残り（ar3・α = 0.03）で割った比（同じ平滑どうし）と、書き手の同時の復元抽出による比の区間はいくつか。

## 読まないこと

- 比を書き手の個人差の大きさや、個人の模型の要不要の検定として読まない。比は違う共有モデルに対する差の中央値どうしの比で、この形は変わらない。
- この分析は round 2 の査読を見た後に足した（post hoc）。本文にそう書く。結果を見てから行・格子・読みの規則を変えない（変えるなら逸脱として書き、研究者に聞く）。
- 有意性の検定をしない。下の 30 と 10 は本文の言明の語（"over thirtyfold"・"an order of magnitude"）を照らすためで、意味のある差の閾値ではない。
- EM の状態に名前を付けない（ADR-046 D1）。結果を段 1 の候補の採否や ADR-047 の主張の根拠にしない。CoAuthor のセッションは日ではない。
- 予想を書かない。

## D0 データの扱い（data-privacy）

- 入力は CoAuthor の観測の中間（`$DATA_DIR/landscape/coauthor_work_obs`）。tau-extend と同じ manifest（SHA-256 `e0163f1b48e94273a9d2e30fe6e6c76de642eae82311a6ca7c125896a3d74406`・`$DATA_DIR/transfer_coauthor_ml/input_manifest.json`）を `experiments/20261104-timeseries-tau-extend/scripts/manifest.py check` で照らし、1 つでも違えば止める（EB の試験と同じ）。
- 書き手ごとの値は repo の外（`$DATA_DIR/landscape/ratio_same_smoothing_values.pkl`）に置き、人は開かない。repo に置くのは集計値（中央値・四分位・割合・区間・人数・選ばれた値の人数）だけ。書き手・セッションの番号を出さない。範囲の端を出さない。
- 記録・書き手ごとの値・未公開の結果の数を外部の LLM（Codex を含む）に送らない。

## D1 読み込むコード

- 対称版の `scripts/sym.py`・`compute.py`・`ab.py`・`pinned4.py` を読み込む（写さない）。`pinned4.py` が mode の `ml.py`・`hmm2.py`・`data.py`・`hmm_b.py` と mode の `results/summary.json` を SHA-256 で照らす。この試験は次の 4 つを run.sh の頭と provenance で照らし、外れれば止める。
  - `sym.py` 89af1834356255c319c1b45b9b43e7995942692ce51a2ec90525718ea69e2a0d
  - `compute.py` df2dcb291eb8b385d3d1c4492f40d60764c8132d725c66cd467ca3ccc1ecbd6b
  - `ab.py` 6eb301ac3257083793056d098afb598b898aee0e1ce0f095a1a2d2f96b7508f0
  - `pinned4.py` fbc19b1e394147b48d9f209911ce84029600455046abd33bc2f71684d50c6b2c
- 対称版の `results/sym_summary.json` の SHA-256 は対称版の `results/provenance_sym.json` の `sym_summary_sha256` と照らす。

## D2 当て直し（CoAuthor・15-session パネルの 17 人・k = 5 と 15）

- 共通（全員 → w を除く）: `compute.job_full`（mode の `fit_pool_full` と同じ単位・開始点・乱数 [SEED + 11, SEQ_NO]・事前は基 × α）→ w を除く共通（対称版の `job_excl_sb` と同じ作りを構造について一般にしたもの: 開始点は全員の共通の解・事前は基 × α・S̄ はその解の E 段の期待度数 / 記号の総数）。構造と倍率の組は 3 つ: hmm3 × α = 1（門だけに使う）・hmm3 × α = 0.03・ar3 × α = 0.03。
- 本人: 対称版の `replay_writer` と同じ乱数の並べ（mode の `em_writer` の構造 → k → τ = 0 の乱数の開始点 → 折り目、外した構造は乱数を引いて捨てる）で、書き手の乱数 [SEED + 10, elig の中の位置] を引き直し、当てはめる組の構造と k（5・15）だけを当てはめる（ほかの k と構造は乱数だけを引く）。事前分布は対称版の `prior_sym`（α × 基 + τ S̄_α・τ = 0 は α × 基）。τ は mode の有限の 8 値（0〜10^6）、τ = ∞ は w を除く共通（同じ α）。
  - 引き直し 1（α = 1）: hmm3 だけを当てはめる（門）。
  - 引き直し 2（α = 0.03）: hmm3 と ar3 を当てはめる（同じ 1 本の乱数の流れで、hmm3 の番と ar3 の番に当てはめる）。
- r1（本人の 1 次の連鎖・+0.5）は mode の `Eval.ll_r1` と `H.r0_r1` で k ごとに求める（乱数を引かない）。

## D3 選びと量

すべて全記号の量（`Eval.ll` の第 1 要素）。τ の候補は mode の `tau_cands()`（9 値・大きい方が先・同点は大きい τ）。

- 得 G_α（hmm3・α ∈ {1, 0.03}）: τ を w を除く v の「本人_α(τ) − 共通 hmm3_α」の中央値で選ぶ（mode の τ 他人と同じ規則・∞ の差は 0）。量は 本人_α(τ_w) − 共通 hmm3_α（τ_w = ∞ なら 0）。並べる: 本人_α(τ_w) − r1、選ばれた τ の人数。
- 残り Rs（主・対称 2 段・ar3・α = 0.03）: 対称版の `sym_picks` の 2 段（τ を w を除く v の「本人'(τ) − r1」の中央値で選ぶ）で、量は 本人'(τ_w) − 共通 ar3_0.03（τ = ∞ なら 0）。本文が「残り」と呼ぶ 3.4e-3・5.2e-3 の量。
- 残り Rt（副・対称 τ 他人・ar3・α = 0.03）: `sym_picks` の τ 他人（本人' − 共通 ar3_0.03 の中央値で選ぶ）。得 G と同じ選びの目的の量（k = 15 で 7.14e-3）。
- 集計: 中央値・四分位（`inverted_cdf`）・良い側の割合（> 0）・人数・中央値の 95% 区間（`ml.delta_stats`）。

## D4 比と区間

- 主の比 ρ(k) = 中央値(G_0.03) / 中央値(Rs)。副の比 ρ_t(k) = 中央値(G_0.03) / 中央値(Rt)。参照の比 ρ_mix(k) = 中央値(G_1) / 中央値(Rs)（本文の今の 56・32 倍に当たる・区間を付けるため）。
- 区間: 17 人の書き手の添字を復元抽出して（2,000 回）、同じ添字の並びで分子と分母の中央値を取り、比を作る。2.5% 点と 97.5% 点（`inverted_cdf`）。選んだ τ と書き手ごとの値は固定（選びを抽出ごとにやり直さない・値を固定した条件つきの区間）。乱数は `np.random.default_rng(SEED)` の 1 本の流れを、k = 5 → 15、各 k の中で ρ → ρ_t → ρ_mix の順に使う（各比で 2,000 × 17 の添字を 1 回引く）。D3 の集計の区間は別の流れ `np.random.default_rng([SEED, 1])` を D3 の行の並べの順に使う。
- 分母の中央値が 0 以下になった抽出は、分子の中央値が正なら +∞、そうでなければ −∞ とし、それぞれの回数を出す。

## D5 読みの規則（計算の前に決める）

k = 5・15 のそれぞれで、主の比 ρ について:

- 中央値(G_0.03) ≤ 0: 「両側を α = 0.03 で当てると hmm3 の同じ構造の得が正にならない」。比の倍率の語は使わない。
- そうでなく、区間の下端 L ≥ 30: 「同じ平滑どうしでも 30 倍を超える」。
- 10 ≤ L < 30: 「同じ平滑どうしで一桁を超える（区間の下端は 30 を割る）」。
- L < 10: 「同じ平滑どうしの比の区間は 10 を割る」。倍率の語は点の比と区間を並べるだけにする。

本文の見出しの語は、k = 5 と 15 の判定のうち弱い方で決める（30 倍を超える ＞ 一桁を超える ＞ 倍率の語を使わない）。副の比 ρ_t と参照の比 ρ_mix は並べるだけで、主の判定を変えない。

本文に入れる文の形（英語・数は結果で埋める。判定の語は上の規則が決める）:

> In a post hoc check, we refitted the per-person and shared \hmmthree{} with the base smoothing chosen for the symmetric refit ($\alpha=0.03$ on both sides, $\tau$ chosen on other writers as in the main analysis). The gain was [G(5)] and [G(15)] at $k=5$ and 15, [ρ(5)] [L, U] and [ρ(15)] [L, U] times the symmetric remainder (intervals from resampling writers jointly, with the choices fixed) (Supplementary Material, S9). [判定の文: e.g., "With the same smoothing on both sides, the gain thus exceeded the remainder by [over thirtyfold / more than an order of magnitude]".]

## D6 門

### 合成（実データの前・`results/selftest.json`）

| 対照 | 通る条件 |
|---|---|
| P-HASH | D1 の 4 つと mode のコードの SHA-256 が条件の値と同じ（記録） |
| P-REPLAY | 合成の書き手 4 人（各 10 単位）で、この試験の引き直し（α = 1・hmm3 と ar3 を当てはめる）の本人 hmm3 と ar3 の評価が mode の `em_writer` の値とビットまで同じで、書き手の乱数を引き終えた状態も同じ |
| P-REPLAY-SYM | 合成の書き手で、α = 0.03 の引き直しの本人 ar3 が対称版の `replay_writer`（α = 0.03）とビットまで同じ |
| P-REPLAY03 | α = 0.03 の引き直しの本人 hmm3 が、mode の `em_writer` の基を 0.03 倍に差し替えた参照とビットまで同じで、α = 1 の値とは違う |
| P-EXCL | 合成の書き手で、この試験の w を除く共通（ar3・α = 0.03）の母数・S̄・評価が対称版の `job_excl_sb` とビットまで同じ |
| P-SELW | 得 G の選びに、w の本人と共通の値を書き換えて渡しても w の τ が変わらない（乱数 200 回） |
| P-RATIO | 手の例: (i) 書き手ごとに分子 = 40 × 分母（分母 > 0）なら、点の比と区間の両端が 40（1e-12 以内）。(ii) 分子の中央値 > 0 で分母がすべて 0 なら、点の比と全ての抽出が +∞ で +∞ の回数が 2,000。(iii) 分子と分母を別々に抽出した区間とは違う（同時の抽出であることの確かめ）。(iv) D5 の判定が L = 31・29・9.9 と中央値(G) = 0 で 4 つの語を返す |

- 変異（それぞれ名指しの対照が赤になることを本計算の前に確かめ、`results/mutations/` に書く）: z1 引き直しで折り目の乱数を引かない → P-REPLAY／z2 本人に倍率を渡さない（常に α = 1） → P-REPLAY03／z3 得の選びに w を入れる → P-SELW／z4 区間で分子と分母を別の添字で抽出する → P-RATIO／z5 w を除く共通で基に倍率を掛けない → P-EXCL。

### 実データ（本計算の中・外れれば D3 以降の集計を出さずに止め、差の最大と外れた鍵の数だけを `results/repro_check.json` に書いて研究者に聞く）

- P-REPRO-HMM1: 引き直し 1 の得 G_1 の 中央値・q25・q75・人数・良い側の割合（本人 − 共通 hmm3 と 本人 − r1）が、mode の `results/summary.json` の `datasets.coauthor.em.P15.<k>.structs.hmm3.tau_other` の `all/self_minus_pool_same` と `all/self_minus_r1` と k = 5・15 で 1e-7 以内、選ばれた τ の人数（`chosen_tau_other`）が完全に一致。
- P-REPRO-SYM03: 引き直し 2 の ar3 から作った Rs と Rt と 本人' − r1（2 段）の 中央値・q25・q75・人数・良い側の割合が、対称版の `sym_summary.json` の `cells.<k>.joint.self_minus_pool03`・`joint.self_minus_r1`・`tau_other.self_minus_pool03` と 1e-7 以内、`chosen_tau_region` が完全に一致。
- 照らすのは集計値だけ（対称版と mode の書き手ごとの値は HP Z2 にあり、この機械に無い）。機械と numpy の版が違う（mode と対称版は HP Z2・numpy 2.4.4、ここは G-GEAR・numpy 2.4.6）。EB の試験の当て直しは G-GEAR で 3.6e-15 以内に一致した。
- 17 人であること・P15 の書き手が k で同じであること・入力の単位の数を確かめる。

## D7 計算の場所と量

- 場所: G-GEAR（Windows 11・git-bash・Python 3.11.9・numpy 2.4.6・scipy 1.17.1・16 並列・1 プロセス 1 スレッド）。
- 見積もり: 共通の当てはめ 3 組（対称版の実測で ar3 の 1 組が HP Z2 で約 15 分）で約 45 分、本人の引き直し 2 本で約 10 分。3 時間を超えたら止めて報告する。

## D8 出力

- `results/summary.json`（集計値だけ）・`results/tables.md`・`results/selftest.json`・`results/mutations/`・`results/repro_check.json`・`results/input_manifest_check.json`・`results/timing.json`・`results/provenance.json`（git の HEAD・未コミットの変更・スクリプトと読み込んだスクリプトの SHA-256・manifest の SHA-256・書き手ごとの値の SHA-256・Python・numpy・scipy の版・run_id）。
- 4 つ組（ADR-042 D4）: 人数・人ごとのセッション数（四分位）・評価の記号の数・停滞のエピソードは「使わない（0）」。

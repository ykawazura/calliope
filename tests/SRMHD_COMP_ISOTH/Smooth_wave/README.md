# SRMHD の波動と滑らかな解の収束

V1 §7.1 で使う入力と判定結果です。実行版と開始場の準備は [共通手順](../stages/paper_build/README.md) にあります。

| 試験 | 入力 | 結果 |
|---|---:|---|
| A2 線形波 | [186実行](cases/a2/) | [62条件の判定](wave_results.json) |
| A3 円偏光 Alfvén 波、散逸なし | [54実行](cases/a3/) | [18条件の判定](wave_results.json) |
| A3c 円偏光 Alfvén 波、超拡散あり | [54実行](cases/a3c/) | [18条件の判定](damped_wave_results.json) |
| 保存密度拡散の精度と収束 | [17実行](cases/strang/) | [時間次数と空間誤差](convergence.json) |

A2 の静止背景と A3・A3c は、Θ = 0.01、1 と σ₀ = 1、10、100 の6組を含みます。
波動の条件ごとに `n1/`、`n2/`、`n4/` の3刻みを置きます。
A2 は62条件、A3 は18条件中12条件、A3c は18条件すべてが事前の判定基準を満たしました。
A3 の不合格条件で観測したカットオフ近くの成長を調べた A3b の結果は、[試験記録](../README.md) にあります。

## 入力の生成と解析

A2・A3 の生成と解析には [gen_a1a3.py](../stages/gen_a1a3.py) と [analyze_a1a3.py](../stages/analyze_a1a3.py) を使います。
A3c は [gen_a3b.py](../stages/gen_a3b.py) と [analyze_a3b.py](../stages/analyze_a3b.py) です。
これらのスクリプトは元の `runs/a1a3/`、`runs/a3b/` を既定値で読みます。
生成先は `--out`、解析対象は `--runs` で指定できます。

保存密度拡散の実行・解析スクリプトと保存場は、リポジトリの根から
`tasks/SRMHD_COMP_ISOTH/strang_accuracy_20261217/` にあります。
数値と判定の詳しい記録は `runs/research_srmhd_strang_accuracy_20261217/RESULT.md` にあります。
空間誤差を分離できたのは固定拡散係数の16・32・64点です。128点では時間誤差が支配します。

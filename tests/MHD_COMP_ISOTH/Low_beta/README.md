# 低β検証

既存589ケースとは別に、背景場基準の β₀ = 2、0.1、0.01 を比較します。
2026-12-02に計画し、TSUBAME上のGallopeで実行します。
CalliopeとGallopeのモデル本体は変更しません。
この試験の結果をCalliope CPU版の直接検証とは区別します。

## 初期条件

密度と背景磁場強度を ρ₀ = B₀ = 1 に固定し、c_s² = β₀/2 とします。
全磁場を使った β_eff は 2⟨ρ c_s²⟩/⟨B²⟩ と定義します。

| β₀ | c_s | 乱流の u_rms = δB_rms | 乱流の初期 β_eff | τ₀ = π/u_rms |
|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 3.14159265 |
| 0.1 | 0.223606798 | 0.223606798 | 0.0952380952 | 14.0496295 |
| 0.01 | 0.0707106781 | 0.0707106781 | 0.00995024876 | 44.4288294 |

乱流は初期 M_s = 1 とし、運動エネルギーと変動磁気エネルギーを等しくします。
既存の乱流と同じ乱数の種20261103とFourierモードを使い、64³と128³で比較します。
この設定では M_A = √(β₀/2) も変わります。
M_sとM_Aを両方固定した比較ではありません。
終了時刻は2τ₀です。
背景磁場のエネルギーが誤差を隠さないよう、エネルギー収支の積分誤差を初期の変動エネルギーで規格化します。

CP Alfvén波は k = (1,0,1)、ρ = 1、B₀ = 1 とし、δB/B₀ = 0.1c_s で M_s = 0.1 を保ちます。
1周期 T = 2π/√2 まで走らせます。
N = 16では Δt = T/400、T/800、T/1600、N = 32では Δt = T/400 を使います。
散逸なしと、既定の C_shock = 2、C_eta = 0、ES-SVV（svv_eps0 = 0.5、svv_mass = T）の2設定を比較します。
β₀3値との組合せは24ケースです。
単一モードの空間微分は厳密なので、Nの比較は空間収束ではなく同じ時間刻みでのN依存性の確認です。
CP波は時間積分と低βでの数値誤差の確認に使い、圧縮性を伴う応答は後段の乱流で調べます。

## 実行前の判定基準

CP波の基準は既存の `stages/analyze_stage4.py` の誤差基準を使います。
誤差は必要に応じて波の変動振幅で規格化します。

| 確認する量 | 基準 |
|---|---:|
| 密度の1からのずれ、規格化した平行速度 | ≤ 1e-12 |
| div B | ≤ 1e-13 |
| RK3増幅因子から予測した場との差 | ≤ 1e-11 |
| 散逸なしと既定散逸の場の差 | ≤ 1e-10 |
| 同じΔtでのN = 16と32の差 | ≤ 1e-12 |
| Δt半減時の厳密解誤差の比 | 7–9 |

乱流では、完走、有限値、密度の正値性、div B ≤ 1e-13、Δt/min(Δt_adv,Δt_visc) ≤ 1 + 1e-10、既存と同じ代数的な収支残差 ≤ 1e-10 を確認します。
質量・運動量の変化、Δt λ_svv、最小密度、各エネルギー、時間積分の収支誤差を併記します。
質量の変化と時間積分の誤差を、半離散の代数的な収支残差と区別します。
密度範囲はτ₀/100間隔の保存診断と最終restartから調べ、CFLと収支は各ステップで調べます。
ε_idealの符号は確定していないため、エネルギーの単調減少を合否条件にしません。
64³と128³の差は数値を報告し、既存の判定Kには組み込みません。

## 生成と解析

リポジトリの根で、numpyを持つPythonを使います。

```sh
python tests/MHD_COMP_ISOTH/stages/gen_lowbeta.py cp --root tests/MHD_COMP_ISOTH/runs/lowbeta_20261202
python tests/MHD_COMP_ISOTH/stages/gen_lowbeta.py calib --root tests/MHD_COMP_ISOTH/runs/lowbeta_20261202
python tests/MHD_COMP_ISOTH/stages/gen_lowbeta.py turb --root tests/MHD_COMP_ISOTH/runs/lowbeta_20261202 --sizes 64 128
python tests/MHD_COMP_ISOTH/stages/gen_lowbeta.py check --root tests/MHD_COMP_ISOTH/runs/lowbeta_20261202
python tests/MHD_COMP_ISOTH/stages/analyze_lowbeta.py tests/MHD_COMP_ISOTH/runs/lowbeta_20261202
```

生成器は既存ケースへの上書きを拒否します。
初期値の検査では、書き出したFourier係数からM_s、β_eff、エネルギー、div Bとmd5を確認します。
較正は各β₀・各Nで50ステップです。
本計算では既存の `track` による時間刻み調整を使い、FortranのCFL制御を変えません。
初期の時間刻みの見積もりにも c_s² = β₀/2 を明示します。
較正の初期Δt_advを実測と照合し、指定した音速で磁気音波のCFL制限が計算されていることも確認します。
Gallopeの既存 `job-tsubame.sh` の控えに `job-tsubame-gpu1.patch` を適用し、`gpu_1` の分岐を追加します。
変更するのは資源名の分岐とエラーメッセージだけです。
その控えに各リストを渡し、`RESOURCE=gpu_1`、1ケース/GPUで実行します。
実行ファイル、ソース、入力、生成器のhashとジョブ番号を実行ディレクトリに記録します。

最初のCP波と較正は1 GPU、上限30分です。
`gpu_1` は8 CPUコアと1 GPUなので、資源上限は4 core-h、0.5 GPU-hです（[TSUBAME利用の手引き](https://www.t4.cii.isct.ac.jp/docs/all/handbook.ja/jobs/)）。
初回は `node_q` で投入しましたが、キュー待ちのまま取り消し、同じGPU数でCPUの予約が少ない `gpu_1` に変更しました。
本計算の費用は較正で測定し、無制限の再投入は行いません。

## 比較図

`plot_lowbeta.py extract` は各ケースの全chunkから保存診断を抽出し、NumPyだけで動きます。
`plot_lowbeta.py plot` は手元のMatplotlibでPDFとPNGを作ります。

```sh
python tests/MHD_COMP_ISOTH/Low_beta/plot_lowbeta.py extract tests/MHD_COMP_ISOTH/runs/lowbeta_20261202 --out tests/MHD_COMP_ISOTH/runs/lowbeta_20261202/timeseries.json
python tests/MHD_COMP_ISOTH/Low_beta/plot_lowbeta.py plot tests/MHD_COMP_ISOTH/runs/lowbeta_20261202/timeseries.json --outdir tests/MHD_COMP_ISOTH/runs/lowbeta_20261202/fig
```

コードの内部エネルギーは E_int = c_s²∫ρ(lnρ − 1)dV です（`src/model/MHD_COMP_ISOTH/advance.F90:1093`）。
一様なρ₀ = 1の内部エネルギーも含めた固定基準 E_eq = V(B₀²/2 − c_s²) を引き、(E − E_eq)/E_fluc,0 を図に示します。
この量の初期値は1であり、時間依存の質量M(t)を加えてエネルギーの定義を変える操作とは区別します。
図の線は保存診断のサンプルを結んだもので、サンプル間の極値は含みません。
未完了ケースは凡例と終端の印で区別し、図から空間収束の合否は判定しません。

論文用の図は既存の `stages/figstyle.py` に合わせ、次のコマンドで作成します。
数値とエネルギーの定義は通常の図と同じです。

```sh
python tests/MHD_COMP_ISOTH/Low_beta/plot_lowbeta.py plot tests/MHD_COMP_ISOTH/runs/lowbeta_20261202/timeseries.json --outdir tests/MHD_COMP_ISOTH/runs/lowbeta_20261202/fig_paper --paper
```

## 初期Mach数の追加走査

初期M_s=1.5、2の追加試験は、[計画と実行方法](MACH_SCAN.md)と[結果](MACH_SCAN_RESULTS.md)にまとめています。
元のbeta scanとは独立したディレクトリで実行し、完走と費用基準を分けて評価しました。

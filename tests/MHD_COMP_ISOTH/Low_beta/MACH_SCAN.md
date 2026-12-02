# 低betaでのMach数走査

2026-12-02に計画した、Gallope GPU版による初期Mach数の追加試験です。
初期M_s=1のbeta scanとは独立した入力・出力を使います。

## 初期条件

ρ₀=B₀=1、β₀=0.1と0.01、c_s=√(β₀/2)を使います。
各βでδB_rms=c_sを固定し、同じ空間場の速度振幅だけをu_rms=M_s c_sに変えます。
初期E_K/E_deltaB=M_s²、M_A=M_s√(β₀/2)、β_eff=β₀/(1+β₀/2)です。
τ₀=π/(M_s c_s)とし、終了時刻は2τ₀です。
散逸係数とFortranのモデル本体は既存のbeta scanから変えません。

## 判定と停止

64³でM_s=1.5を各βで評価し、完走・物理診断・費用基準を全て通過したβだけM_s=2へ進みます。
各βで最初に不通過となったM_sを128³で1本確認します。
両方通過した場合は、最大の試験値M_s=2を128³で確認します。
この場合、上限は発見しておらず、M_s=2までの実行可否を確認したと報告します。

有限値、保存診断と最終restartでの密度の正値性、div B≤1e-13、CFL比≤1+1e-10、散逸恒等式の代数的残差≤1e-10を確認します。
質量driftと符号付き時間積分残差は記述値として報告します。
各β・N・M_sの50ステップ較正の最初のCFL行からL₀=min(Δt_adv,Δt_visc)を固定します。
本計算の全chunkにおけるmin(Δt_adv,Δt_visc)/L₀が0.1未満となった場合は、次のcheckpointで費用基準による停止とします。
任意に与えた初期dtやtrackの安全係数は、この分母に含めません。
最大3分の実行ごとにrestartを保存し、診断と費用基準を検査してから継続します。
終了時刻に達したchunkで費用基準違反を検知した場合も基準は不合格とし、完走の有無を別に報告します。
restartでSVVの冪乗法が再初期化されるため、chunk境界とCFLのλ・反復数を記録します。

数値的な破綻、診断の欠測、CFL制限の縮小による費用停止、割当時間上限による停止、完走を区別します。
結果はこの初期場・2τ₀・費用基準での実行可否に限定し、空間収束を保証するものとはしません。
旧Stage5は3τ₀とdecrement方式の試験であり、その上限判定とは区別します。

## 資源上限

TSUBAMEのgpu_1（1 GPU、8 CPUコア）を使います。
較正はβ・M_s・Nの8組を1ジョブ15分以内、64³は最大4本を各30分以内、128³は最大2本を各60分以内に制限します。
GPU割当の指定上限合計は4.25 GPU-h、34 core-hです。
CPU解析は較正後と最終集計を各4コア10分以内、合計20分以内（4/3 core-h）を別枠とします。
本計算の実時間は較正後に見積もり、上限は外挿値の保証とは扱いません。
各ジョブは終了前の余裕を残して停止し、同じケースを無制限に再投入しません。

## 保存先

手元は `tests/MHD_COMP_ISOTH/runs/lowbeta_mach_20261202/`、TSUBAMEでは独立した同名の作業ディレクトリを使います。
費用・停止基準は `mach_criteria.json` に結果を見る前に保存しました。
元のbeta scan、589ケース、判定K、論文を上書きしません。

## 再生成と解析

入力生成は次のように行います。

```sh
python tests/MHD_COMP_ISOTH/stages/gen_lowbeta_mach.py calib --root RUNROOT --betas .1 .01 --mach 1.5 2 --sizes 64 128
python tests/MHD_COMP_ISOTH/stages/gen_lowbeta_mach.py turb --root RUNROOT --betas .1 .01 --mach 1.5 --sizes 64
python tests/MHD_COMP_ISOTH/stages/gen_lowbeta_mach.py check --root RUNROOT
```

RUNROOTは独立した出力先です。
生成前に費用・停止基準を `mach_criteria.json` として固定します。
較正後は `calibrate_mach.py RUNROOT` で測定値を照合して配布し、本計算を段階別のケース一覧で投入します。
M_s=2のケースは同じβの64³・M_s=1.5の合格後に生成します。
`turb.txt` 全体を初段から投入しません。
ジョブは既存スクリプトの独立コピーへ `job-mach-tsubame.patch` を適用し、`RESOURCE=gpu_1` を明示します。

```sh
python tests/MHD_COMP_ISOTH/stages/analyze_lowbeta_mach.py RUNROOT --json RUNROOT/summary.json
python tests/MHD_COMP_ISOTH/Low_beta/plot_lowbeta_mach.py extract RUNROOT --out RUNROOT/timeseries.json
python tests/MHD_COMP_ISOTH/Low_beta/plot_lowbeta_mach.py plot RUNROOT/timeseries.json --outdir RUNROOT/fig
```

抽出はNumPyだけで動き、描画は手元のMatplotlibを使います。
図の密度は保存診断のサンプル、CFL制限比は各ステップの第1ステージのサンプルであり、線で結んだ間の極値は測定していません。

## 起動障害の対照検証

β₀=0.01・M_s=2・128³の初回は、NVSHMEMのUnixソケットbind失敗により時間ステップ前に終了しました。
失敗出力は試験行列の外に保存し、/tmpのソケットは削除していません。
[NVIDIAの公式説明](https://docs.nvidia.com/cuda/cufftmp/usage/nvshmem_and_cufftmp.html)に従って、このケースの再試行だけ `NVSHMEM_DISABLE_CUDA_VMM=1` で静的heapを使います。
`job-mach-static-tsubame.patch` は通常のMach走査用コピーに対する追加差分です。

同じβ・M_s・格子で50stepの較正を別のディレクトリに実行し、`check_allocator_mach.py REFERENCE PROBE --json OUT` で元のVMM較正と比べます。
入力、全診断、初期CFL制限、最終時刻とFourier場7成分を照合し、場の最大規格化差が1e-12以内の場合だけ本計算へ進みます。
実測では場7成分はビット一致し、時刻差は0でした。
この一致の確認は50stepについてのものであり、長時間の全軌道の一致を検証したものではありません。
再試行59分と初回の実割当20.439秒を合わせても、元の1ケース60分の上限内です。

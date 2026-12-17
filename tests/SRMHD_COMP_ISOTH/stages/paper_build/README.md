# 論文用の実行版と入力

V1 の §7 と付録 G の試験の入口は [試験一覧](../../README.md) にあります。
各試験の `cases/` には、実行に使った `calliope.in`、MPI ランク数 `nproc`、開始場の `generated.sha256`、元の入力・開始場を示す `provenance.json` を置きます。
波動試験の `case.json` と `prediction.json` は生成・判定に使ったファイルです。

## 実行版

| 試験 | ソース |
|---|---|
| A2、A3 | Calliope `7ed7e8d`（ps1、job 523189）。[ソース差分](calliope-7ed7e8d.patch) |
| A3c | ps1、job 523254 の実行版。超拡散を含む参照解は各 `prediction.json` |
| 滑らかな解の収束 | `4cca6b2` に [Strang 分割](strang_D.patch) と [neighbors](../../Turb3D/RJD/variants/neighbors.patch) を当てた試験版。圧縮試験では `reg_on = F` |
| 新しい OT2D の3実行 | `4cca6b2` に [Strang 分割](strang_D.patch) を当てた試験版 |
| OT2D `legacy256` | 実行ファイル `calliope_srmhd_v2e_stats_a5a095f`。[ソース差分](calliope-a5a095f.patch) |
| 駆動乱流 `log16`、`strang16` | `4cca6b2` に [Strang 分割](strang_D.patch) と [OU 系列の記録](ou_trace.patch) を当てた試験版（TSUBAME、job 9839214） |
| 密度ジャンプセンサー | 上の分割版を基に、[センサーの差分](../../Turb3D/RJD/README.md) を条件ごとに当てた試験版 |

現在の Calliope 本体では `density_diffusion_form = "strang_D"` を選べます。本体のソースは表の OT2D 用試験版と一致します。
滑らかな解の収束試験を再現する場合は、ソースのコピーに `neighbors.patch` を適用します。駆動試験では `ou_trace.patch` を適用します。
実行済み試験の解析値と図は、各試験のフォルダから参照できます。

## 開発時のソースの復元

表にあるコミット ID は計算時の版を特定するための記録です。
過去のコミットを取得できない場合も、このフォルダの差分でビルド用ソースを復元できます。本ブランチのリポジトリの根で次を実行します。

```sh
paper_build=tests/SRMHD_COMP_ISOTH/stages/paper_build
source_copy=$(mktemp -d)
git archive HEAD Makefile Makefile.in arch src "$paper_build" | tar -xf - -C "$source_copy"
cd "$source_copy"
git apply -R "$paper_build/strang_D.patch"
```

ここまでで `4cca6b2` のビルド用ソースが得られます。A2、A3 の場合は続けて `git apply "$paper_build/calliope-7ed7e8d.patch"` を実行します。`legacy256` の場合は代わりに `git apply "$paper_build/calliope-a5a095f.patch"` を実行します。復元した `Makefile`、`Makefile.in`、`arch/`、`src/` は、それぞれ記録されたコミットと一致します。

## 開始場の準備

リポジトリの根で次を実行すると、新しいディレクトリに入力と開始場を準備できます。

```sh
python3 tests/SRMHD_COMP_ISOTH/stages/stage_paper_case.py \
  tests/SRMHD_COMP_ISOTH/OT2D/cases/strang128 /tmp/srmhd-ot2d
```

開始場の既定の保管先は `provenance.json` にあります。
アーカイブを別の場所に置いた場合は `--seed <開始場の .dat が入るフォルダ>` を指定します。
準備スクリプトは SHA-256 が一致した入力と開始場を配置し、MPI ランク数を表示します。
準備したディレクトリで、試験に対応する実行ファイルをそのランク数で起動します。
波動の初期値の生成スクリプトは [Smooth_wave](../../Smooth_wave/README.md) に掲載しています。
計算出力の保管先は各試験の README にあります。

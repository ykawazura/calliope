# SRMHD の Orszag–Tang 渦

V1 §7.2 と図13で使う入力、[質量収支と場の比較](comparison.json)、図のデータです。
いずれも Θ = 1 で、親時刻 `t_p = 6` まで進めたケースです。

| ケース | 解像度 | 密度拡散 |
|---|---|---|
| [log128](cases/log128/) | 128² × 2 | 対数密度 |
| [strang128](cases/strang128/) | 128² × 2 | 保存密度の対称分割 |
| [legacy256](cases/legacy256/) | 256² × 2 | 対数密度、先行実行 |
| [strang256](cases/strang256/) | 256² × 2 | 保存密度の対称分割 |

128² の2実行は、実行版と初期場を共有します。
256² の対数密度拡散には、刻みと正則化の設定が一致する先行実行を使いました。
[実行版と開始場の準備](../stages/paper_build/README.md) に、ケースを別ディレクトリへ展開する方法があります。

## 図

[論文の図13](fig/srmhd_ot2d.pdf) の入力は [密度面と質量時系列](figdata/density_and_mass.npz) です。
図には親時刻3、6の固有密度面と、4実行の符号付き相対質量変化を使います。
NumPy と Matplotlib が入った環境で、リポジトリの根から次を実行します。

```sh
python3 tests/SRMHD_COMP_ISOTH/OT2D/plot_ot2d.py
```

出力先は既定で `fig/srmhd_ot2d.pdf` です。`--output` で変更できます。
保存場から図のデータを抽出したコードは `tasks/SRMHD_COMP_ISOTH/ot2d_strang_20261217/analyze_ot2d.py`、
算出方法と判定は `runs/research_srmhd_ot2d_strang_20261217/RESULT.md` にあります。
これらのパスはいずれもリポジトリの根からの相対パスです。
